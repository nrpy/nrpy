# nrpy/infrastructures/BHaH/xx_tofrom_Cart.py
"""
C function registration for converting between uniform-grid coordinates (xx0, xx1, xx2) and Cartesian coordinates (x, y, z).

Author: Zachariah B. Etienne
        zachetie **at** gmail **dot* com
"""

import contextlib
import io
import subprocess
from inspect import currentframe as cfr
from pathlib import Path
from tempfile import TemporaryDirectory
from types import FrameType as FT
from typing import Callable, Dict, List, Set, Tuple, Union, cast

import sympy as sp

import nrpy.c_codegen as ccg
import nrpy.c_function as cfc
import nrpy.grid as gri
import nrpy.helpers.parallel_codegen as pcg
import nrpy.params as par
import nrpy.reference_metric as refmetric
from nrpy.equations.generalrfm import fisheye as fisheye_eqs
from nrpy.infrastructures.BHaH import inverse_fisheye
from nrpy.infrastructures.BHaH.rotation import (
    so3_apply_R_to_vector,
    so3_apply_RT_to_vector,
    so3_build_R_from_hats,
)


def _prepare_sympy_exprs_for_codegen(
    sympy_exprs: List[sp.Expr], local_vars: Set[str]
) -> List[sp.Expr]:
    """
    Substitute symbolic parameters with 'params->' prefix for C code generation.

    This function iterates through a list of SymPy expressions, identifies all unique
    free symbols that are not specified as local variables, and prepends 'params->'
    to their names. This is a common requirement for generating C code that
    accesses parameters from a 'params' struct.

    This implementation is efficient, creating a single substitution dictionary
    for all symbols across all expressions before applying it.

    :param sympy_exprs: A list of SymPy expressions to process.
    :param local_vars: A set of strings, where each string is the name of a
                       symbol that should be treated as a local variable (and thus
                       not be prefixed).
    :return: A new list of SymPy expressions with parameters appropriately substituted.

    Doctests:
    >>> import sympy as sp
    >>> # Define input symbols and expressions
    >>> a, b, c, xx0, xx1 = sp.symbols("a b c xx0 xx1")
    >>> input_exprs = [a + b*xx0, c - xx1]
    >>> local_vars = {"xx0", "xx1"}
    >>>
    >>> # Manually construct the expected SymPy objects for a robust comparison.
    >>> # The symbols "params->a", etc., are valid SymPy symbols.
    >>> params_a, params_b, params_c = sp.symbols("params->a params->b params->c")
    >>> expected_exprs_set = {xx0*params_b + params_a, -xx1 + params_c}
    >>>
    >>> # Generate the expressions and convert to a set for order-independent comparison.
    >>> generated_exprs_set = set(_prepare_sympy_exprs_for_codegen(input_exprs, local_vars))
    >>>
    >>> # The sets of expressions must be mathematically identical.
    >>> generated_exprs_set == expected_exprs_set
    True
    """
    # Create a single substitution dictionary for all unique parameters.
    all_symbols = set().union(*(expr.free_symbols for expr in sympy_exprs))
    substitutions: Dict[sp.Basic, sp.Basic] = {}

    for sym in all_symbols:
        # We explicitly cast Basic -> Symbol to access .name safely
        symbol = cast(sp.Symbol, sym)

        if symbol.name not in local_vars:
            # We explicitly type the replacement as a Symbol (which is an Expr)
            substitutions[symbol] = sp.symbols(f"params->{symbol.name}")

    # Apply exact symbol replacements without triggering algebraic rewriting.
    return [cast(sp.Expr, expr.xreplace(substitutions)) for expr in sympy_exprs]


def _generate_bracketed_radial_inverse_body(
    provider: Union[
        fisheye_eqs.GeneralRFMFisheye, fisheye_eqs.GeneralRFMSpheroidalFisheye
    ],
    cart_components: Tuple[str, str, str],
    origin_body: str,
    success_body: str,
    failure_body: str,
) -> str:
    """
    Generate a shared bracketed inverse for radial and spheroidal fisheye maps.

    For spheroidal maps, solve M(r) - rCart = 0, where M(r) = r / norm(u / lambda(r))
    and u is the Cartesian unit direction. Evaluating scale factors before
    this norm avoids squared-radius underflow and keeps M'(r) finite near zero.

    :param provider: Radial or spheroidal fisheye reference-metric provider.
    :param cart_components: C expressions for the Cartesian coordinates.
    :param origin_body: C code emitted when the Cartesian point is the origin.
    :param success_body: C code emitted after successful radial inversion.
    :param failure_body: C code emitted when radial inversion fails.
    :return: Generated C body implementing the inverse map.
    """
    cartx, carty, cartz = cart_components
    spheroidal = isinstance(provider, fisheye_eqs.GeneralRFMSpheroidalFisheye)
    r_symbol = (
        sp.Symbol("r", real=True, positive=True)
        if spheroidal
        else sp.Symbol("r", real=True, nonnegative=True)
    )
    map_exprs: Tuple[sp.Expr, ...]
    map_derivatives: Tuple[sp.Expr, ...]
    map_names: Tuple[str, ...]
    derivative_names: Tuple[str, ...]
    if isinstance(provider, fisheye_eqs.GeneralRFMSpheroidalFisheye):
        lam_xy, lam_z, _, _, asymptotic_scale = provider.axis_maps_for_inverse(r_symbol)
        _, xy_radius_prime = provider.xy_map.scaled_value_stable_and_deriv(r_symbol)
        _, z_radius_prime = provider.z_map.scaled_value_stable_and_deriv(r_symbol)
        map_exprs = (lam_xy, lam_z)
        map_derivatives = (xy_radius_prime, z_radius_prime)
        map_names = ("lam_xy", "lam_z")
        derivative_names = ("xy_prime", "z_prime")
    else:
        rbar_expr, drbar_expr = provider.radius_map_and_deriv_for_inverse(r_symbol)
        asymptotic_scale = provider.c * provider.a_list[-1]
        map_exprs = (rbar_expr,)
        map_derivatives = (drbar_expr,)
        map_names = ("map",)
        derivative_names = ("map_prime",)

    def emit_codegen(
        radius_var: str,
        outputs: Tuple[Tuple[str, sp.Expr], ...],
        cse_varprefix: str,
    ) -> str:
        local_vars = {"rCart", "high", "radial_seed", "trial_seed", radius_var}
        local_vars |= {cartx, carty, cartz}
        local_radius = (
            sp.Symbol(radius_var, real=True, positive=True)
            if spheroidal
            else sp.Symbol(radius_var, real=True, nonnegative=True)
        )
        substitutions = {
            r_symbol: local_radius,
        }
        processed_exprs = _prepare_sympy_exprs_for_codegen(
            [expr.xreplace(substitutions) for _, expr in outputs],
            local_vars,
        )
        return ccg.c_codegen(
            processed_exprs,
            [name for name, _ in outputs],
            include_braces=False,
            verbose=False,
            cse_varprefix=cse_varprefix,
        )

    asymptotic_scale_codegen = emit_codegen(
        "radial_seed",
        (("asymptotic_scale", asymptotic_scale),),
        "asymptotic_",
    )

    def emit_residual(radius_var: str, prefix: str, derivative: bool = False) -> str:
        outputs = [(prefix + name, expr) for name, expr in zip(map_names, map_exprs)]
        if derivative:
            outputs.extend(
                (prefix + name, expr)
                for name, expr in zip(derivative_names, map_derivatives)
            )
        result = "\n".join(f"    REAL {name};" for name, _ in outputs) + "\n"
        result += emit_codegen(radius_var, tuple(outputs), prefix)
        if not spheroidal:
            result += f"    {prefix}residual = {prefix}map - rCart;\n"
            if derivative:
                result += f"    {prefix}residual_prime = {prefix}map_prime;\n"
            return result
        # Evaluate scale factors before forming the norm to avoid powers of
        # the tiny physical radius in combined symbolic denominators.
        result += rf"""
    const REAL {prefix}ux = ({cartx} / rCart) / {prefix}lam_xy;
    const REAL {prefix}uy = ({carty} / rCart) / {prefix}lam_xy;
    const REAL {prefix}uz = ({cartz} / rCart) / {prefix}lam_z;
    const REAL {prefix}norm = hypot(hypot({prefix}ux, {prefix}uy), {prefix}uz);
    {prefix}residual = {radius_var} / {prefix}norm - rCart;
"""
        if derivative:
            result += rf"""
    const REAL {prefix}wx = {prefix}ux / {prefix}norm;
    const REAL {prefix}wy = {prefix}uy / {prefix}norm;
    const REAL {prefix}wz = {prefix}uz / {prefix}norm;
    {prefix}residual_prime =
        (({prefix}wx * {prefix}wx + {prefix}wy * {prefix}wy) * {prefix}xy_prime / {prefix}lam_xy
         + {prefix}wz * {prefix}wz * {prefix}z_prime / {prefix}lam_z) / {prefix}norm;
"""
        return result

    high_residual_codegen = emit_residual("high", "high_")
    radial_codegen = emit_residual("radial_seed", "radial_", derivative=True)
    trial_residual_codegen = emit_residual("trial_seed", "trial_")
    fallback_residual_codegen = emit_residual("trial_seed", "fallback_")
    final_map_codegen = ""
    if spheroidal:
        final_map_codegen = "    REAL lam_xy;\n    REAL lam_z;\n" + emit_codegen(
            "radial_seed", tuple(zip(map_names, map_exprs)), "final_"
        )
        radius_expr = f"hypot(hypot({cartx}, {carty}), {cartz})"
        radius_check = ""
        origin_condition = "if"
        bracket_setup = "REAL high = NRPYMAX(rCart / asymptotic_scale, rCart);"
        bracket_expansion = "low = high;\n      high *= (REAL)2.0;"
        newton_setup = "const REAL bracket_third = (high - low) / (REAL)3.0;"
        newton_condition = "newton_seed > low + bracket_third && newton_seed < high - bracket_third && newton_seed != radial_seed"
        convergence_setup = r"""
      const REAL bracket_tolerance = inverse_relative_tol * fabs(trial_seed);
      // Compare residual roundoff with the derivative-scaled radius tolerance.
      const REAL machine_epsilon =
          (sizeof(REAL) == sizeof(float)) ? (REAL)1.1920928955078125e-7 : (REAL)2.2204460492503131e-16;
      const REAL residual_roundoff = (REAL)8.0 * machine_epsilon * rCart;
"""
        convergence_condition = "fabs(high - low) < bracket_tolerance && isfinite(radial_residual_prime) && residual_roundoff < bracket_tolerance * fabs(radial_residual_prime)"
        failure_condition = "!converged"
    else:
        # Preserve the existing radial norm, admission checks, and tolerances.
        radius_expr = f"sqrt(({cartx}) * ({cartx}) + ({carty}) * ({carty}) + ({cartz}) * ({cartz}))"
        radius_check = rf"""  if (!(isfinite(rCart))) {{
{failure_body}
  }} // END IF: invalid radius
"""
        origin_condition = "else if"
        bracket_setup = r"""const REAL inv_asymptotic_scale =
        (fabs(asymptotic_scale) > (REAL)1.0e-15) ? (REAL)1.0 / asymptotic_scale : (REAL)1.0;
    REAL high = NRPYMAX(rCart * inv_asymptotic_scale, rCart);
    const REAL bracket_tolerance = inverse_relative_tol * NRPYMAX(high, rCart);"""
        bracket_expansion = "high = NRPYMAX(high * (REAL)2.0, (REAL)1.0);"
        newton_setup = ""
        newton_condition = "newton_seed >= low && newton_seed <= high"
        convergence_setup = ""
        convergence_condition = "fabs(high - low) < bracket_tolerance || fabs(trial_seed - radial_seed) < bracket_tolerance"
        failure_condition = (
            "!converged || !isfinite(radial_seed) || radial_seed < (REAL)0.0"
        )

    return rf"""
  const REAL rCart = {radius_expr};
{radius_check}  {origin_condition} (rCart <= (REAL)0.0) {{
{origin_body}
  }} // END {origin_condition.upper()}: handle origin
  else {{
    const REAL inverse_relative_tol =
        (sizeof(REAL) == sizeof(float)) ? (REAL)1.0e-5 : (REAL)1.0e-12;
    const REAL derivative_floor =
        (sizeof(REAL) == sizeof(float)) ? (REAL)1.0e-7 : (REAL)1.0e-14;
    const REAL residual_tolerance = inverse_relative_tol * rCart;
    REAL asymptotic_scale;
{asymptotic_scale_codegen}
    REAL low = (REAL)0.0;
    {bracket_setup}
    REAL radial_seed = (REAL)0.5 * high;
    int bracket_found = 0;
    int converged = 0;
    for (int expand = 0; expand < 80; expand++) {{
      REAL high_residual;
{high_residual_codegen}
      if (isfinite(high_residual) && high_residual >= (REAL)0.0) {{
        bracket_found = 1;
        break;
      }} // END IF: found bracket
      {bracket_expansion}
    }} // END LOOP: for expand over bracket expansions
    if (!bracket_found) {{
{failure_body}
    }} // END IF: bracket failed
    radial_seed = (REAL)0.5 * (low + high);
    for (int iter = 0; iter < 80; iter++) {{
      REAL radial_residual;
      REAL radial_residual_prime;
{radial_codegen}
      REAL trial_seed = (REAL)0.5 * (low + high);
      {newton_setup}
      if (isfinite(radial_residual_prime) && fabs(radial_residual_prime) > derivative_floor) {{
        const REAL newton_seed = radial_seed - radial_residual / radial_residual_prime;
        if (isfinite(newton_seed) && ({newton_condition}))
          trial_seed = newton_seed;
      }} // END IF: use Newton seed
      REAL trial_residual;
{trial_residual_codegen}
      if (!isfinite(trial_residual)) {{
        trial_seed = (REAL)0.5 * (low + high);
        REAL fallback_residual;
{fallback_residual_codegen}
        trial_residual = fallback_residual;
        if (!isfinite(trial_residual)) {{
{failure_body}
        }} // END IF: fallback residual is non-finite
      }} // END IF: primary trial residual is non-finite
      if (trial_residual >= (REAL)0.0)
        high = trial_seed;
      else
        low = trial_seed;
{convergence_setup}
      if (fabs(trial_residual) < residual_tolerance && ({convergence_condition})) {{
        radial_seed = trial_seed;
        converged = 1;
        break;
      }} // END IF: inverse converged
      radial_seed = trial_seed;
    }} // END LOOP: for iter over inverse
    if ({failure_condition}) {{
{failure_body}
    }} // END IF: inverse failed
{final_map_codegen}
{success_body}
  }} // END ELSE: invert fisheye radius
"""


def _remove_c_includes(c_source: str) -> str:
    """
    Drop generated include directives before embedding C functions in a doctest program.

    :param c_source: Full generated C function text.
    :return: Generated C function text without `#include` directives.
    """
    return "\n".join(
        line for line in c_source.splitlines() if not line.startswith("#include ")
    )


def _run_generalrfm_fisheye_inverse_roundtrip_check(
    real_type: str,
    register_generalrfm_inverse: Callable[[str], Union[None, pcg.NRPyEnv_type]],
) -> None:
    """
    Compile and run a semantic round-trip check for the GeneralRFM fisheye inverse.

    :param real_type: C floating-point type to use for `REAL`; must be `float` or `double`.
    :param register_generalrfm_inverse: Function that registers the GeneralRFM inverse.
    :raises ValueError: If `real_type` is unsupported.
    :raises RuntimeError: If the generated C test program fails to compile or run.
    """
    if real_type not in {"float", "double"}:
        raise ValueError("real_type must be 'float' or 'double'.")

    par.set_parval_from_str("parallelization", "openmp")
    cfc.CFunction_dict.clear()
    with contextlib.redirect_stdout(io.StringIO()):
        _ = register_CFunction_xx_to_Cart("GeneralRFM_fisheyeN2")
        _ = register_generalrfm_inverse("GeneralRFM_fisheyeN2")
        _ = register_CFunction_Cart_to_xx_and_nearest_i0i1i2_assume_valid(
            "GeneralRFM_fisheyeN2"
        )

    function_names = (
        "xx_to_Cart__rfm__GeneralRFM_fisheyeN2",
        "generalrfm_Cart_to_xx__GeneralRFM_fisheyeN2",
        "Cart_to_xx_and_nearest_i0i1i2_assume_valid__rfm__GeneralRFM_fisheyeN2",
    )
    generated_functions = "\n\n".join(
        _remove_c_includes(cfc.CFunction_dict[name].full_function)
        for name in function_names
    )
    roundtrip_tolerance = "1.0e-4" if real_type == "float" else "1.0e-10"
    source = f"""
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

typedef {real_type} REAL;
#define NRPYMAX(a, b) ((a) > (b) ? (a) : (b))
#define NGHOSTS 3

typedef struct params_struct {{
  REAL Cart_originx, Cart_originy, Cart_originz;
  REAL dxx0, dxx1, dxx2;
  REAL xxmin0, xxmin1, xxmin2;
  REAL fisheye_a0, fisheye_a1, fisheye_a2;
  REAL fisheye_R1, fisheye_R2;
  REAL fisheye_s1, fisheye_s2;
  REAL fisheye_c;
}} params_struct;

{generated_functions}

static int compare_vectors(const REAL expected[3], const REAL actual[3]) {{
  const REAL tolerance = (REAL){roundtrip_tolerance};
  for (int i = 0; i < 3; i++) {{
    const REAL scale = fmax((REAL)1.0, fabs(expected[i]));
    if (fabs(expected[i] - actual[i]) > tolerance * scale) {{
      fprintf(stderr, "mismatch[%d]: expected=%.17g actual=%.17g\\n",
              i, (double)expected[i], (double)actual[i]);
      return 1;
    }}
  }}
  return 0;
}}

int main(void) {{
  params_struct params = {{0}};
  params.dxx0 = (REAL)1.0;
  params.dxx1 = (REAL)1.0;
  params.dxx2 = (REAL)1.0;
  params.xxmin0 = (REAL)-128.0;
  params.xxmin1 = (REAL)-128.0;
  params.xxmin2 = (REAL)-128.0;
  params.fisheye_a0 = (REAL)1.0;
  params.fisheye_a1 = (REAL)2.0;
  params.fisheye_a2 = (REAL)4.0;
  params.fisheye_R1 = (REAL)2.0;
  params.fisheye_R2 = (REAL)5.0;
  params.fisheye_s1 = (REAL)0.5;
  params.fisheye_s2 = (REAL)1.0;
  params.fisheye_c = (REAL)0.7;

  const REAL test_xx[][3] = {{
    {{(REAL)0.0, (REAL)0.0, (REAL)0.0}},
    {{(REAL)0.1, (REAL)-0.2, (REAL)0.3}},
    {{(REAL)1.0, (REAL)2.0, (REAL)-3.0}},
    {{(REAL)-8.0, (REAL)4.0, (REAL)2.0}},
    {{(REAL)50.0, (REAL)-25.0, (REAL)10.0}},
  }};
  const int num_tests = (int)(sizeof(test_xx) / sizeof(test_xx[0]));
  for (int n = 0; n < num_tests; n++) {{
    REAL Cart[3];
    REAL xx_back[3];
    REAL xx_direct[3];
    xx_to_Cart__rfm__GeneralRFM_fisheyeN2(&params, test_xx[n], Cart);
    Cart_to_xx_and_nearest_i0i1i2_assume_valid__rfm__GeneralRFM_fisheyeN2(
        &params, Cart, xx_back, NULL);
    if (compare_vectors(test_xx[n], xx_back) != 0)
      return 1;
    if (generalrfm_Cart_to_xx__GeneralRFM_fisheyeN2(&params, Cart, xx_direct) != 0)
      return 2;
    if (compare_vectors(test_xx[n], xx_direct) != 0)
      return 3;
  }}

  REAL bad_Cart[3] = {{NAN, (REAL)0.0, (REAL)0.0}};
  REAL xx_bad[3];
  if (generalrfm_Cart_to_xx__GeneralRFM_fisheyeN2(&params, bad_Cart, xx_bad) == 0)
    return 4;
  return 0;
}}
"""

    with TemporaryDirectory() as temporary_directory:
        directory = Path(temporary_directory)
        source_path = directory / "generalrfm_fisheye_roundtrip.c"
        executable_path = directory / "generalrfm_fisheye_roundtrip"
        source_path.write_text(source)
        compile_command = [
            "gcc",
            "-std=c99",
            "-Wall",
            "-Wextra",
            "-pedantic",
            str(source_path),
            "-lm",
            "-o",
            str(executable_path),
        ]
        try:
            subprocess.run(
                compile_command,
                check=True,
                cwd=str(directory),
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
            )
            subprocess.run(
                [str(executable_path)],
                check=True,
                cwd=str(directory),
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
            )
        except subprocess.CalledProcessError as err:
            raise RuntimeError(
                "GeneralRFM fisheye round-trip test failed.\n"
                f"Command: {' '.join(err.cmd)}\n"
                f"stdout:\n{err.stdout}\n"
                f"stderr:\n{err.stderr}"
            ) from err


def register_CFunction_Cart_to_xx_and_nearest_i0i1i2_assume_valid(
    CoordSystem: str,
    relative_to: str = "local_grid_center",
    gridding_approach: str = "independent grid(s)",
    use_numerical_spacetime_nghosts: bool = False,
    device_callable: bool = False,
) -> Union[None, pcg.NRPyEnv_type]:
    """
    Construct and register a C function that maps Cartesian coordinates to xx and finds the nearest grid indices.

    This function generates a C function which, given Cartesian coordinates (x, y, z),
    computes the corresponding (xx0, xx1, xx2) coordinates and determines the "closest"
    grid indices (i0, i1, i2) for the specified coordinate system. The C function is
    then registered for later use.

    :param CoordSystem: The coordinate system for the local grid patch.
    :param relative_to: Whether the computation is relative to the "local_grid_center"
                        (default) or "global_grid_center".
    :param gridding_approach: Choices: "independent grid(s)" (default) or "multipatch".
    :param use_numerical_spacetime_nghosts: Use the numerical file's ghost-zone count for nearest grid indices.
    :param device_callable: Compile the inverse for both host and device calls in a hybrid project.
    :raises ValueError: If `gridding_approach` is invalid, a GeneralRFM provider is
                        unsupported or missing, or GeneralRFM conversion is requested
                        with CUDA parallelization.
    :return: None if in registration phase, else the updated NRPy environment.

    Doctests:
    >>> from nrpy.helpers.generic import validate_strings, clang_format
    >>> import nrpy.c_function as cfc
    >>> import nrpy.params as par
    >>> from nrpy.reference_metric import supported_CoordSystems
    >>> supported_Parallelizations = ["openmp", "cuda"]
    >>> name = "Cart_to_xx_and_nearest_i0i1i2_assume_valid"
    >>> sympy_1_15 = tuple(int(v) for v in sp.__version__.split(".")[:2]) >= (1, 15)
    >>> for parallelization in supported_Parallelizations:
    ...    par.set_parval_from_str("parallelization", parallelization)
    ...    for CoordSystem in supported_CoordSystems:
    ...       if CoordSystem.startswith("GeneralRFM"):
    ...          continue
    ...       cfc.CFunction_dict.clear()
    ...       _ = register_CFunction_Cart_to_xx_and_nearest_i0i1i2_assume_valid(CoordSystem)
    ...       generated_str = clang_format(cfc.CFunction_dict[f'{name}__rfm__{CoordSystem}'].full_function)
    ...       validation_desc = f"{name}__{parallelization}__{CoordSystem}"
    ...       # Retain complete Newton and analytic inverse comparisons across SymPy printers.
    ...       if sympy_1_15 and CoordSystem in ("SinhSphericalv2n2", "SinhCylindricalv2n2", "SinhSymTP"):
    ...          validation_desc += "__sympy_1_15"
    ...       _ = validate_strings(generated_str, validation_desc, file_ext="cu" if parallelization == "cuda" else "c")
    Setting up reference_metric[Spherical]...
    Setting up reference_metric[SinhSpherical]...
    Setting up reference_metric[SinhSphericalv2n2]...
    Setting up reference_metric[Cartesian]...
    Setting up reference_metric[SinhCartesian]...
    Setting up reference_metric[Cylindrical]...
    Setting up reference_metric[SinhCylindrical]...
    Setting up reference_metric[SinhCylindricalv2n2]...
    Setting up reference_metric[SymTP]...
    Setting up reference_metric[SinhSymTP]...
    Setting up reference_metric[LWedgeHSinhSph]...
    Setting up reference_metric[UWedgeHSinhSph]...
    Setting up reference_metric[RingHoleySinhSpherical]...
    Setting up reference_metric[HoleySinhSpherical]...
    >>> from nrpy.infrastructures.BHaH.generalrfm_cart_to_xx import (
    ...     register_CFunction_generalrfm_Cart_to_xx,
    ... )
    >>> _run_generalrfm_fisheye_inverse_roundtrip_check("float", register_CFunction_generalrfm_Cart_to_xx)
    >>> _run_generalrfm_fisheye_inverse_roundtrip_check("double", register_CFunction_generalrfm_Cart_to_xx)
    >>> for parallelization in supported_Parallelizations:
    ...    par.set_parval_from_str("parallelization", parallelization)
    ...    cfc.CFunction_dict.clear()
    ...    _ = register_CFunction_Cart_to_xx_and_nearest_i0i1i2_assume_valid(
    ...        "Cartesian", gridding_approach="multipatch"
    ...    )
    ...    expected_names = {
    ...        f"{name}__rfm__Cartesian",
    ...        "so3_build_R_from_hats",
    ...        "so3_apply_RT_to_vector",
    ...    }
    ...    assert set(cfc.CFunction_dict) == expected_names
    ...    expected_decorator = "__host__ __device__" if parallelization == "cuda" else ""
    ...    assert all(
    ...        cfc.CFunction_dict[func_name].cfunc_decorators.strip()
    ...        == expected_decorator
    ...        for func_name in expected_names
    ...    )
    ...    generated_str = clang_format(
    ...        cfc.CFunction_dict[f"{name}__rfm__Cartesian"].full_function
    ...    )
    ...    validation_desc = f"{name}__{parallelization}__Cartesian__multipatch"
    ...    _ = validate_strings(
    ...        generated_str,
    ...        validation_desc,
    ...        file_ext="cu" if parallelization == "cuda" else "c",
    ...    )
    """
    if pcg.pcg_registration_phase():
        pcg.register_func_call(f"{__name__}.{cast(FT, cfr()).f_code.co_name}", locals())
        return None

    # Step 1: Basic setup and parameter validation.
    if gridding_approach not in {"independent grid(s)", "multipatch"}:
        raise ValueError(
            "Invalid value for 'gridding_approach'. Must be 'independent grid(s)' or 'multipatch'."
        )

    parallelization = par.parval_from_str("parallelization")
    if gridding_approach == "multipatch":
        if "so3_build_R_from_hats" not in cfc.CFunction_dict:
            so3_build_R_from_hats.register_CFunction_so3_build_R_from_hats()
        if "so3_apply_RT_to_vector" not in cfc.CFunction_dict:
            so3_apply_RT_to_vector.register_CFunction_so3_apply_RT_to_vector()

    rfm = refmetric.reference_metric[CoordSystem]
    rfm_obj = rfm
    is_generalrfm = CoordSystem.startswith("GeneralRFM")
    provider_name = getattr(rfm, "general_rfm_provider_name", "")
    provider = getattr(rfm, "general_rfm_provider", None)
    is_supported_fisheye_provider = is_generalrfm and provider_name in {
        "fisheye",
        "spheroidal_fisheye",
    }
    is_fisheye_provider = is_generalrfm and provider_name == "fisheye"
    is_spheroidal_fisheye_provider = (
        is_generalrfm and provider_name == "spheroidal_fisheye"
    )
    is_inverse_fisheye = provider_name == "inverse_fisheye"
    if is_inverse_fisheye:
        inverse_fisheye.register_CFunctions(
            rfm.general_rfm_provider_meta["num_transitions"]
        )
    if is_generalrfm and not (is_supported_fisheye_provider or is_inverse_fisheye):
        raise ValueError(
            f"GeneralRFM provider '{provider_name}' for {CoordSystem} is not yet supported in Cart_to_xx_and_nearest_i0i1i2_assume_valid."
        )
    if parallelization == "cuda" and is_generalrfm:
        raise ValueError(
            "GeneralRFM Cart_to_xx_and_nearest_i0i1i2 does not support CUDA parallelization."
        )
    local_C_vars = {"xx0", "xx1", "xx2", "Cartx", "Carty", "Cartz"} | (
        {"r", "rCart"} if is_supported_fisheye_provider else set()
    )

    namesuffix = f"_{relative_to}" if relative_to == "global_grid_center" else ""
    name = f"Cart_to_xx_and_nearest_i0i1i2_assume_valid{namesuffix}"
    ghost_zone_count = (
        "params->numerical_spacetime_nghosts"
        if use_numerical_spacetime_nghosts
        else "NGHOSTS"
    )
    params = "const params_struct *restrict params, const REAL xCart[3], REAL xx[3], int Cart_to_i0i1i2[3]"
    cfunc_decorators = (
        "__host__ __device__" if parallelization == "cuda" or device_callable else ""
    )

    desc = "Given Cartesian point (x,y,z), this function "
    if gridding_approach == "multipatch":
        desc += "first unrotates to the co-rotating frame, and then "
    desc += """unshifts the grid back to the origin to output the corresponding
            (xx0,xx1,xx2) and the "closest" (i0,i1,i2) for the given grid"""
    desc += ". The index output may be NULL when only logical coordinates are needed."

    # Step 2: Generate the core C-code for the coordinate transformation.
    core_body_list: List[str] = []
    if is_inverse_fisheye:
        n = rfm.general_rfm_provider_meta["num_transitions"]
        core_body_list.append(f"""
  const REAL physical[3]={{Cartx,Carty,Cartz}};
  REAL lambda;
  inverse_fisheye_scale__N{n}(params, physical, 0, &lambda, NULL, NULL, NULL);
  xx[0]=lambda*Cartx; xx[1]=lambda*Carty; xx[2]=lambda*Cartz;
""")
    elif is_fisheye_provider:
        # ---------------------------------------------------------------------
        # Fisheye inverse map (Cart -> xx):
        #
        #   Cart^i = (rbar(r)/r) * xx^i,   with r = ||xx|| and rbar(r) monotone.
        #
        # Taking norms gives:
        #   rCart = ||Cart|| = rbar(r)
        #
        # So we solve the 1D equation rbar(r) - rCart = 0 for r using
        # safeguarded bracketed Newton iterations,
        # then recover:
        #   xx^i = (r / rCart) * Cart^i    (with the rCart=0 limit giving xx=0).
        # ---------------------------------------------------------------------
        if provider is None:
            raise ValueError(f"GeneralRFM provider object missing for {CoordSystem}.")
        origin_body = r"""    xx[0] = (REAL)0.0;
    xx[1] = (REAL)0.0;
    xx[2] = (REAL)0.0;"""
        success_body = r"""    const REAL scale = radial_seed / rCart;
    xx[0] = scale * Cartx;
    xx[1] = scale * Carty;
    xx[2] = scale * Cartz;"""
        failure_body = rf"""      fprintf(stderr, "ERROR: bracketed inverse failed for {CoordSystem} (fisheye): rCart, x,y,z = %.15e %.15e %.15e %.15e\n",
              (double)rCart, (double)Cartx, (double)Carty, (double)Cartz);
      exit(1);"""
        fisheye_body = _generate_bracketed_radial_inverse_body(
            provider,
            ("Cartx", "Carty", "Cartz"),
            origin_body,
            success_body,
            failure_body,
        )
        core_body_list.append(fisheye_body)

    elif is_spheroidal_fisheye_provider:
        if provider is None:
            raise ValueError(f"GeneralRFM provider object missing for {CoordSystem}.")
        origin_body = r"""    xx[0] = (REAL)0.0;
    xx[1] = (REAL)0.0;
    xx[2] = (REAL)0.0;"""
        success_body = r"""    xx[0] = Cartx / lam_xy;
    xx[1] = Carty / lam_xy;
    xx[2] = Cartz / lam_z;"""
        failure_body = rf"""      fprintf(stderr, "ERROR: bracketed inverse failed for {CoordSystem} (spheroidal fisheye): rCart, x,y,z = %.15e %.15e %.15e %.15e\n",
              (double)rCart, (double)Cartx, (double)Carty, (double)Cartz);
      exit(1);"""
        spheroidal_body = _generate_bracketed_radial_inverse_body(
            provider,
            ("Cartx", "Carty", "Cartz"),
            origin_body,
            success_body,
            failure_body,
        )
        core_body_list.append(spheroidal_body)

    elif rfm_obj.requires_NewtonRaphson_for_Cart_to_xx:
        # Step 2.a: Handle mixed analytical and Newton-Raphson inversions.
        analytic_exprs: List[sp.Expr] = []
        analytic_names: List[str] = []
        for i in range(3):
            if rfm_obj.NewtonRaphson_f_of_xx[i] == sp.sympify(0):
                analytic_exprs.append(rfm_obj.Cart_to_xx[i])
                analytic_names.append(f"xx[{i}]")

        if analytic_exprs:
            core_body_list.append(
                "  // First compute analytical coordinate inversions:\n"
            )
            processed_analytic_exprs = _prepare_sympy_exprs_for_codegen(
                analytic_exprs, local_C_vars
            )
            core_body_list.append(
                ccg.c_codegen(
                    processed_analytic_exprs, analytic_names, include_braces=False
                )
            )

        core_body_list.append("""
  // Next perform safeguarded Newton-Raphson iterations as needed:
  const int ITER_MAX = 256;
  const int EXPANSION_MAX = 1024;
  const double relative_tolerance = 8.0 * (sizeof(REAL) == sizeof(float) ? FLT_EPSILON : DBL_EPSILON);
""")
        for i in range(3):
            residual: sp.Expr = rfm_obj.NewtonRaphson_f_of_xx[i]
            if residual != sp.sympify(0):
                native_coordinate = rfm_obj.xx[i]
                target_expression = -residual.subs(native_coordinate, 0)
                target = sp.Symbol(f"target{i}")
                target_c = (
                    "Cartz"
                    if i == 2
                    else (
                        "hypot(Cartx, Carty)"
                        if CoordSystem.startswith("SinhCylindrical")
                        else "hypot(hypot(Cartx, Carty), Cartz)"
                    )
                )
                # Use sinh near zero to avoid subtracting nearly equal exponentials.
                argument = sp.Wild("argument")
                residual = cast(
                    sp.Expr,
                    residual.subs(target_expression, target).replace(
                        sp.exp(argument) - sp.exp(-argument), 2 * sp.sinh(argument)
                    ),
                )
                width = next(
                    cast(sp.Symbol, symbol)
                    for symbol in residual.free_symbols
                    if str(symbol).startswith("SINHW")
                )
                sinh_ratio = sp.Symbol(f"sinh_ratio{i}")
                cosh_ratio = sp.Symbol(f"cosh_ratio{i}")
                ratios = {
                    sp.sinh(1 / width): sp.Integer(1),
                    sp.sinh(native_coordinate / width): sinh_ratio,
                    sp.cosh(native_coordinate / width): cosh_ratio,
                }
                nr_input_exprs = [
                    expression.xreplace(ratios)
                    for expression in (residual, sp.diff(residual, native_coordinate))
                ]
                nr_processed_exprs = _prepare_sympy_exprs_for_codegen(
                    nr_input_exprs,
                    local_C_vars | {str(target), str(sinh_ratio), str(cosh_ratio)},
                )
                nr_codegen_output = ccg.c_codegen(
                    nr_processed_exprs,
                    [f"f_of_xx{i}", f"fprime_of_xx{i}"],
                    include_braces=False,
                    verbose=False,
                )
                core_body_list.append(f"""
  {{
  int tolerance_has_been_met = 0;
  REAL xx{i}_lo = params->xxmin{i};
  REAL xx{i}_hi = params->xxmax{i};
  REAL xx{i} = xx{i}_lo;
  REAL f_of_xx{i}_lo = 0.0, f_of_xx{i}_hi = 0.0;
  const double target{i} = {target_c};
  const double inverse_width = 1.0 / params->{width};
  const double denominator = -expm1(-2.0 * inverse_width);
  const REAL expansion_step = fmin(1.0, xx{i}_hi - xx{i}_lo);
  int expansion_count = 0;
  int expanding_lower = 0;
  // Evaluate the endpoints and extend the bracket if needed.
  for (int iter = -2; iter < ITER_MAX; ++iter) {{
    REAL f_of_xx{i}, fprime_of_xx{i};

    {{
      const double x_scaled = xx{i} * inverse_width;
      const double abs_x_scaled = fabs(x_scaled);
      const double scaled_exp = exp((fabs(xx{i}) - 1.0) * inverse_width) / denominator;
      const double sinh_ratio{i} = copysign(scaled_exp * -expm1(-2.0 * abs_x_scaled), x_scaled);
      const double cosh_ratio{i} = scaled_exp * (1.0 + exp(-2.0 * abs_x_scaled));
{nr_codegen_output}
    }} // END BLOCK: coordinate map and derivative
    if (isnan(f_of_xx{i}) || !isfinite(target{i}))
      break;
    if (fabs(f_of_xx{i}) <= relative_tolerance * fabs(target{i})) {{
      tolerance_has_been_met = 1;
      break;
    }} // END IF: residual at roundoff
    if (iter == -2) {{
      f_of_xx{i}_lo = f_of_xx{i};
      xx{i} = xx{i}_hi;
      continue;
    }} // END IF: lower endpoint evaluated
    if (iter == -1) {{
      if (expanding_lower)
        f_of_xx{i}_lo = f_of_xx{i};
      else
        f_of_xx{i}_hi = f_of_xx{i};
      if ((f_of_xx{i}_lo < 0.0) == (f_of_xx{i}_hi < 0.0)) {{
        if (++expansion_count > EXPANSION_MAX || !(expansion_step > 0.0))
          break;
        expanding_lower = f_of_xx{i}_lo > 0.0;
        if (expanding_lower) {{
          xx{i}_lo -= expansion_step;
          xx{i} = xx{i}_lo;
        }} else {{
          xx{i}_hi += expansion_step;
          xx{i} = xx{i}_hi;
        }} // END ELSE: extend upper endpoint
        if (!isfinite(xx{i}))
          break;
        --iter;
        continue;
      }} // END IF: extend monotone bracket
    }} // END IF: check bracket signs
    else if ((f_of_xx{i}_lo < 0.0) == (f_of_xx{i} < 0.0)) {{
      xx{i}_lo = xx{i};
      f_of_xx{i}_lo = f_of_xx{i};
    }} // END ELSE IF: replace lower endpoint
    else {{
      xx{i}_hi = xx{i};
      f_of_xx{i}_hi = f_of_xx{i};
    }} // END ELSE: replace upper endpoint

    const REAL midpoint = xx{i}_lo + (REAL)0.5 * (xx{i}_hi - xx{i}_lo);
    if (midpoint == xx{i}_lo || midpoint == xx{i}_hi) {{
      // The sign change lies between adjacent logical coordinates.
      xx{i} = fabs(f_of_xx{i}_lo) <= fabs(f_of_xx{i}_hi) ? xx{i}_lo : xx{i}_hi;
      tolerance_has_been_met = 1;
      break;
    }} // END IF: adjacent representable coordinates
    if (iter >= 0 && isfinite(f_of_xx{i}) && isfinite(fprime_of_xx{i}) && fprime_of_xx{i} != (REAL)0.0) {{
      const REAL newton = xx{i} - f_of_xx{i} / fprime_of_xx{i};
      if (newton == xx{i}) {{
        // The Newton correction is below the precision of the logical coordinate.
        tolerance_has_been_met = 1;
        break;
      }} // END IF: converged in logical coordinates
      if (newton > xx{i}_lo && newton < xx{i}_hi) {{
        xx{i} = newton;
        continue;
      }} // END IF: Newton step inside bracket
    }} // END IF: attempt Newton step
    xx{i} = midpoint;
  }} // END LOOP: safeguarded Newton iterations for xx{i}
  if(!tolerance_has_been_met) {{
#ifdef __CUDA_ARCH__
    printf("ERROR: safeguarded Newton-Raphson failed for {CoordSystem}: xx{i}=%.15e, x,y,z = %.15e %.15e %.15e\\n",
           (double)xx{i}, (double)Cartx, (double)Carty, (double)Cartz);
    asm("trap;");
#else
    fprintf(stderr, "ERROR: safeguarded Newton-Raphson failed for {CoordSystem}: xx{i}=%.15e, x,y,z = %.15e %.15e %.15e\\n",
            (double)xx{i}, (double)Cartx, (double)Carty, (double)Cartz);
    exit(1);
#endif
  }} // END IF: safeguarded Newton-Raphson failed
  xx[{i}] = xx{i};
  }} // END BLOCK: inverse coordinate xx{i}
""")
    else:
        # Step 2.b: Handle purely analytical inversions.
        processed_exprs = _prepare_sympy_exprs_for_codegen(
            list(rfm_obj.Cart_to_xx), local_C_vars
        )
        core_body_list.append(
            ccg.c_codegen(
                processed_exprs,
                ["xx[0]", "xx[1]", "xx[2]"],
                include_braces=False,
            )
        )

    # Step 2.c: Add logic to find the nearest grid point index.
    core_body_list.append("""
      // A NULL index output requests logical coordinates only. In particular,
      // recoverable callers use this path to validate logical coordinates before
      // performing any floating-to-integer conversion.
      if (Cart_to_i0i1i2 == NULL)
        return;

      // Find the nearest grid indices (i0, i1, i2) for the given Cartesian coordinates (x, y, z).
      // Assuming a cell-centered grid, which follows the pattern:
      //   xx0[i0] = params->xxmin0 + ((REAL)(i0 - grid_ghost_zones) + 0.5) * params->dxx0
      // The index i0 can be derived as:
      //   i0 = (xx0[i0] - params->xxmin0) / params->dxx0 - 0.5 + grid_ghost_zones
      // Now, including typecasts:
      //   i0 = (int)((xx[0] - params->xxmin0) / params->dxx0 - 0.5 + (REAL)grid_ghost_zones)
      // C integer conversion truncates toward zero. For valid in-domain cell-centered
      // coordinates, adding 0.5 converts the center-based quantity to the nearest index:
      //   i0 = (int)((xx[0] - params->xxmin0) / params->dxx0 - 0.5 + (REAL)grid_ghost_zones + 0.5)
      // The 0.5 values cancel out:
      //   i0 =           (int)( ( xx[0] - params->xxmin0 ) / params->dxx0 + (REAL)grid_ghost_zones )
      Cart_to_i0i1i2[0] = (int)( ( xx[0] - params->xxmin0 ) / params->dxx0 + (REAL)grid_ghost_zones );
      Cart_to_i0i1i2[1] = (int)( ( xx[1] - params->xxmin1 ) / params->dxx1 + (REAL)grid_ghost_zones );
      Cart_to_i0i1i2[2] = (int)( ( xx[2] - params->xxmin2 ) / params->dxx2 + (REAL)grid_ghost_zones );
""".replace("grid_ghost_zones", ghost_zone_count))
    if rfm_obj.requires_NewtonRaphson_for_Cart_to_xx:
        core_body_list[-1] = """
      if (Cart_to_i0i1i2 == NULL)
        return;
      for (int dirn = 0; dirn < 3; ++dirn) {
        const REAL bounds[3] = {params->xxmin0, params->xxmin1, params->xxmin2};
        const REAL spacing[3] = {params->dxx0, params->dxx1, params->dxx2};
        const double index = ((double)xx[dirn] - bounds[dirn]) / spacing[dirn] + grid_ghost_zones;
        // Saturate before converting an out-of-domain index to int.
        Cart_to_i0i1i2[dirn] = index <= INT_MIN ? INT_MIN : index >= INT_MAX ? INT_MAX : (int)index;
      } // END LOOP: nearest grid indices
""".replace("grid_ghost_zones", ghost_zone_count)
    core_body = "".join(core_body_list)

    # Step 3: Assemble the full C function body.
    body_parts = ["""
  // Set (Cartx, Carty, Cartz) relative to the global (as opposed to local) grid.
  //   This local grid may be offset from the origin by adjusting
  //   (Cart_originx, Cart_originy, Cart_originz) to nonzero values.
  REAL Cartx = xCart[0];
  REAL Carty = xCart[1];
  REAL Cartz = xCart[2];
"""]
    if gridding_approach == "multipatch":
        body_parts.append("""
if(params->grid_rotates) {
  REAL R[3][3];
  REAL vU[3] = {Cartx, Carty, Cartz};
  so3_build_R_from_hats(params->cumulatively_rotated_xhatU, params->cumulatively_rotated_yhatU,
                        params->cumulatively_rotated_zhatU, R);
  so3_apply_RT_to_vector(R, vU);
  Cartx = vU[0];
  Carty = vU[1];
  Cartz = vU[2];
} // END IF: grid rotates
""")
    if relative_to == "local_grid_center":
        body_parts.append("""
  // Set the origin, (Cartx, Carty, Cartz) = (0, 0, 0), to the center of the local grid patch.
  Cartx -= params->Cart_originx;
  Carty -= params->Cart_originy;
  Cartz -= params->Cart_originz;
  {
""")
        body_parts.append(core_body)
        body_parts.append("  } // END BLOCK: Cartesian-to-grid conversion\n")
    else:
        body_parts.append(core_body)

    # Step 4: Register the C function.
    includes = ["BHaH_defines.h"]
    if gridding_approach == "multipatch" or is_inverse_fisheye:
        includes.append("BHaH_function_prototypes.h")
    if rfm_obj.requires_NewtonRaphson_for_Cart_to_xx:
        includes.extend(["<float.h>", "<limits.h>"])
    cfc.register_CFunction(
        includes=includes,
        desc=desc,
        cfunc_type="void",
        CoordSystem_for_wrapper_func=CoordSystem,
        name=name,
        params=params,
        include_CodeParameters_h=False,
        body="".join(body_parts),
        cfunc_decorators=cfunc_decorators,
    )
    return pcg.NRPyEnv()


def register_CFunction_xx_to_Cart(
    CoordSystem: str,
    gridding_approach: str = "independent grid(s)",
) -> Union[None, pcg.NRPyEnv_type]:
    """
    Convert uniform-grid coordinate (xx[0], xx[1], xx[2]) to the corresponding Cartesian coordinate.

    :param CoordSystem: The coordinate system name as a string.
    :param gridding_approach: Choices: "independent grid(s)" (default) or "multipatch".
    :raises ValueError: If `gridding_approach` is invalid, a GeneralRFM provider is
                        unsupported or missing, or GeneralRFM conversion is requested
                        with CUDA parallelization.
    :return: None if in registration phase, else the updated NRPy environment.

    Doctests:
    >>> from nrpy.helpers.generic import validate_strings, clang_format
    >>> import nrpy.c_function as cfc
    >>> import nrpy.params as par
    >>> from nrpy.reference_metric import supported_CoordSystems
    >>> supported_Parallelizations = ["openmp", "cuda"]
    >>> name = "xx_to_Cart"
    >>> for parallelization in supported_Parallelizations:
    ...    par.set_parval_from_str("parallelization", parallelization)
    ...    for CoordSystem in supported_CoordSystems:
    ...       if parallelization == "cuda" and CoordSystem.startswith("GeneralRFM"):
    ...          continue
    ...       # SymPy master prints these sums in a different term order from SymPy 1.14.
    ...       if CoordSystem in ("LWedgeHSinhSph", "UWedgeHSinhSph", "GeneralRFM_fisheyeN2"):
    ...          continue
    ...       cfc.CFunction_dict.clear()
    ...       _ = register_CFunction_xx_to_Cart(CoordSystem)
    ...       generated_str = clang_format(cfc.CFunction_dict[f'{name}__rfm__{CoordSystem}'].full_function)
    ...       validation_desc = f"{name}__{parallelization}__{CoordSystem}"
    ...       validate_strings(generated_str, validation_desc, file_ext="cu" if parallelization == "cuda" else "c")
    >>> for parallelization in supported_Parallelizations:
    ...    par.set_parval_from_str("parallelization", parallelization)
    ...    cfc.CFunction_dict.clear()
    ...    _ = register_CFunction_xx_to_Cart(
    ...        "Cartesian", gridding_approach="multipatch"
    ...    )
    ...    expected_names = {
    ...        f"{name}__rfm__Cartesian",
    ...        "so3_build_R_from_hats",
    ...        "so3_apply_R_to_vector",
    ...    }
    ...    assert set(cfc.CFunction_dict) == expected_names
    ...    expected_decorator = "__host__ __device__" if parallelization == "cuda" else ""
    ...    assert all(
    ...        cfc.CFunction_dict[func_name].cfunc_decorators.strip()
    ...        == expected_decorator
    ...        for func_name in expected_names
    ...    )
    ...    generated_str = clang_format(
    ...        cfc.CFunction_dict[f"{name}__rfm__Cartesian"].full_function
    ...    )
    ...    validation_desc = f"{name}__{parallelization}__Cartesian__multipatch"
    ...    _ = validate_strings(
    ...        generated_str,
    ...        validation_desc,
    ...        file_ext="cu" if parallelization == "cuda" else "c",
    ...    )
    >>> par.set_parval_from_str("parallelization", "openmp")
    >>> cfc.CFunction_dict.clear()
    >>> _ = register_CFunction_xx_to_Cart("Cartesian")
    >>> assert not {
    ...     "so3_build_R_from_hats",
    ...     "so3_apply_R_to_vector",
    ...     "so3_apply_RT_to_vector",
    ... } & set(cfc.CFunction_dict)
    >>> converter_registrars = (
    ...     register_CFunction_Cart_to_xx_and_nearest_i0i1i2_assume_valid,
    ...     register_CFunction_xx_to_Cart,
    ... )
    >>> for registrar_order in (converter_registrars, converter_registrars[::-1]):
    ...     cfc.CFunction_dict.clear()
    ...     for registrar in registrar_order:
    ...         _ = registrar("Cartesian", gridding_approach="multipatch")
    ...     assert set(cfc.CFunction_dict) == {
    ...         "Cart_to_xx_and_nearest_i0i1i2_assume_valid__rfm__Cartesian",
    ...         "xx_to_Cart__rfm__Cartesian",
    ...         "so3_build_R_from_hats",
    ...         "so3_apply_R_to_vector",
    ...         "so3_apply_RT_to_vector",
    ...     }
    """
    if pcg.pcg_registration_phase():
        pcg.register_func_call(f"{__name__}.{cast(FT, cfr()).f_code.co_name}", locals())
        return None

    # Step 1: Basic setup and parameter validation.
    if gridding_approach not in {"independent grid(s)", "multipatch"}:
        raise ValueError(
            "Invalid value for 'gridding_approach'. Must be 'independent grid(s)' or 'multipatch'."
        )

    parallelization = par.parval_from_str("parallelization")
    if gridding_approach == "multipatch":
        if "so3_build_R_from_hats" not in cfc.CFunction_dict:
            so3_build_R_from_hats.register_CFunction_so3_build_R_from_hats()
        if "so3_apply_R_to_vector" not in cfc.CFunction_dict:
            so3_apply_R_to_vector.register_CFunction_so3_apply_R_to_vector()

    rfm = refmetric.reference_metric[CoordSystem]
    is_generalrfm = CoordSystem.startswith("GeneralRFM")
    provider_name = getattr(rfm, "general_rfm_provider_name", "")
    provider = getattr(rfm, "general_rfm_provider", None)
    is_supported_fisheye_provider = is_generalrfm and provider_name in {
        "fisheye",
        "spheroidal_fisheye",
    }
    is_fisheye_provider = is_generalrfm and provider_name == "fisheye"
    is_spheroidal_fisheye_provider = (
        is_generalrfm and provider_name == "spheroidal_fisheye"
    )
    is_inverse_fisheye = provider_name == "inverse_fisheye"
    if is_inverse_fisheye:
        inverse_fisheye.register_CFunctions(
            rfm.general_rfm_provider_meta["num_transitions"]
        )
    if is_generalrfm and not (is_supported_fisheye_provider or is_inverse_fisheye):
        raise ValueError(
            f"GeneralRFM provider '{provider_name}' for {CoordSystem} is not yet supported in xx_to_Cart."
        )
    if parallelization == "cuda" and is_generalrfm:
        raise ValueError("GeneralRFM xx_to_Cart does not support CUDA parallelization.")

    local_C_vars = {"xx0", "xx1", "xx2"} | (
        {"r"} if is_supported_fisheye_provider else set()
    )

    # Step 2: Prepare SymPy expressions for C code generation.
    if is_inverse_fisheye:
        n = rfm.general_rfm_provider_meta["num_transitions"]
        body = rf"""
REAL physical[3];
if (inverse_fisheye_solve__N{n}(params, xx, physical)) {{
  fprintf(stderr, "Inverse spheroidal fisheye coordinate solve failed.\n"); exit(1);
}}
xCart[0]=physical[0]+params->Cart_originx;
xCart[1]=physical[1]+params->Cart_originy;
xCart[2]=physical[2]+params->Cart_originz;
"""
    elif is_fisheye_provider:
        if provider is None:
            raise ValueError(f"GeneralRFM provider object missing for {CoordSystem}.")
        r_local = sp.Symbol("r", real=True, nonnegative=True)
        rbar_unscaled, _, _, _ = provider.radius_map_unscaled_and_derivs_closed_form(
            r_local
        )
        rbar_expr = provider.c * rbar_unscaled
        processed_expr = _prepare_sympy_exprs_for_codegen(
            [rbar_expr], local_C_vars | {"r"}
        )
        rbar_codegen = ccg.c_codegen(
            processed_expr, ["rbar"], include_braces=False, verbose=False
        )

        body = f"""
const REAL xx0 = xx[0];
const REAL xx1 = xx[1];
const REAL xx2 = xx[2];
const REAL r2 = xx0*xx0 + xx1*xx1 + xx2*xx2;

if(r2 <= (REAL)0.0) {{
  // Fisheye map sends the origin to the origin (plus any patch offset).
  xCart[0] = params->Cart_originx;
  xCart[1] = params->Cart_originy;
  xCart[2] = params->Cart_originz;
}} else {{
  const REAL r = sqrt(r2);
  REAL rbar;
{rbar_codegen}

  const REAL lam = rbar / r;

  xCart[0] = lam*xx0 + params->Cart_originx;
  xCart[1] = lam*xx1 + params->Cart_originy;
  xCart[2] = lam*xx2 + params->Cart_originz;
}}
"""
    elif is_spheroidal_fisheye_provider:
        if provider is None:
            raise ValueError(f"GeneralRFM provider object missing for {CoordSystem}.")
        raw_xx_to_Cart_exprs = [
            provider.xx_to_CartU[i] + gri.Cart_origin[i] for i in range(3)
        ]
        processed_exprs = _prepare_sympy_exprs_for_codegen(
            raw_xx_to_Cart_exprs, local_C_vars
        )
        codegen_results = ccg.c_codegen(
            processed_exprs,
            ["xCart[0]", "xCart[1]", "xCart[2]"],
            include_braces=False,
        )
        body = (
            """
const REAL xx0 = xx[0];
const REAL xx1 = xx[1];
const REAL xx2 = xx[2];
const REAL r2 = xx0*xx0 + xx1*xx1 + xx2*xx2;

if(r2 <= (REAL)0.0) {
  xCart[0] = params->Cart_originx;
  xCart[1] = params->Cart_originy;
  xCart[2] = params->Cart_originz;
} // END IF: raw spheroidal origin
else {
"""
            + codegen_results
            + """
} // END ELSE: nonzero spheroidal radius
"""
        )
    else:
        raw_xx_to_Cart_exprs = [
            rfm.xx_to_Cart[i] + gri.Cart_origin[i] for i in range(3)
        ]
        processed_exprs = _prepare_sympy_exprs_for_codegen(
            raw_xx_to_Cart_exprs, local_C_vars
        )

        # Step 3: Construct the full C function body.
        codegen_results = ccg.c_codegen(
            processed_exprs,
            ["xCart[0]", "xCart[1]", "xCart[2]"],
        )
        body = """
const REAL xx0 = xx[0];
const REAL xx1 = xx[1];
const REAL xx2 = xx[2];
""" + codegen_results

    if gridding_approach == "multipatch":
        body += """
if(params->grid_rotates) {
  REAL R[3][3];
  so3_build_R_from_hats(params->cumulatively_rotated_xhatU, params->cumulatively_rotated_yhatU,
                        params->cumulatively_rotated_zhatU, R);
  so3_apply_R_to_vector(R, xCart);
} // END IF: grid rotates
"""

    if gridding_approach == "multipatch":
        desc = """Compute Cartesian coordinates {x, y, z} = {xCart[0], xCart[1], xCart[2]} in terms of
local grid coordinates {xx[0][i0], xx[1][i1], xx[2][i2]} = {xx0, xx1, xx2},
taking into account the possibility that the origin of this grid is off-center,
 and the grid is rotated."""
    else:
        desc = """Compute Cartesian coordinates {x, y, z} = {xCart[0], xCart[1], xCart[2]} from the
local coordinate vector {xx[0], xx[1], xx[2]} = {xx0, xx1, xx2},
taking into account the possibility that the origin of this grid is off-center."""

    # Step 4: Register the C function.
    cfc.register_CFunction(
        includes=(
            ["BHaH_defines.h", "BHaH_function_prototypes.h"]
            if gridding_approach == "multipatch" or is_inverse_fisheye
            else ["BHaH_defines.h"]
        ),
        desc=desc,
        cfunc_type="void",
        CoordSystem_for_wrapper_func=CoordSystem,
        name="xx_to_Cart",
        params="const params_struct *restrict params, const REAL xx[3], REAL xCart[3]",
        include_CodeParameters_h=False,
        body=body,
        cfunc_decorators="__host__ __device__" if parallelization == "cuda" else "",
    )
    return pcg.NRPyEnv()


if __name__ == "__main__":
    import doctest
    import sys

    results = doctest.testmod()

    if results.failed > 0:
        print(f"Doctest failed: {results.failed} of {results.attempted} test(s)")
        sys.exit(1)
    else:
        print(f"Doctest passed: All {results.attempted} test(s) passed")
