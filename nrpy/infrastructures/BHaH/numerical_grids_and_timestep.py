# nrpy/infrastructures/BHaH/numerical_grids_and_timestep.py
"""
Register numerical_grids_and_timestep() C function, as well as functions called by this one.

These functions set up numerical grids for use within the BHaH infrastructure.

Author: Zachariah B. Etienne
        zachetie **at** gmail **dot* com
"""

from inspect import currentframe as cfr
from types import FrameType as FT
from typing import Dict, List, Optional, Set, Tuple, Union, cast

import sympy as sp

import nrpy.c_codegen as ccg
import nrpy.c_function as cfc
import nrpy.helpers.parallel_codegen as pcg
import nrpy.helpers.parallelization.utilities as parallel_utils
import nrpy.params as par
import nrpy.reference_metric as refmetric
from nrpy.equations.generalrfm.fisheye import (
    GeneralRFMFisheye,
    GeneralRFMSpheroidalFisheye,
)
from nrpy.helpers.expression_utils import (
    generate_definition_header,
    get_params_commondata_symbols_from_expr_list,
)
from nrpy.infrastructures import BHaH
from nrpy.infrastructures.BHaH import inverse_fisheye


def _gridfunction_index_checks(params: str) -> str:
    """
    Check signed point and field offsets before allocating gridfunctions.

    :param params: C pointer to the unsplit or chare-local grid parameters.
    :return: C code checking IDX3 and IDX4pt for positive ghosted lengths.
    """
    return rf"""
if ({params}->Nxx_plus_2NGHOSTS0 > INT_MAX / {params}->Nxx_plus_2NGHOSTS1 / {params}->Nxx_plus_2NGHOSTS2) {{
  fprintf(stderr, "Grid size exceeds the range of IDX3\n");
  exit(EXIT_FAILURE);
}}
// IDX4pt uses signed integer offsets within each field group.
#if defined(NUM_EVOL_GFS) && defined(NUM_AUXEVOL_GFS)
const int points = {params}->Nxx_plus_2NGHOSTS0 * {params}->Nxx_plus_2NGHOSTS1 * {params}->Nxx_plus_2NGHOSTS2;
if (NUM_EVOL_GFS > INT_MAX / points || NUM_AUXEVOL_GFS > INT_MAX / points) {{
  fprintf(stderr, "Grid size exceeds the range of IDX4pt\n");
  exit(EXIT_FAILURE);
}}
#endif
"""


def register_CFunction_numerical_grid_params_Nxx_dxx_xx(
    CoordSystem: str, Nxx_dict: Dict[str, List[int]], enable_CurviBCs: bool = False
) -> None:
    """
    Register a C function to set up a cell-centered grid of size grid_physical_size.
       Set params: Nxx, Nxx_plus_2NGHOSTS, dxx, invdxx, and xx.

    :param CoordSystem: The coordinate system used for the simulation.
    :param enable_CurviBCs: Check the outer extrapolation stencil and short boundary indices.
    :param Nxx_dict: A dictionary that maps coordinate systems to lists containing the number of grid points along each direction.

    :raises ValueError: If CoordSystem is not in Nxx_dict.

    Doctests:
    >>> from nrpy.helpers.generic import validate_strings
    >>> import nrpy.c_function as cfc
    >>> import nrpy.params as par
    >>> from nrpy.reference_metric import unittest_CoordSystems
    >>> supported_Parallelizations = ["openmp", "cuda"]
    >>> name = "numerical_grid_params_Nxx_dxx_xx"
    >>> Nxx_dict = { k : [72, 12, 8] for k in unittest_CoordSystems }
    >>> for parallelization in supported_Parallelizations:
    ...    par.set_parval_from_str("parallelization", parallelization)
    ...    for CoordSystem in unittest_CoordSystems:
    ...       cfc.CFunction_dict.clear()
    ...       register_CFunction_numerical_grid_params_Nxx_dxx_xx(CoordSystem, Nxx_dict)
    ...       generated_str = cfc.CFunction_dict[f'{name}__rfm__{CoordSystem}'].full_function
    ...       validation_desc = f"{name}__{parallelization}__{CoordSystem}"
    ...       validate_strings(generated_str, validation_desc, file_ext="cu" if parallelization == "cuda" else "c")
    """
    if CoordSystem not in Nxx_dict:
        raise ValueError(
            f"{CoordSystem} is not in Nxx_dict = {Nxx_dict}. Please add it."
        )

    includes = ["BHaH_defines.h", "BHaH_function_prototypes.h", "limits.h"]
    desc = """Initializes a cell-centered grid in the local coordinate system based on physical dimensions (grid_physical_size).

Inputs:
- Nx[] inputs: Specifies new grid dimensions, if needed.
- params.convergence_factor (set to 1.0 by default): Factor by which grid resolution is increased; set to 1.0 by default.
- apply_convergence_factor_and_set_xxminmax_defaults: Whether to apply convergence factor, and set xxmin[3], xxmax[3] to default values set in reference_metric.py.

Parameter outputs:
- Nxx: Number of grid points in each direction.
- Nxx_plus_2NGHOSTS: Total grid points including ghost zones.
- dxx: Grid spacing.
- invdxx: Inverse of grid spacing.

Grid setup output:
- xx: Coordinate values for each (cell-centered) grid point.
"""
    parallelization = par.parval_from_str("parallelization")
    cfunc_type = "void"
    name = "numerical_grid_params_Nxx_dxx_xx"
    params = "const commondata_struct *restrict commondata, params_struct *restrict params, REAL *restrict xx[3], const int Nx[3], const bool apply_convergence_factor_and_set_xxminmax_defaults".replace(
        "REAL *restrict xx[3]",
        "REAL * xx[3]" if parallelization in ["cuda"] else "REAL *restrict xx[3]",
    )
    body = "// Set default values for the grid resolution in each dimension.\n"
    for dirn in range(3):
        body += f"params->Nxx{dirn} = {Nxx_dict[CoordSystem][dirn]};\n"
    body += """
// If all components of Nx[] are set to valid values (i.e., not -1), override the default values with Nx[].
if( Nx[0]!=-1 && Nx[1]!=-1 && Nx[2]!=-1 ) {
"""
    for dirn in range(3):
        body += f"params->Nxx{dirn} = Nx[{dirn}];\n"
    rfm = refmetric.reference_metric[CoordSystem]
    minimum = "1"
    if enable_CurviBCs:
        # Quadratic extrapolation needs three interior cells at outer faces.
        # Wedges have Cartesian boundary topology. The ring also has outer
        # theta faces and needs enough cells to keep theta ghosts off the poles.
        if CoordSystem == "RingHoleySinhSpherical":
            minimum = (
                "(axis == 0 ? 3 : axis == 1 ? (2*NGHOSTS > 3 ? 2*NGHOSTS : 3) : 1)"
            )
        elif rfm.EigenCoord == "Cartesian":
            minimum = "3"
        elif rfm.EigenCoord == "Cylindrical":
            minimum = "(axis == 1 ? 1 : 3)"
        else:
            minimum = "(axis == 0 ? 3 : 1)"
    body += rf"""}}
snprintf(params->CoordSystemName, 100, "{CoordSystem}");

// Validate scaled lengths before converting them to grid indices.
int *length[3] = {{&params->Nxx0, &params->Nxx1, &params->Nxx2}};
for (int axis = 0; axis < 3; ++axis) {{
  const int n = *length[axis];
  // Round the product in REAL and preserve unscaled integer lengths exactly.
  const double scaled = apply_convergence_factor_and_set_xxminmax_defaults && n != 2
                        ? (REAL)(n * commondata->convergence_factor) : (double)n;
  if (n <= 0 || !isfinite(scaled) || scaled < {minimum} || scaled > {"SHRT_MAX + 1" if enable_CurviBCs else "INT_MAX"} - 2*NGHOSTS) {{
    fprintf(stderr, "Invalid grid length %g along axis %d\n", scaled, axis);
    exit(EXIT_FAILURE);
  }}
  *length[axis] = (int)scaled;
}} // END LOOP: for axis over grid dimensions

// Set the full grid size; including the ghostzones (of width NGHOSTS) on the boundaries.
params->Nxx_plus_2NGHOSTS0 = params->Nxx0 + 2*NGHOSTS;
params->Nxx_plus_2NGHOSTS1 = params->Nxx1 + 2*NGHOSTS;
params->Nxx_plus_2NGHOSTS2 = params->Nxx2 + 2*NGHOSTS;

#if defined(IDX3GENERAL_64)
// superB maps global points in 64 bits and stores fields on each chare.
if (params->Nxx_plus_2NGHOSTS0 > INT64_MAX / params->Nxx_plus_2NGHOSTS1 / params->Nxx_plus_2NGHOSTS2) {{
  fprintf(stderr, "Grid size exceeds the range of IDX3GENERAL_64\n");
  exit(EXIT_FAILURE);
}}
#else
{_gridfunction_index_checks("params")}
#endif

"""
    # Set grid_physical_size & grid_hole_radius
    body += """{
#include "set_CodeParameters.h"
// Set grid size to a function of grid_physical_size (grid_physical_size set in set_CodeParameters.h above):
"""
    for key, value in rfm.grid_physical_size_dict.items():
        body += f"params->{key} = {value};\n"
    body += "}\n"

    if getattr(rfm, "general_rfm_provider_name", "") == "inverse_fisheye":
        n = rfm.general_rfm_provider_meta["num_transitions"]
        inverse_fisheye.register_CFunctions(n)
        for key in ("a", "R", "Rz", "w"):
            for j in range(1, n + 1):
                body += f"params->inverse_fisheye_{key}{j} = commondata->inverse_fisheye_phys_{key}{j};\n"
        for j in range(1, n + 1):
            body += f"if (params->inverse_fisheye_Rz{j} == 0) params->inverse_fisheye_Rz{j} = params->inverse_fisheye_R{j};\n"
        body += f"inverse_fisheye_normalize__N{n}(params);\n"

    # Set grid_hole_radius
    if "Holey" in CoordSystem or "Wedge" in CoordSystem:
        body += """{
#include "set_CodeParameters.h"
// Set grid hole radius to a function of grid_hole_radius (grid_hole_radius set in set_CodeParameters.h above):
"""
        for key, value in rfm.grid_hole_radius_dict.items():
            body += f"params->{key} = {value};\n"
        body += "}\n"

    # Set minimum and maximum values of xx[][] for each grid.
    body += """if (apply_convergence_factor_and_set_xxminmax_defaults) {
#include "set_CodeParameters.h"
// Set {xxmin[], xxmax[]} to default values, which could be functions of other rfm params (set in set_CodeParameters.h above):
"""
    for minmax in ["min", "max"]:
        for dirn in range(3):
            rfm_value = rfm.xxmin[dirn] if minmax == "min" else rfm.xxmax[dirn]
            body += f"params->xx{minmax}{dirn} = {rfm_value};\n"
    body += "}\n"

    # Set quantities that depend on Nxx and {xxmin, xxmax}, then set up coordinate arrays xx[3][Nxxi].
    body += """
// Set quantities that depend on Nxx and {xxmin, xxmax}: dxx, invdxx.
params->dxx0 = (params->xxmax0 - params->xxmin0) / ((REAL)params->Nxx0);
params->dxx1 = (params->xxmax1 - params->xxmin1) / ((REAL)params->Nxx1);
params->dxx2 = (params->xxmax2 - params->xxmin2) / ((REAL)params->Nxx2);

params->invdxx0 = ((REAL)params->Nxx0) / (params->xxmax0 - params->xxmin0);
params->invdxx1 = ((REAL)params->Nxx1) / (params->xxmax1 - params->xxmin1);
params->invdxx2 = ((REAL)params->Nxx2) / (params->xxmax2 - params->xxmin2);

// Set up uniform, cell-centered, topologically Cartesian numerical grid,
//   centered at (xxmin[i] + xxmax[i])/2 in direction i, and store
//   {xx[0], xx[1], xx[2]} arrays.
BHAH_MALLOC(xx[0], sizeof(REAL) * params->Nxx_plus_2NGHOSTS0);
BHAH_MALLOC(xx[1], sizeof(REAL) * params->Nxx_plus_2NGHOSTS1);
BHAH_MALLOC(xx[2], sizeof(REAL) * params->Nxx_plus_2NGHOSTS2);
""".replace(
        "BHAH_MALLOC",
        "BHAH_MALLOC_DEVICE" if parallelization not in ["openmp"] else "BHAH_MALLOC",
    )

    if parallelization in ["cuda"]:
        body += (
            "cpyHosttoDevice_params__constant(params, params->grid_idx % NUM_STREAMS);"
        )

    prefunc = (
        """
        #define SET_XX_CELL_CENTERED_COORDS(COORD_DIR) \
        const int index  = blockIdx.x * blockDim.x + threadIdx.x; \
        const int stride = blockDim.x * gridDim.x; \
        static constexpr REAL onehalf = 1.0 / 2.0; \
        for (int j = index; j < d_params[streamid].Nxx_plus_2NGHOSTS##COORD_DIR; j+=stride) { \
            xx##COORD_DIR[j] = d_params[streamid].xxmin##COORD_DIR + ((REAL)(j - NGHOSTS) + onehalf) * d_params[streamid].dxx##COORD_DIR;\
        }
        """
        if parallelization == "cuda"
        else """
        #define SET_XX_CELL_CENTERED_COORDS(COORD_DIR) \
        static const REAL onehalf = 1.0 / 2.0; \
        for (int j = 0; j < params->Nxx_plus_2NGHOSTS##COORD_DIR; j+=1) { \
            xx##COORD_DIR[j] = params->xxmin##COORD_DIR + ((REAL)(j - NGHOSTS) + onehalf) * params->dxx##COORD_DIR;\
        }
        """
    )
    for i in range(3):
        kernel_body = f"SET_XX_CELL_CENTERED_COORDS({i});"
        # Kernel name
        kernel_name: str = f"initialize_grid_xx{i}"
        # Comments
        comments = f"Kernel to compute xx{i} coordinates."

        # Prepare the argument dicts
        arg_dict_cuda = {
            f"xx{i}": "REAL *restrict",
        }
        arg_dict_host = {
            "params": "const params_struct *restrict",
            **arg_dict_cuda,
        }

        # We replicate the original approach of computing param_streamid in the body for CUDA
        # so define_param_streamid=True, which forces the helper to insert that line.
        new_prefunc, new_body = parallel_utils.generate_kernel_and_launch_code(
            kernel_name,
            kernel_body,
            arg_dict_cuda,
            arg_dict_host,
            par.parval_from_str("parallelization"),
            cfunc_type="static void",
            comments=comments,
            launchblock_with_braces=True,
            launch_dict={
                "blocks_per_grid": [
                    f"(params->Nxx_plus_2NGHOSTS{i} + threads_in_x_dir - 1) / threads_in_x_dir"
                ],
                "stream": "",
            },
            thread_tiling_macro_suffix="DEFAULT",
        )
        prefunc += new_prefunc
        body += new_body.replace(f"xx{i})", f"xx[{i}])")

    cfc.register_CFunction(
        prefunc=prefunc,
        includes=includes,
        desc=desc,
        cfunc_type=cfunc_type,
        CoordSystem_for_wrapper_func=CoordSystem,
        name=name,
        params=params,
        include_CodeParameters_h=False,  # keep this False or regret having to debug the mess.
        body=body,
    )


def register_CFunction_ds_min_radial_like_dirns_single_pt(
    CoordSystem: str,
) -> None:
    """
    Register a C function to find the minimum grid spacing ds_min_radial_like_dirns, the ds_min in radial-like directions only.

    ds_min_radial_like_dirns is the minimum spacing between neighboring gridpoints on a numerical grid.

    :param CoordSystem: The coordinate system of the numerical grid.
    """
    includes = ["BHaH_defines.h", "BHaH_function_prototypes.h"]
    desc = "Examining only radial-like (non-angular) directions at a given point on a numerical grid, find the minimum grid spacing ds_min."
    cfunc_type = "void"
    name = "ds_min_radial_like_dirns_single_pt"
    params = "const params_struct *restrict params, const REAL xx0, const REAL xx1, const REAL xx2, REAL *restrict ds_min_radial_like_dirns"
    rfm = refmetric.reference_metric[CoordSystem]
    if getattr(rfm, "general_rfm_provider_name", "") == "inverse_fisheye":
        body = inverse_fisheye.spacing_body(
            rfm.general_rfm_provider_meta["num_transitions"], "ds_min_radial_like_dirns"
        )
        cfc.register_CFunction(
            includes=includes,
            desc=desc,
            cfunc_type=cfunc_type,
            CoordSystem_for_wrapper_func=CoordSystem,
            name=name,
            params=params,
            include_CodeParameters_h=False,
            body=body,
        )
        return
    body = "MAYBE_UNUSED REAL ds0=1e38, ds1=1e38, ds2=1e38;\n"
    ds_exprs = ds_min_single_pt_exprs(CoordSystem)
    if ds_exprs is None:
        body += (
            f'fprintf(stderr, "ERROR in {name}__rfm__{CoordSystem}: ds_min for non-fisheye GeneralRFM is not yet supported.\\n");\n'
            "exit(1);\n"
        )
        cfc.register_CFunction(
            includes=includes,
            desc=desc,
            cfunc_type=cfunc_type,
            CoordSystem_for_wrapper_func=CoordSystem,
            name=name,
            params=params,
            include_CodeParameters_h=False,
            body=body,
        )
        return
    ds_expr_list = [ds_exprs[dirn] for dirn in rfm.radial_like_dirns]
    ds_str_list = [f"ds{dirn}" for dirn in rfm.radial_like_dirns]
    param_symbols, _ = get_params_commondata_symbols_from_expr_list(ds_expr_list)
    params_definitions = (
        generate_definition_header(
            param_symbols,
            enable_intrinsics=False,
            var_access=parallel_utils.get_params_access("openmp"),
        )
        + "\n"
    )
    body += params_definitions + ccg.c_codegen(
        ds_expr_list,
        ds_str_list,
        include_braces=False,
    )
    body += "*ds_min_radial_like_dirns = NRPYMIN(ds0, NRPYMIN(ds1, ds2));\n"
    cfc.register_CFunction(
        includes=includes,
        desc=desc,
        cfunc_type=cfunc_type,
        CoordSystem_for_wrapper_func=CoordSystem,
        name=name,
        params=params,
        include_CodeParameters_h=False,
        body=body,
    )


def ds_min_single_pt_exprs(CoordSystem: str) -> Optional[List[sp.Expr]]:
    """
    Return physical grid-spacing expressions along all three coordinate lines.

    :param CoordSystem: The coordinate system of the numerical grid.

    :return: The three spacing expressions, or None for an unsupported
        non-fisheye GeneralRFM coordinate system.
    :raises ValueError: If a fisheye GeneralRFM provider is unavailable.
    """
    if CoordSystem.startswith("GeneralRFM") and not CoordSystem.startswith(
        ("GeneralRFM_fisheyeN", "GeneralRFM_spheroidal_fisheyeN")
    ):
        return None
    rfm = refmetric.reference_metric[CoordSystem]
    dxx = sp.symbols("dxx0 dxx1 dxx2", real=True)
    provider_name = getattr(rfm, "general_rfm_provider_name", None)
    if provider_name in ("fisheye", "spheroidal_fisheye"):
        provider = rfm.general_rfm_provider
        if not isinstance(
            provider,
            (
                GeneralRFMFisheye,
                GeneralRFMSpheroidalFisheye,
            ),
        ):
            raise ValueError(f"GeneralRFM provider object missing for {CoordSystem}.")
        # Coordinate-line length for a nonorthogonal fisheye metric.
        return [
            sp.sqrt(sp.Abs(provider.ghatDD[i][i])) * sp.Abs(dxx[i]) for i in range(3)
        ]
    if CoordSystem.startswith("GeneralRFM"):
        return None
    return [sp.Abs(rfm.scalefactor_orthog[i] * dxx[i]) for i in range(3)]


def register_CFunction_ds_min_single_pt(
    CoordSystem: str,
) -> None:
    """
    Register a C function to find the minimum grid spacing ds_min.

    ds_min is the minimum spacing between neighboring gridpoints on a numerical grid.

    :param CoordSystem: The coordinate system of the numerical grid.

    Doctests:
    >>> from nrpy.helpers.generic import validate_strings, clang_format
    >>> import nrpy.c_function as cfc
    >>> import nrpy.params as par
    >>> from nrpy.reference_metric import unittest_CoordSystems
    >>> supported_Parallelizations = ["openmp", "cuda"]
    >>> name = "ds_min_single_pt"
    >>> sympy_1_15 = tuple(int(v) for v in sp.__version__.split(".")[:2]) >= (1, 15)
    >>> for parallelization in supported_Parallelizations:
    ...    par.set_parval_from_str("parallelization", parallelization)
    ...    for CoordSystem in unittest_CoordSystems:
    ...       cfc.CFunction_dict.clear()
    ...       register_CFunction_ds_min_single_pt(CoordSystem)
    ...       generated_str = clang_format(cfc.CFunction_dict[f'{name}__rfm__{CoordSystem}'].full_function)
    ...       validation_desc = f"{name}__{parallelization}__{CoordSystem}"
    ...       # Curvilinear scale factors must be checked with either SymPy printer.
    ...       if sympy_1_15 and CoordSystem != "Cartesian":
    ...          validation_desc += "__sympy_1_15"
    ...       validate_strings(generated_str, validation_desc, file_ext="cu" if parallelization == "cuda" else "c")
    Setting up reference_metric[SinhSymTP]...
    Setting up reference_metric[HoleySinhSpherical]...
    Setting up reference_metric[Cartesian]...
    Setting up reference_metric[SinhCylindricalv2n2]...
    """
    # dxx{0,1,2} must be registered or it won't be declared at the top of the function.
    # fmt: off
    for j in range(3):
        _ = par.CodeParameter("REAL", __name__, f"dxx{j}", add_to_parfile=False, add_to_set_CodeParameters_h=True)
    # fmt: on

    includes = ["BHaH_defines.h", "BHaH_function_prototypes.h"]
    desc = "Examining all three directions at a given point on a numerical grid, find the minimum grid spacing ds_min."
    cfunc_type = "void"
    name = "ds_min_single_pt"
    params = "const params_struct *restrict params, const REAL xx0, const REAL xx1, const REAL xx2, REAL *restrict ds_min"
    rfm = refmetric.reference_metric[CoordSystem]
    if getattr(rfm, "general_rfm_provider_name", "") == "inverse_fisheye":
        body = inverse_fisheye.spacing_body(
            rfm.general_rfm_provider_meta["num_transitions"], "ds_min"
        )
        cfc.register_CFunction(
            includes=includes,
            desc=desc,
            cfunc_type=cfunc_type,
            CoordSystem_for_wrapper_func=CoordSystem,
            name=name,
            params=params,
            include_CodeParameters_h=False,
            body=body,
        )
        return
    expr_list = ds_min_single_pt_exprs(CoordSystem)
    if expr_list is None:
        body = (
            f'fprintf(stderr, "ERROR in {name}__rfm__{CoordSystem}: ds_min for non-fisheye GeneralRFM is not yet supported.\\n");\n'
            "exit(1);\n"
        )
        cfc.register_CFunction(
            includes=includes,
            desc=desc,
            cfunc_type=cfunc_type,
            CoordSystem_for_wrapper_func=CoordSystem,
            name=name,
            params=params,
            include_CodeParameters_h=False,
            body=body,
        )
        return
    body = ccg.c_codegen(
        expr_list,
        ["const REAL ds0", "const REAL ds1", "const REAL ds2"],
        include_braces=False,
    )
    body += "*ds_min = NRPYMIN(ds0, NRPYMIN(ds1, ds2));\n"

    parallelization = par.parval_from_str("parallelization")
    param_symbols, _ = get_params_commondata_symbols_from_expr_list(expr_list)
    params_definitions = generate_definition_header(
        param_symbols,
        enable_intrinsics=False,
        var_access=parallel_utils.get_params_access("openmp"),
    )

    kernel_body = f"{params_definitions}\n{body}"
    cfunc_decorators = "__host__ __device__" if parallelization == "cuda" else ""
    cfc.register_CFunction(
        includes=includes,
        desc=desc,
        cfunc_type=cfunc_type,
        CoordSystem_for_wrapper_func=CoordSystem,
        name=name,
        params=params,
        include_CodeParameters_h=False,
        body=kernel_body,
        cfunc_decorators=cfunc_decorators,
    )


def generate_grid_minimum_gridspacing_prefunc() -> Tuple[str, str]:
    """
    Compute global minimum of grid spacing.

    The timestep is determined by the relation dt = CFL_FACTOR * ds_min, where ds_min
    is the minimum spacing between neighboring gridpoints on a numerical grid.

    :return: Tuple of prefunc and function_launch code strings.
    """
    comments = "Kernel to find minimum grid spacing."
    cfunc_type = "static void"
    # Kernel name
    name = "compute_ds_min"
    params = "params_struct *restrict params"
    parallelization = par.parval_from_str("parallelization")
    for i in range(3):
        params += f", REAL *restrict xx{i}"
    loop_body = (
        r"""REAL local_ds_min;
    ds_min_single_pt(params, xx0[i0], xx1[i1], xx2[i2], &local_ds_min);
    ds_min = NRPYMIN(ds_min, local_ds_min);
    """
        if parallelization not in ["cuda"]
        else r"""ds_min_single_pt(params, xx0[i0], xx1[i1], xx2[i2], &ds_min[IDX3(i0, i1, i2)]);
    """
    )
    body = parallel_utils.get_loop_parameters(parallelization)
    OMP_custom_pragma: str = ""
    if parallelization != "cuda":
        body += "REAL ds_min = 1e38;\n"
        OMP_custom_pragma = "#pragma omp parallel for reduction(min:ds_min)"
    body += rf"""{BHaH.simple_loop.simple_loop(
        loop_body,
        loop_region="all points",
        OMP_custom_pragma=OMP_custom_pragma)}
"""
    if parallelization != "cuda":
        body += "*ds_min_result = ds_min;\n"

    # Prepare the argument dicts
    arg_dict_cuda = {
        "params": "const params_struct *restrict",
        **{f"xx{i}": "REAL *restrict" for i in range(3)},
        "ds_min": "REAL *restrict",
    }
    arg_dict_host = {
        "params": "const params_struct *restrict",
        **{f"xx{i}": "REAL *restrict" for i in range(3)},
        "ds_min_result": "REAL *restrict",
    }

    prefunc, function_launch = parallel_utils.generate_kernel_and_launch_code(
        name,
        body,
        arg_dict_cuda,
        arg_dict_host,
        parallelization,
        cfunc_type=cfunc_type,
        comments=comments,
        launchblock_with_braces=False,
        thread_tiling_macro_suffix="DS_MIN",
    )

    for i in range(3):
        function_launch = function_launch.replace(f"xx{i}", f"xx[{i}]")
    # Fix call for device code
    function_launch = function_launch.replace("ds_min)", "ds_min_device)")
    # Fix call for host code
    function_launch = function_launch.replace("ds_min_result)", "ds_min)")
    return prefunc, function_launch


def register_CFunction_cfl_limited_timestep() -> None:
    """
    Register a C function to find the CFL-limited timestep dt on a numerical grid.

    The timestep is determined by the relation dt = CFL_FACTOR * ds_min, where ds_min
    is the minimum spacing between neighboring gridpoints on a numerical grid.

    Doctests:
    >>> from nrpy.helpers.generic import validate_strings
    >>> import nrpy.c_function as cfc
    >>> import nrpy.params as par
    >>> supported_Parallelizations = ["openmp", "cuda"]
    >>> name = "cfl_limited_timestep"
    >>> for parallelization in supported_Parallelizations:
    ...    par.set_parval_from_str("parallelization", parallelization)
    ...    cfc.CFunction_dict.clear()
    ...    register_CFunction_cfl_limited_timestep()
    ...    generated_str = cfc.CFunction_dict[f'{name}'].full_function
    ...    validation_desc = f"{name}__{parallelization}"
    ...    validate_strings(generated_str, validation_desc, file_ext="cu" if parallelization == "cuda" else "c")
    """
    includes = ["BHaH_defines.h", "BHaH_function_prototypes.h"]
    desc = "Compute minimum timestep dt = CFL_FACTOR * ds_min."
    cfunc_type = "void"
    name = "cfl_limited_timestep"
    params = "commondata_struct *restrict commondata, params_struct *restrict params, REAL *restrict xx[3]"
    body = ""
    ds_min_prefunc, ds_min_launch = generate_grid_minimum_gridspacing_prefunc()

    if par.parval_from_str("parallelization") in ["cuda"]:
        body += rf"""
  // Allocate memory for ds_min on the device
  const int Nxx_tot = params->Nxx_plus_2NGHOSTS0 * params->Nxx_plus_2NGHOSTS1 * params->Nxx_plus_2NGHOSTS2;
  REAL *ds_min_device;
  BHAH_MALLOC_DEVICE(ds_min_device, sizeof(REAL) * Nxx_tot);
  params_struct *device_params;
  BHAH_MALLOC_DEVICE(device_params, sizeof(params_struct));
  BHAH_MEMCPY_HOST_TO_DEVICE(device_params, params, sizeof(params_struct));
  {ds_min_launch.replace("params,", "device_params,")}
  REAL ds_min = find_global__minimum(ds_min_device, Nxx_tot);
  """
    else:
        body += rf"""REAL ds_min = 1e38;
        {ds_min_launch.replace(", ds_min", ", &ds_min")}
    """
    body += r"""
    const REAL step = ds_min * commondata->CFL_FACTOR;
    if (!isfinite(commondata->CFL_FACTOR) || commondata->CFL_FACTOR <= 0 ||
        !isfinite(step) || step <= 0) {
      fprintf(stderr, "Invalid CFL factor %g or grid spacing %g\n",
              (double)commondata->CFL_FACTOR, (double)ds_min);
      exit(EXIT_FAILURE);
    }
    commondata->dt = NRPYMIN(commondata->dt, step);
    """

    if par.parval_from_str("parallelization") in ["cuda"]:
        body += "BHAH_FREE_DEVICE(ds_min_device);\n"
    cfc.register_CFunction(
        prefunc=ds_min_prefunc,
        includes=includes,
        desc=desc,
        cfunc_type=cfunc_type,
        name=name,
        params=params,
        include_CodeParameters_h=False,
        body=body,
    )


def register_CFunction_numerical_grids_and_timestep(
    set_of_CoordSystems: Set[str],
    list_of_grid_physical_sizes: List[float],
    gridding_approach: str = "independent grid(s)",
    enable_rfm_precompute: bool = False,
    enable_CurviBCs: bool = False,
    enable_set_cfl_timestep: bool = True,
    enable_masks: bool = False,
) -> None:
    """
    Register a C function to set up all numerical grids and timestep.

    The function configures the numerical grids based on given parameters, specifically
    focusing on the usage of reference metric precomputations and curvilinear boundary
    conditions.

    :param set_of_CoordSystems: Set of CoordSystems
    :param list_of_grid_physical_sizes: List of grid_physical_size for each CoordSystem; needed for Independent grids.
    :param gridding_approach: Choices: "independent grid(s)" (default) or "multipatch".
    :param enable_rfm_precompute: Whether to enable reference metric precomputation (default: False).
    :param enable_CurviBCs: Whether to enable curvilinear boundary conditions (default: False).
    :param enable_set_cfl_timestep: Whether to enable computation of dt, the CFL timestep. A custom version can be implemented later.
    :param enable_masks: If True, make bcstruct algorithm mask-aware.

    :raises ValueError: If invalid gridding_approach selected, or enable_masks with CUDA.

    Doctests:
    >>> from nrpy.helpers.generic import validate_strings
    >>> import nrpy.c_function as cfc
    >>> import nrpy.params as par
    >>> from nrpy.reference_metric import unittest_CoordSystems
    >>> supported_Parallelizations = ["openmp", "cuda"]
    >>> name = "numerical_grids_and_timestep"
    >>> for parallelization in supported_Parallelizations:
    ...    par.set_parval_from_str("parallelization", parallelization)
    ...    cfc.CFunction_dict.clear()
    ...    register_CFunction_numerical_grids_and_timestep({"Spherical"}, [10.0], gridding_approach="independent grid(s)", enable_rfm_precompute=True, enable_CurviBCs=True)
    ...    generated_str = cfc.CFunction_dict[f'{name}'].full_function
    ...    validation_desc = f"{name}__{parallelization}"
    ...    validate_strings(generated_str, validation_desc, file_ext="cu" if parallelization == "cuda" else "c")
    """
    includes = ["BHaH_defines.h", "BHaH_function_prototypes.h"]
    desc = "Set up numerical grids and timestep."
    cfunc_type = "void"
    name = "numerical_grids_and_timestep"
    parallelization = par.parval_from_str("parallelization")
    params = "commondata_struct *restrict commondata, griddata_struct *restrict griddata, bool calling_for_first_time".replace(
        "griddata,",
        (
            "griddata, griddata_struct *restrict griddata_host,"
            if parallelization in ["cuda"]
            else "griddata,"
        ),
    )
    body = ""
    if gridding_approach == "independent grid(s)":
        body += r"""
  // Step 1.a: Set up independent grids.
  {
    int grid = 0;
    int Nx[3] = { -1, -1, -1 };

    // For each grid, set Nxx & Nxx_plus_2NGHOSTS, as well as dxx, invdxx, & xx
    // based on grid_physical_size.
    const bool apply_convergence_factor_and_set_xxminmax_defaults = true;
"""
        for which_CoordSystem, CoordSystem in enumerate(sorted(set_of_CoordSystems)):
            body += f"""
    // In multipatch, gridname is a helpful alias indicating position of the patch. E.g., "lower {CoordSystem} patch"
    snprintf(griddata[grid].params.gridname, 100, "grid_{CoordSystem}");
    griddata[grid].params.CoordSystem_hash = {CoordSystem.upper()};
    griddata[grid].params.grid_physical_size = {list_of_grid_physical_sizes[which_CoordSystem]};
    numerical_grid_params_Nxx_dxx_xx(commondata, &griddata[grid].params, griddata[grid].xx, Nx, apply_convergence_factor_and_set_xxminmax_defaults);

#ifdef __CUDACC__
    // Now that numerical grid parameters have been set, copy them over to host.
    memcpy(&griddata_host[grid].params, &griddata[grid].params, sizeof(params_struct));
    // After copying params struct, set is_host=true:
    griddata_host[grid].params.is_host = true;
#endif // __CUDACC__
    grid++;
"""
        body += """
    // Step 1.b: Now that all independent grids have been set up, record the
    // runtime number of active grids.
    commondata->NUMGRIDS = grid;
  } // END independent grid setup
"""
    elif gridding_approach == "multipatch":
        # fmt: off
        _ = par.CodeParameter("char[200]", __name__, "multipatch_choice", "", commondata=True, add_to_parfile=True)
        # fmt: on
        unit_vector_dict = {"x": [1, 0, 0], "y": [0, 1, 0], "z": [0, 0, 1]}
        for dirn in ["x", "y", "z"]:
            # Direction of unit vectors relative to original, accounting for accumulation of regrids."
            _ = par.register_CodeParameter(
                "REAL[3]",
                __name__,
                f"cumulatively_rotated_{dirn}hatU",
                unit_vector_dict[
                    dirn
                ],  # Set below in C code when calling_for_first_time.
                commondata=False,
                add_to_parfile=False,
                add_to_set_CodeParameters_h=False,
            )
        body += """
  // Step 1.a: Multipatch grid structures are set up algorithmically.
  multipatch_grids_set_up(commondata, griddata);
"""
    else:
        raise ValueError(
            f"""gridding_approach == "{gridding_approach}" not supported.
        Supported approaches include: "independent grid(s)" (default) and "multipatch"."""
        )
    body += """
  // This populates griddata_host->xx, which (if rfm_precompute is enabled) is needed for host-side rfm_precompute_defines.
  IFCUDARUN(cpyDevicetoHost__grid(commondata, griddata_host, griddata); BHAH_DEVICE_SYNC(););

  // Step 1.b: Allocate memory for and define reference-metric precomputation lookup tables.
"""
    if enable_rfm_precompute:
        body += r"""  for (int grid = 0; grid < commondata->NUMGRIDS; grid++) {
#ifdef __CUDACC__
    // Set up device rfmstruct
    BHAH_MALLOC_DEVICE(griddata[grid].rfmstruct, sizeof(rfm_struct));
    cpyHosttoDevice_params__constant(&griddata[grid].params, griddata[grid].params.grid_idx % NUM_STREAMS);
    rfm_precompute_malloc(commondata, &griddata[grid].params, griddata[grid].rfmstruct);
    rfm_precompute_defines(commondata, &griddata[grid].params, griddata[grid].rfmstruct, griddata[grid].xx);
    // Set up host rfmstruct
    BHAH_MALLOC(griddata_host[grid].rfmstruct, sizeof(rfm_struct));
    rfm_precompute_malloc(commondata, &griddata_host[grid].params, griddata_host[grid].rfmstruct);
    rfm_precompute_defines(commondata, &griddata_host[grid].params, griddata_host[grid].rfmstruct, griddata_host[grid].xx);
#else // if NOT defined __CUDACC__
    BHAH_MALLOC(griddata[grid].rfmstruct, sizeof(rfm_struct));
    rfm_precompute_malloc(commondata, &griddata[grid].params, griddata[grid].rfmstruct);
    rfm_precompute_defines(commondata, &griddata[grid].params, griddata[grid].rfmstruct, griddata[grid].xx);
#endif // __CUDACC__
  } // END LOOP over grids
"""
    else:
        body += "// (reference-metric precomputation disabled)\n"

    body += "\n// Step 1.c: Set up curvilinear boundary condition struct (bcstruct)\n"
    if enable_CurviBCs:
        body += "for(int grid=0; grid<commondata->NUMGRIDS; grid++) {\n"
        mask_arg = ""
        if enable_masks:
            mask_arg = "griddata[grid].mask,"
            if parallelization == "cuda":
                raise ValueError("CUDA parallelization does not yet support masking.")
        body += (
            f"bcstruct_set_up(commondata, &griddata[grid].params, {mask_arg} griddata[grid].xx, &griddata[grid].bcstruct);\n"
            if parallelization != "cuda"
            else "bcstruct_set_up(commondata, &griddata[grid].params, griddata_host[grid].xx, &griddata_host[grid].bcstruct, &griddata[grid].bcstruct);\n"
        )
        body += "}\n"
    else:
        body += "// (curvilinear boundary conditions bcstruct disabled)\n"
    if enable_set_cfl_timestep:
        sync_params = (
            ""
            if parallelization != "cuda"
            else "cpyHosttoDevice_params__constant(&griddata[grid].params, griddata[grid].params.grid_idx % NUM_STREAMS);"
        )
        body += rf"""
// Step 1.d: Set timestep based on minimum spacing between neighboring gridpoints.
commondata->dt = 1e30;
for(int grid=0; grid<commondata->NUMGRIDS; grid++) {{
  {sync_params}
  cfl_limited_timestep(commondata, &griddata[grid].params, griddata[grid].xx);
}}"""
    body += r"""
// Step 1.e: Initialize timestepping parameters to zero if this is the first time this function is called.
if(calling_for_first_time) {
  commondata->nn = 0;
  commondata->nn_0 = 0;
  commondata->t_0 = 0.0;
  commondata->time = 0.0;
}

// Step 1.f: Set grid_idx for each grid.
for(int grid=0;grid<commondata->NUMGRIDS;grid++) {
   griddata[grid].params.grid_idx = grid;
}
"""

    cfc.register_CFunction(
        includes=includes,
        desc=desc,
        cfunc_type=cfunc_type,
        name=name,
        params=params,
        include_CodeParameters_h=False,
        body=body,
    )


def register_CFunctions(
    set_of_CoordSystems: Set[str],
    list_of_grid_physical_sizes: List[float],
    Nxx_dict: Dict[str, List[int]],
    gridding_approach: str = "independent grid(s)",
    enable_rfm_precompute: bool = False,
    enable_CurviBCs: bool = False,
    enable_set_cfl_timestep: bool = True,
    enable_masks: bool = False,
    use_inverse_fisheye_cfl_bound: bool = False,
) -> Union[None, pcg.NRPyEnv_type]:
    """
    Register C functions related to coordinate systems and grid parameters.

    :param set_of_CoordSystems: Set of CoordSystems
    :param list_of_grid_physical_sizes: List of grid_physical_size for each CoordSystem; needed for Independent grids.
    :param Nxx_dict: Dictionary containing number of grid points.
    :param gridding_approach: Choices: "independent grid(s)" (default) or "multipatch".
    :param enable_rfm_precompute: Whether to enable reference metric precomputation.
    :param enable_CurviBCs: Whether to enable curvilinear boundary conditions.
    :param enable_set_cfl_timestep: Whether to enable computation of dt, the CFL timestep. A custom version can be implemented later.
    :param enable_masks: If True, make bcstruct algorithm mask-aware.
    :param use_inverse_fisheye_cfl_bound: Use a conservative analytic spacing bound
        instead of scanning the grid; requires inverse spheroidal fisheye coordinates.

    :return: None if in registration phase, else the updated NRPy environment.
    :raises ValueError: If the analytic CFL bound is requested with CFL setup disabled.
    """
    if use_inverse_fisheye_cfl_bound and not enable_set_cfl_timestep:
        raise ValueError(
            "The analytic CFL bound requires enable_set_cfl_timestep=True."
        )

    # Parallel codegen support.
    if pcg.pcg_registration_phase():
        pcg.register_func_call(f"{__name__}.{cast(FT, cfr()).f_code.co_name}", locals())
        return None

    # fmt: off
    for j in range(3):
        _ = par.CodeParameter("int", __name__, f"Nxx_plus_2NGHOSTS{j}", add_to_parfile=False, add_to_set_CodeParameters_h=True)
        _ = par.CodeParameter("int", __name__, f"Nxx{j}", 64)
        # reference_metric sets xxmin and xxmax below.
        _ = par.CodeParameter("REAL", __name__, f"xxmin{j}", -10.0, add_to_parfile=False, add_to_set_CodeParameters_h=True)
        _ = par.CodeParameter("REAL", __name__, f"xxmax{j}", 10.0, add_to_parfile=False, add_to_set_CodeParameters_h=True)
        _ = par.CodeParameter("REAL", __name__, f"invdxx{j}", add_to_parfile=False, add_to_set_CodeParameters_h=True)
        _ = par.CodeParameter("REAL", __name__, f"dxx{j}", add_to_parfile=False, add_to_set_CodeParameters_h=True)
    _ = par.CodeParameter("REAL", __name__, "convergence_factor", 1.0, commondata=True)
    _ = par.CodeParameter("int", __name__, "CoordSystem_hash", commondata=False, add_to_parfile=False)
    _ = par.CodeParameter("int", __name__, "grid_idx", 0, commondata=False, add_to_parfile=False)
    _ = par.CodeParameter("char[100]", __name__, "gridname", commondata=False, add_to_parfile=False)
    # fmt: on

    for CoordSystem in set_of_CoordSystems:
        register_CFunction_numerical_grid_params_Nxx_dxx_xx(
            CoordSystem=CoordSystem,
            Nxx_dict=Nxx_dict,
            enable_CurviBCs=enable_CurviBCs,
        )
    if enable_set_cfl_timestep:
        if use_inverse_fisheye_cfl_bound:
            inverse_fisheye.register_CFunction_cfl_limited_timestep(set_of_CoordSystems)
        else:
            register_CFunction_cfl_limited_timestep()
    register_CFunction_numerical_grids_and_timestep(
        set_of_CoordSystems=set_of_CoordSystems,
        list_of_grid_physical_sizes=list_of_grid_physical_sizes,
        gridding_approach=gridding_approach,
        enable_rfm_precompute=enable_rfm_precompute,
        enable_CurviBCs=enable_CurviBCs,
        enable_set_cfl_timestep=enable_set_cfl_timestep,
        enable_masks=enable_masks,
    )

    if gridding_approach == "multipatch" or (
        enable_set_cfl_timestep and not use_inverse_fisheye_cfl_bound
    ):
        for CoordSystem in set_of_CoordSystems:
            register_CFunction_ds_min_single_pt(CoordSystem)
    if gridding_approach == "multipatch":
        # Register regrid & masking functions
        for CoordSystem in set_of_CoordSystems:
            register_CFunction_ds_min_radial_like_dirns_single_pt(CoordSystem)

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
