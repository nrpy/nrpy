# nrpy/infrastructures/BHaH/diagnostics/CCE/cce_rfm_to_Cart_metric_single_point.py
"""
Register a pointwise C kernel that maps native BSSN fields to Cartesian Cauchy-characteristic extraction (CCE) data.

Given interpolated native rescaled curvilinear BSSN/fCCZ4 fields
(``hDD00..22``, ``cf``, ``vetU0..2``, ``alpha``) and optionally their
right-hand sides at a single reference-metric point ``xx_src[3]``, this kernel
evaluates the 10 Cartesian 3+1 ADM metric quantities (``gamma_{ij}``,
``beta^i``, ``alpha``), optionally their 10 time derivatives, which come from
the evolution right-hand sides (including Kreiss-Oliger dissipation when
enabled), and optionally the 9 row-major inverse-Jacobian entries
``J^a_i = d(xx^a)/d(x_Cart^i)`` used to compute local physical radial spacing.

For ``GeneralRFM_fisheyeN*`` and ``GeneralRFM_spheroidal_fisheyeN*``, the C
kernel evaluates the compact forward Jacobian ``Jac_dUCart_dDrfmUD`` and
performs an inline 3x3 numeric matrix inversion to avoid expanding large
symbolic inverse-Jacobian trees.

Author: Zachariah B. Etienne
        zachetie **at** gmail **dot* com
"""

from inspect import currentframe as cfr
from types import FrameType as FT
from typing import List, Union, cast

import sympy as sp

import nrpy.c_codegen as ccg
import nrpy.c_function as cfc
import nrpy.helpers.parallel_codegen as pcg
from nrpy.helpers.expression_utils import (
    generate_definition_header,
    get_params_commondata_symbols_from_expr_list,
)


def register_CFunction_cce_rfm_to_Cart_metric_single_point(
    CoordSystem: str,
) -> Union[None, pcg.NRPyEnv_type]:
    """
    Register the pointwise CCE metric and time-derivative C kernel for one CoordSystem.

    The generated ``cce_rfm_to_Cart_metric_single_point__rfm__<CoordSystem>``
    takes the 11 native fields interpolated to one point and returns the 10
    Cartesian 3+1 ADM quantities, optionally their time derivatives from the 11
    right-hand sides, and optionally the inverse Jacobian. The runtime
    dispatcher ``cce_rfm_to_Cart_metric_single_point(...)`` selects the
    CoordSystem.

    :param CoordSystem: Reference-metric coordinate system name.
    :return: None during parallel-codegen registration phase, else the updated
        NRPy environment.
    """
    if pcg.pcg_registration_phase():
        pcg.register_func_call(f"{__name__}.{cast(FT, cfr()).f_code.co_name}", locals())
        return None

    # Lazy import inside registrar so importing BHaH.diagnostics never pulls GR/BSSN
    # modules or global parameters into non-GR builds.
    # pylint: disable-next=import-outside-toplevel
    from nrpy.equations.general_relativity.CCE.metric_quantities import (
        CCEMetricQuantities,
    )

    # Step 1: Construct symbolic Cartesian metric values, time derivatives, and Jacobians.
    cmq = CCEMetricQuantities(CoordSystem=CoordSystem)
    metric_exprs: List[sp.Expr] = [
        cmq.gammaDD_Cart[0][0],
        cmq.gammaDD_Cart[0][1],
        cmq.gammaDD_Cart[0][2],
        cmq.gammaDD_Cart[1][1],
        cmq.gammaDD_Cart[1][2],
        cmq.gammaDD_Cart[2][2],
        cmq.betaU_Cart[0],
        cmq.betaU_Cart[1],
        cmq.betaU_Cart[2],
        cmq.alpha_Cart,
    ]
    dt_exprs: List[sp.Expr] = [
        cmq.dt_gammaDD_Cart[0][0],
        cmq.dt_gammaDD_Cart[0][1],
        cmq.dt_gammaDD_Cart[0][2],
        cmq.dt_gammaDD_Cart[1][1],
        cmq.dt_gammaDD_Cart[1][2],
        cmq.dt_gammaDD_Cart[2][2],
        cmq.dt_betaU_Cart[0],
        cmq.dt_betaU_Cart[1],
        cmq.dt_betaU_Cart[2],
        cmq.dt_alpha_Cart,
    ]
    jac_fwd_exprs: List[sp.Expr] = [
        cmq.Jac_dUCart_dDrfmUD[i][a] for i in range(3) for a in range(3)
    ]
    jac_inv_exprs: List[sp.Expr] = [
        cmq.Jac_dUrfm_dDCartUD[a][i] for a in range(3) for i in range(3)
    ]
    all_exprs = metric_exprs + dt_exprs + jac_fwd_exprs
    if not cmq.use_numeric_jacobian_inverse:
        all_exprs += jac_inv_exprs

    # Step 2: Unpack params-> locals without set_CodeParameters.h or .subs().
    params_symbols, _ = get_params_commondata_symbols_from_expr_list(all_exprs)
    body = generate_definition_header(
        params_symbols, enable_intrinsics=False, var_access="params->"
    )

    # Step 3: Emit input unpacking, optional forward-Jacobian inversion, metric values,
    #         optional time derivatives, and optional inverse Jacobian, in that order.
    body += r"""
  MAYBE_UNUSED const REAL xx0 = xx_src[0];
  MAYBE_UNUSED const REAL xx1 = xx_src[1];
  MAYBE_UNUSED const REAL xx2 = xx_src[2];
  const REAL hDD00 = bssn_11[0];
  const REAL hDD01 = bssn_11[1];
  const REAL hDD02 = bssn_11[2];
  const REAL hDD11 = bssn_11[3];
  const REAL hDD12 = bssn_11[4];
  const REAL hDD22 = bssn_11[5];
  const REAL cf = bssn_11[6];
  const REAL vetU0 = bssn_11[7];
  const REAL vetU1 = bssn_11[8];
  const REAL vetU2 = bssn_11[9];
  const REAL alpha = bssn_11[10];
"""
    if cmq.use_numeric_jacobian_inverse:
        body += r"""
  // Evaluate compact forward Jacobian F^i_a = d(x_Cart^i)/d(xx^a) and invert numerically in 3x3.
  REAL F_mat[9];
"""
        body += ccg.c_codegen(
            jac_fwd_exprs,
            [f"F_mat[{idx}]" for idx in range(9)],
            enable_fd_codegen=False,
            verbose=False,
        )
        body += r"""
  const REAL F00 = F_mat[0], F01 = F_mat[1], F02 = F_mat[2];
  const REAL F10 = F_mat[3], F11 = F_mat[4], F12 = F_mat[5];
  const REAL F20 = F_mat[6], F21 = F_mat[7], F22 = F_mat[8];
  const REAL cof00 = F11 * F22 - F12 * F21;
  const REAL cof01 = -(F10 * F22 - F12 * F20);
  const REAL cof02 = F10 * F21 - F11 * F20;
  const REAL cof10 = -(F01 * F22 - F02 * F21);
  const REAL cof11 = F00 * F22 - F02 * F20;
  const REAL cof12 = -(F00 * F21 - F01 * F20);
  const REAL cof20 = F01 * F12 - F02 * F11;
  const REAL cof21 = -(F00 * F12 - F02 * F10);
  const REAL cof22 = F00 * F11 - F01 * F10;
  const REAL detF = F00 * cof00 + F01 * cof01 + F02 * cof02;
  const REAL inv_detF = ((REAL)1.0) / detF;
  const REAL J_invUD00 = cof00 * inv_detF;
  const REAL J_invUD01 = cof10 * inv_detF;
  const REAL J_invUD02 = cof20 * inv_detF;
  const REAL J_invUD10 = cof01 * inv_detF;
  const REAL J_invUD11 = cof11 * inv_detF;
  const REAL J_invUD12 = cof21 * inv_detF;
  const REAL J_invUD20 = cof02 * inv_detF;
  const REAL J_invUD21 = cof12 * inv_detF;
  const REAL J_invUD22 = cof22 * inv_detF;
"""
    body += ccg.c_codegen(
        metric_exprs,
        [f"cart_10[{i}]" for i in range(10)],
        enable_fd_codegen=False,
        verbose=False,
    )
    body += r"""
  if (rhs_11 != NULL && dt_cart_10 != NULL) {
    const REAL h_rhsDD00 = rhs_11[0];
    const REAL h_rhsDD01 = rhs_11[1];
    const REAL h_rhsDD02 = rhs_11[2];
    const REAL h_rhsDD11 = rhs_11[3];
    const REAL h_rhsDD12 = rhs_11[4];
    const REAL h_rhsDD22 = rhs_11[5];
    const REAL cf_rhs = rhs_11[6];
    const REAL vet_rhsU0 = rhs_11[7];
    const REAL vet_rhsU1 = rhs_11[8];
    const REAL vet_rhsU2 = rhs_11[9];
    const REAL alpha_rhs = rhs_11[10];
"""
    body += ccg.c_codegen(
        dt_exprs,
        [f"dt_cart_10[{i}]" for i in range(10)],
        enable_fd_codegen=False,
        verbose=False,
    )
    body += r"""
  } // END IF: compute Cartesian time derivatives
  if (Jac_dUrfm_dDCartUD_out != NULL) {
"""
    if cmq.use_numeric_jacobian_inverse:
        body += r"""
    Jac_dUrfm_dDCartUD_out[0] = J_invUD00;
    Jac_dUrfm_dDCartUD_out[1] = J_invUD01;
    Jac_dUrfm_dDCartUD_out[2] = J_invUD02;
    Jac_dUrfm_dDCartUD_out[3] = J_invUD10;
    Jac_dUrfm_dDCartUD_out[4] = J_invUD11;
    Jac_dUrfm_dDCartUD_out[5] = J_invUD12;
    Jac_dUrfm_dDCartUD_out[6] = J_invUD20;
    Jac_dUrfm_dDCartUD_out[7] = J_invUD21;
    Jac_dUrfm_dDCartUD_out[8] = J_invUD22;
"""
    else:
        body += ccg.c_codegen(
            jac_inv_exprs,
            [f"Jac_dUrfm_dDCartUD_out[{idx}]" for idx in range(9)],
            enable_fd_codegen=False,
            verbose=False,
        )
    body += r"""
  } // END IF: write inverse Jacobian
"""

    includes = ["BHaH_defines.h"]
    desc = r"""Transform interpolated native BSSN fields to Cartesian 3+1 ADM CCE metric quantities.

Evaluates the 10 Cartesian spatial-metric, contravariant-shift, and lapse values
(cart_10 = [gxx, gxy, gxz, gyy, gyz, gzz, Shiftx, Shifty, Shiftz, Lapse]),
optionally evaluates their 10 time derivatives from the evolution right-hand sides
(including Kreiss-Oliger dissipation when enabled) when rhs_11 and dt_cart_10 are
non-NULL, and optionally writes the 9 row-major inverse-Jacobian entries
J^a_i = d(xx^a)/d(x_Cart^i) when Jac_dUrfm_dDCartUD_out is non-NULL.

@param[in] params Per-grid coordinate and domain parameters.
@param[in] xx_src Reference-metric coordinates [xx0, xx1, xx2] at the evaluation point.
@param[in] bssn_11 Interpolated native BSSN fields [hDD00..22, cf, vetU0..2, alpha].
@param[in] rhs_11 Optional interpolated BSSN right-hand-side fields (NULL to skip dt).
@param[out] cart_10 Output Cartesian 3+1 ADM metric quantities (10 components).
@param[out] dt_cart_10 Optional output Cartesian time derivatives (NULL to skip).
@param[out] Jac_dUrfm_dDCartUD_out Optional row-major 3x3 inverse Jacobian J^a_i (NULL to skip)."""
    cfunc_type = "void"
    name = "cce_rfm_to_Cart_metric_single_point"
    params = (
        "const params_struct *restrict params, "
        "const REAL xx_src[3], "
        "const REAL bssn_11[11], "
        "const REAL *restrict rhs_11, "
        "REAL cart_10[10], "
        "REAL *restrict dt_cart_10, "
        "REAL *restrict Jac_dUrfm_dDCartUD_out"
    )

    cfc.register_CFunction(
        subdirectory="diagnostics",
        includes=includes,
        desc=desc,
        cfunc_type=cfunc_type,
        name=name,
        params=params,
        include_CodeParameters_h=False,
        body=body,
        CoordSystem_for_wrapper_func=CoordSystem,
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
