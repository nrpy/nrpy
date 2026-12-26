"""
C function to compute the up-index time component of the four velocity, U4Ut.

Author: Terrence Pierre Jacques
        terrencepierrej **at** gmail **dot* com
"""

from inspect import currentframe as cfr
from types import FrameType as FT
from typing import Union, cast

import nrpy.c_function as cfc
import nrpy.helpers.parallel_codegen as pcg
from nrpy.infrastructures.BHaH.GRoovy import fluid
from nrpy.infrastructures.BHaH.GRoovy.interpolate_metric_gfs_to_cell_faces import (
    rescaled_metric_prefunc,
)


def register_CFunction_compute_up_index_velocity_time_component_pointwise(
    CoordSystem: str,
    enable_rfm_precompute: bool,
    enable_GoldenKernels: bool = False,
) -> Union[None, pcg.NRPyEnv_type]:
    """
    Register function to compute the time-component of the four-velocity, in a point-wise fashion.

    This function calculates u^0 based on the 3-velocity and metric. It also enforces
    a physical speed limit (gamma cap) by rescaling the velocity if the Lorentz factor
    exceeds a maximum value.

    :param CoordSystem: The coordinate system.
    :param enable_rfm_precompute: Whether to enable reference metric precomputation.
    :param enable_GoldenKernels: Boolean to enable Golden Kernels.

    :return: None if in registration phase, else the updated NRPy environment.
    """
    # Step 1: Register the function with NRPy's parallel codegen infrastructure
    fluid.check_config(CoordSystem)
    if pcg.pcg_registration_phase():
        pcg.register_func_call(f"{__name__}.{cast(FT, cfr()).f_code.co_name}", locals())
        return None

    # The public options do not affect the GRHayL pointwise call.
    del enable_rfm_precompute, enable_GoldenKernels

    # Step 2: Set up C function headers and signature
    includes = ["BHaH_defines.h", "BHaH_function_prototypes.h"]

    desc = "Limit the rescaled transport velocity and compute u^0 in the same basis"
    cfunc_type = "void"
    name = "compute_up_index_velocity_time_component_pointwise"
    params = "const commondata_struct *restrict commondata, const params_struct *restrict params, const ghl_parameters *restrict ghl_params, "
    params += "const double alpha, const double vetU0, const double vetU1, const double vetU2, "
    params += "const double hDD00, const double hDD01, const double hDD02, "
    params += (
        "const double hDD11, const double hDD12, const double hDD22, const double cf, "
    )
    params += "double *restrict rescaledvU0, double *restrict rescaledvU1, double *restrict rescaledvU2, double *restrict u4Ut"

    # In the rescaled orthogonal basis the factors ReU cancel analytically.
    body = r"""
    const double q[11] = {alpha, vetU0, vetU1, vetU2, hDD00, hDD01, hDD02,
                          hDD11, hDD12, hDD22, cf};
    ghl_metric_quantities metric;
    if (!groovy_rescaled_metric(q, &metric))
      ghl_error("Invalid metric for velocity normalization (alpha=%g, cf=%g)\n", alpha, cf);

    ghl_primitive_quantities prims = {0};
    prims.vU[0] = *rescaledvU0;
    prims.vU[1] = *rescaledvU1;
    prims.vU[2] = *rescaledvU2;
    bool limited = false;
    if (ghl_limit_v_and_compute_u0(ghl_params, &metric, &prims, &limited) != ghl_success ||
        !isfinite(prims.u0) || prims.u0 <= 0.0 ||
        !isfinite(prims.vU[0]) || !isfinite(prims.vU[1]) || !isfinite(prims.vU[2]))
      ghl_error("Velocity normalization failed for v=(%g,%g,%g)\n", *rescaledvU0, *rescaledvU1, *rescaledvU2);

    *rescaledvU0 = prims.vU[0];
    *rescaledvU1 = prims.vU[1];
    *rescaledvU2 = prims.vU[2];
    *u4Ut = prims.u0;
"""
    cfc.register_CFunction(
        include_CodeParameters_h=False,
        includes=includes,
        desc=desc,
        cfunc_type=cfunc_type,
        CoordSystem_for_wrapper_func=CoordSystem,
        name=name,
        params=params,
        prefunc=rescaled_metric_prefunc(),
        body=body,
        enable_simd=False,
    )
    return pcg.NRPyEnv()
