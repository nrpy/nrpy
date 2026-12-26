"""
C function to recompute entropy from the evolved GRHD primitive state.

Author: Terrence Pierre Jacques
        terrencepierrej **at** gmail **dot* com
"""

from inspect import currentframe as cfr
from types import FrameType as FT
from typing import Union, cast

import nrpy.c_function as cfc
import nrpy.helpers.parallel_codegen as pcg
import nrpy.infrastructures.BHaH.simple_loop as lp
from nrpy.infrastructures.BHaH.GRoovy import fluid


def register_CFunction_compute_entropy(
    OMP_collapse: int,
    evolving_temperature: bool = False,
) -> Union[None, pcg.NRPyEnv_type]:
    """
    Register a routine that recomputes entropy from other GRHD variables.

    :param OMP_collapse: Level of OpenMP loop collapsing.
    :param evolving_temperature: Whether temperature is an evolved primitive.
    :return: None if in registration phase, else the updated NRPy environment.
    """
    # Step 1: Register the function with NRPy's parallel codegen infrastructure.
    fluid.check_config()
    if pcg.pcg_registration_phase():
        pcg.register_func_call(f"{__name__}.{cast(FT, cfr()).f_code.co_name}", locals())
        return None

    # Step 2: Set up C function headers, signature, and parameters.
    includes = ["BHaH_defines.h", "BHaH_function_prototypes.h"]
    desc = "Compute entropy using the current GRHD primitive data"
    cfunc_type = "void"
    name = "compute_entropy"
    params = (
        "const commondata_struct *restrict commondata, "
        "const params_struct *restrict params, "
        "const ghl_eos_parameters *restrict eos, "
        "REAL *restrict auxevol_gfs"
    )

    # Step 3: Define the pointwise entropy update.
    loop_body = r"""
    const int idx = IDX3(i0,i1,i2);
    double rho = auxevol_gfs[IDX4pt(RHOBGF,idx)], press, entropy;
    if (!isfinite(rho) || rho <= 0)
      ghl_error("Invalid density at (%d,%d,%d)\n", i0,i1,i2);
"""
    if evolving_temperature:
        loop_body += r"""
    double ye = auxevol_gfs[IDX4pt(YEGF,idx)], temp = auxevol_gfs[IDX4pt(TEMPERATUREGF,idx)], eps;
    if (!isfinite(ye) || !isfinite(temp))
      ghl_error("Invalid composition or temperature at (%d,%d,%d)\n", i0,i1,i2);
    ghl_tabulated_enforce_bounds_rho_Ye_T(eos, &rho, &ye, &temp);
    if (ghl_tabulated_compute_P_eps_S_from_T(eos,rho,ye,temp,&press,&eps,&entropy)
        || !isfinite(press) || !isfinite(eps) || !isfinite(entropy))
      ghl_error("Entropy lookup failed at (%d,%d,%d)\n", i0,i1,i2);
    auxevol_gfs[IDX4pt(RHOBGF,idx)] = rho;
    auxevol_gfs[IDX4pt(YEGF,idx)] = ye;
    auxevol_gfs[IDX4pt(TEMPERATUREGF,idx)] = temp;
    auxevol_gfs[IDX4pt(PGF,idx)] = press;
"""
    else:
        loop_body += r"""
    press = auxevol_gfs[IDX4pt(PGF,idx)];
    entropy = ghl_hybrid_compute_entropy_function(eos,rho,press);
    if (!isfinite(press) || !isfinite(entropy))
      ghl_error("Invalid pressure or entropy at (%d,%d,%d)\n", i0,i1,i2);
"""
    loop_body += "auxevol_gfs[IDX4pt(SGF,idx)] = entropy;\n"

    body = lp.simple_loop(
        loop_body=loop_body,
        loop_region="all points",
        enable_intrinsics=False,
        enable_rfm_precompute=False,
        read_xxs=False,
        OMP_collapse=OMP_collapse,
    )

    # Step 5: Register the final C function.
    cfc.register_CFunction(
        include_CodeParameters_h=True,
        includes=includes,
        desc=desc,
        cfunc_type=cfunc_type,
        name=name,
        params=params,
        body=body,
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
