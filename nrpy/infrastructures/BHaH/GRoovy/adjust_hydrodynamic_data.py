"""
C function to reapply GRHayL primitive-variable limits after spacetime updates.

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


def register_CFunction_adjust_hydrodynamic_data(
    CoordSystem: str,
    OMP_collapse: int,
) -> Union[None, pcg.NRPyEnv_type]:
    """
    Register a routine that rebuilds and re-limits hydrodynamic primitives after initial data import.

    This routine is intended for use after the spacetime data have been
    defined, so that the GRHayL primitive variables and stored `u^0` remain
    consistent with the updated metric. Initialize both gridfunction arrays
    before calling. Hybrid vacuum cells with zero density and pressure
    require a positive density floor. The routine rebuilds conservatives
    after limiting.

    :param CoordSystem: The coordinate system.
    :param OMP_collapse: Level of OpenMP loop collapsing.
    :return: None if in registration phase, else the updated NRPy environment.
    """
    # Step 1: Register the function with NRPy's parallel codegen infrastructure.
    fluid.check_config(CoordSystem)
    if pcg.pcg_registration_phase():
        pcg.register_func_call(f"{__name__}.{cast(FT, cfr()).f_code.co_name}", locals())
        return None

    # Step 2: Set up C function headers, signature, and parameters.
    includes = ["BHaH_defines.h", "BHaH_function_prototypes.h"]
    desc = "Adjust hydrodynamic initial data after spacetime import"
    cfunc_type = "void"
    name = "adjust_hydrodynamic_data"
    params = (
        "const commondata_struct *restrict commondata, "
        "const params_struct *restrict params, "
        "REAL *restrict xx[3], "
        "REAL *restrict evol_gfs, "
        "REAL *restrict auxevol_gfs"
    )

    # Step 3: Define the pointwise hydrodynamic adjustment.
    loop_body = r"""
      ghl_primitive_quantities prims = {0};
      ghl_metric_quantities metric = {0};
      ghl_conservative_quantities cons = {0};

      // Rebuild GRHayL structs from the current gridfunction data.
      basis_transform_rfm_basis_to_Cartesian(
          commondata, params, &prims, &cons, &metric, i0, i1, i2, xx,
          auxevol_gfs, evol_gfs);

      const bool hybrid_vacuum = prims.rho == 0 && commondata->eos.eos_type == ghl_eos_hybrid &&
                                 prims.press == 0 && commondata->eos.rho_min > 0;
      if (!isfinite(prims.rho) || (prims.rho <= 0 && !hybrid_vacuum) ||
          (commondata->eos.eos_type == ghl_eos_tabulated ?
            (!isfinite(prims.Y_e) || !isfinite(prims.temperature)) : !isfinite(prims.press)))
        ghl_error("Invalid primitive input at (%d,%d,%d)\n", i0,i1,i2);
      bool speed_limited = false;
      if (ghl_enforce_primitive_limits_and_compute_u0(
          &commondata->ghl_params, &commondata->eos, &metric, &prims,
          &speed_limited) || !(prims.u0 > 0) || !isfinite(prims.u0)
          || !(prims.rho > 0) || !isfinite(prims.rho) || !isfinite(prims.eps)
          || !isfinite(prims.press) || (commondata->ghl_params.evolve_entropy && !isfinite(prims.entropy)))
        ghl_error("Primitive limiting failed at (%d,%d,%d)\n", i0,i1,i2);
      ghl_ADM_aux_quantities metric_aux;
      ghl_compute_ADM_auxiliaries(&metric, &metric_aux);
      ghl_compute_conservs(&metric, &metric_aux, &prims, &cons);

      if (!isfinite(cons.rho) || !(cons.rho > 0) || !isfinite(cons.tau) ||
          !isfinite(cons.SD[0]) || !isfinite(cons.SD[1]) || !isfinite(cons.SD[2]) ||
          (commondata->eos.eos_type == ghl_eos_tabulated && !isfinite(cons.Y_e)) ||
          (commondata->ghl_params.evolve_entropy && !isfinite(cons.entropy)))
        ghl_error("Invalid conservative state at (%d,%d,%d)\n", i0,i1,i2);
      // Store the limited variables back in the native gridfunction basis.
      basis_transform_Cartesian_to_rfm_basis(
          commondata, params, &prims, &cons, i0, i1, i2, xx,
          auxevol_gfs, evol_gfs);

      auxevol_gfs[IDX4(U4UTGF, i0, i1, i2)] = prims.u0;
"""

    # Step 4: Wrap the pointwise adjustment in a grid loop.
    body = lp.simple_loop(
        loop_body=loop_body,
        loop_region="all points",
        enable_intrinsics=False,
        CoordSystem=CoordSystem,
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
        CoordSystem_for_wrapper_func=CoordSystem,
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
