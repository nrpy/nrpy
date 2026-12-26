"""
C function to compute the stress energy tensor, T4UU, which is used to evolve the spacetime via the BSSN equations.

Author: Terrence Pierre Jacques
        terrencepierrej **at** gmail **dot* com
"""

from inspect import currentframe as cfr
from types import FrameType as FT
from typing import Union, cast

import nrpy.c_codegen as ccg
import nrpy.c_function as cfc
import nrpy.grid as gri  # NRPy+: Functionality for handling numerical grids
import nrpy.helpers.parallel_codegen as pcg
import nrpy.infrastructures.BHaH.simple_loop as lp
from nrpy.equations.grhd.GRHD_equations import GRHD_Equations
from nrpy.infrastructures.BHaH.GRoovy import fluid


def register_CFunction_compute_stress_energy_tensor(
    CoordSystem: str,
    enable_rfm_precompute: bool,
    enable_intrinsics: bool,
    OMP_collapse: int,
    enable_GoldenKernels: bool = False,
    evolving_temperature: bool = False,
) -> Union[None, pcg.NRPyEnv_type]:
    """
    Register function to compute components of the stress-energy tensor T^{mu nu}.

    This function handles the symbolic calculation of T^{mu nu} from GRHD primitives
    and BSSN metric quantities, then generates the corresponding C code using
    NRPy's infrastructure.

    :param CoordSystem: The coordinate system (e.g., "Cartesian", "Spherical").
    :param enable_rfm_precompute: Whether to enable reference metric precomputation.
    :param enable_intrinsics: Whether to enable SIMD intrinsics for performance.
    :param OMP_collapse: Level of OpenMP loop collapsing.
    :param enable_GoldenKernels: Boolean to enable Golden Kernels (optimized kernels).
    :param evolving_temperature: Whether we're using GRHayL to evolve temperature or not.

    :return: None if in registration phase, else the updated NRPy environment.
    """
    # Step 1: Register the function with NRPy's parallel codegen infrastructure
    fluid.check_config(CoordSystem, simd=enable_intrinsics)
    if pcg.pcg_registration_phase():
        pcg.register_func_call(f"{__name__}.{cast(FT, cfr()).f_code.co_name}", locals())
        return None

    # Step 2: Set up C function headers and includes
    includes = ["BHaH_defines.h", "BHaH_function_prototypes.h"]
    desc = "Compute the stress-energy tensor T4UU"
    cfunc_type = "void"
    name = "compute_stress_energy_tensor"
    params = "const commondata_struct *restrict commondata, const params_struct *restrict params, REAL *restrict xx[3], "
    params += "const ghl_eos_parameters *restrict eos, "
    params += "const REAL *restrict in_gfs, REAL *restrict auxevol_gfs"

    # Adjust parameters if using reference metric precomputation
    if enable_rfm_precompute:
        params = params.replace(
            "REAL *restrict xx[3]", "const rfm_struct *restrict rfmstruct"
        )

    if "T4UU00" not in gri.glb_gridfcs_dict:
        _ = gri.register_gridfunctions_for_single_rank2(
            "T4UU", symmetry="sym01", dimension=4, group="AUXEVOL"
        )
    fluid.require_fields(
        [f"T4UU{i}{j}" for i in range(4) for j in range(i, 4)], "AUXEVOL"
    )
    pre_body_str = fluid.cell_thermodynamics(
        evolving_temperature, False
    ) + fluid.normalize_velocity(fluid.metric_array())

    grhd_eqs = GRHD_Equations(
        evolving_temperature=evolving_temperature,
        CoordSystem=CoordSystem,
        enable_rfm_precompute=enable_rfm_precompute,
    )

    grhd_eqs.compute_T4UU()

    # Step 7: Select the 10 independent components of the symmetric Stress-Energy Tensor
    output_vars = [
        grhd_eqs.T4UU[0][0],
        grhd_eqs.T4UU[0][1],
        grhd_eqs.T4UU[0][2],
        grhd_eqs.T4UU[0][3],
        grhd_eqs.T4UU[1][1],
        grhd_eqs.T4UU[1][2],
        grhd_eqs.T4UU[1][3],
        grhd_eqs.T4UU[2][2],
        grhd_eqs.T4UU[2][3],
        grhd_eqs.T4UU[3][3],
    ]

    # Step 8: Map symbolic outputs to specific grid functions in auxevol_gfs
    vars_grid_access = [
        gri.BHaHGridFunction.access_gf("T4UU00", gf_array_name="auxevol_gfs"),
        gri.BHaHGridFunction.access_gf("T4UU01", gf_array_name="auxevol_gfs"),
        gri.BHaHGridFunction.access_gf("T4UU02", gf_array_name="auxevol_gfs"),
        gri.BHaHGridFunction.access_gf("T4UU03", gf_array_name="auxevol_gfs"),
        gri.BHaHGridFunction.access_gf("T4UU11", gf_array_name="auxevol_gfs"),
        gri.BHaHGridFunction.access_gf("T4UU12", gf_array_name="auxevol_gfs"),
        gri.BHaHGridFunction.access_gf("T4UU13", gf_array_name="auxevol_gfs"),
        gri.BHaHGridFunction.access_gf("T4UU22", gf_array_name="auxevol_gfs"),
        gri.BHaHGridFunction.access_gf("T4UU23", gf_array_name="auxevol_gfs"),
        gri.BHaHGridFunction.access_gf("T4UU33", gf_array_name="auxevol_gfs"),
    ]

    # Step 9: Generate C code (with SIMD/Golden Kernel support) and wrap in a loop
    body = lp.simple_loop(
        loop_body=pre_body_str
        + ccg.c_codegen(
            output_vars,
            vars_grid_access,
            enable_fd_codegen=True,
            enable_simd=enable_intrinsics,
            enable_GoldenKernels=enable_GoldenKernels,
        ),
        loop_region="all points",
        enable_intrinsics=enable_intrinsics,
        CoordSystem=CoordSystem,
        enable_rfm_precompute=enable_rfm_precompute,
        read_xxs=not enable_rfm_precompute,
        OMP_collapse=OMP_collapse,
    )

    # Step 10: Register the final C function
    cfc.register_CFunction(
        include_CodeParameters_h=True,
        includes=includes,
        desc=desc,
        cfunc_type=cfunc_type,
        CoordSystem_for_wrapper_func=CoordSystem,
        name=name,
        params=params,
        body=body,
        enable_simd=enable_intrinsics,
    )
    return pcg.NRPyEnv()
