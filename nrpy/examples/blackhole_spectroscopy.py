"""
Black hole spectroscopy example.

Specifically, evolve Brill-Lindquist initial data forward in time
  and monitors the ringing of the merged black hole over time via
  psi4.
This example sets up a complete C code for solving the GR field
  equations in curvilinear coordinates on a cell-centered grid,
  using a reference metric approach.

Author: Zachariah B. Etienne
        zachetie **at** gmail **dot* com
"""

import argparse
import os

#########################################################
# STEP 1: Import needed Python modules, then set codegen
#         and compile-time parameters.
import shlex
import shutil
import subprocess
from pathlib import Path
from typing import List, Optional

import nrpy.helpers.parallel_codegen as pcg
from nrpy import params as par
from nrpy.helpers.generic import copy_files
from nrpy.infrastructures import BHaH

parser = argparse.ArgumentParser(description="Black hole spectroscopy NRPy example")
parser.add_argument(
    "--cuda",
    action="store_true",
    help="Use CUDA parallelization.",
)
parser.add_argument(
    "--fccz4",
    action="store_true",
    help="Use fCCZ4 instead of BSSN evolution equations.",
)
parser.add_argument(
    "--floating_point_precision",
    type=str,
    help="Floating point precision (e.g. float, double).",
    default="double",
)
parser.add_argument(
    "--cce",
    action="store_true",
    help="Enable SpECTRE CCE MetricNodal worldtube HDF5 diagnostics "
    "(requires OpenMP, double precision, and libhdf5).",
)
args = parser.parse_args()

# Code-generation-time parameters:
fp_type = args.floating_point_precision.lower()
enable_fCCZ4 = args.fccz4
enable_cce_diagnostics = args.cce
enable_YBS_Gamma_constraint_adjustment = False
enable_YBS_momentum_constraint_adjustment = False
# Default to openmp; override with cuda if --cuda is set
parallelization = "cuda" if args.cuda else "openmp"
if parallelization not in ["openmp", "cuda"]:
    raise ValueError(
        f"Invalid parallelization strategy: {parallelization}. "
        "Choose 'openmp' or 'cuda'."
    )

par.set_parval_from_str("Infrastructure", "BHaH")
par.set_parval_from_str("parallelization", parallelization)
par.set_parval_from_str("fp_type", fp_type)

# Code-generation-time parameters:
project_name = "blackhole_spectroscopy"
CoordSystem = "SinhCylindrical"
IDtype = "TP_Interp"
IDCoordSystem = "Cartesian"
num_fisheye_transitions: Optional[int] = (
    int(CoordSystem.replace("GeneralRFM_fisheyeN", ""))
    if CoordSystem.startswith("GeneralRFM_fisheyeN")
    else None
)

initial_sep = 0.5
mass_ratio = 1.0  # must be >= 1.0. Will need higher resolution for > 1.0.
BH_m_chix = 0.0  # dimensionless spin parameter for less-massive BH
BH_M_chix = 0.0  # dimensionless spin parameter for more-massive BH
initial_p_r = 0.0  # want this to be <= 0.0. 0.0 -> fall from rest, < 0.0 -> boosted toward each other.
TP_npoints_A = 48
TP_npoints_B = 48
TP_npoints_phi = 4

enable_KreissOliger_dissipation = True
enable_CAKO = True
enable_CAHD = False
enable_SSL = True
KreissOliger_strength_gauge = 0.99
KreissOliger_strength_nongauge = 0.3
LapseEvolutionOption = "OnePlusLog"
ShiftEvolutionOption = "GammaDriving2ndOrder_Covariant"
GammaDriving_eta = 2.0
grid_physical_size = 300.0
diagnostics_output_every = 0.5
default_checkpoint_every = 2.0
t_final = 1.5 * grid_physical_size
swm2sh_maximum_l_mode_generated = 8
swm2sh_maximum_l_mode_to_compute = 2  # for consistency with NRPy 1.0 version.
enable_psi4_diagnostics = True
Nxx_dict = {
    "SinhSpherical": [800, 16, 2],
    "SinhCylindrical": [400, 2, 1200],
    "GeneralRFM_fisheyeN1": [200, 200, 200],
    "GeneralRFM_fisheyeN2": [200, 200, 200],
}
# Fisheye parameter defaults exposed via physical fisheye parameters in .par.
fisheye_param_defaults: dict[str, float] = {}
if num_fisheye_transitions == 1:
    fisheye_param_defaults = {
        "fisheye_phys_a0": 1.0,
        "fisheye_phys_a1": 2.0,
        "fisheye_phys_L": grid_physical_size,
        "fisheye_phys_r_trans1": 50.0,
        "fisheye_phys_w_trans1": 10.0,
    }
elif num_fisheye_transitions == 2:
    fisheye_param_defaults = {
        "fisheye_phys_a0": 1.0,
        "fisheye_phys_a1": 2.0,
        "fisheye_phys_a2": 4.0,
        "fisheye_phys_L": grid_physical_size,
        "fisheye_phys_r_trans1": 50.0,
        "fisheye_phys_w_trans1": 10.0,
        "fisheye_phys_r_trans2": 150.0,
        "fisheye_phys_w_trans2": 20.0,
    }
default_BH1_mass = default_BH2_mass = 0.5
default_BH1_z_posn = +0.25
default_BH2_z_posn = -0.25
MoL_method = "RK4"
enable_RK3_accumulation = MoL_method in ("RK3 Ralston", "RK3 Heun")
fd_order = 8
radiation_BC_fd_order = 4
separate_Ricci_and_BSSN_RHS = True
# Store partial_k h_ij in the hDDdD gridfunctions once per RK substep, so that Ricci_eval
# rebuilds each mixed second derivative of hDD as a single first derivative of a stored
# gridfunction instead of a 2D stencil, and reads partial_k h_ij instead of recomputing it.
# hDDdD is a SCRATCH gridfunction: it is stored in the Method of Lines buffer that rhs_eval
# overwrites later in the same substep (see rhs_string below), so it costs no memory.
# CUDA double precision only: on the RTX 4060 Ti the standard 64x64x128 SinhCylindrical
# benchmark through t_final=0.5 measures 27.80 s -> 25.08 s; on 8 pinned CPU cores the same
# change measures 56.16 s -> 58.02 s, because there the 18 arrays written by hDDdD_eval cost
# more than the arithmetic they remove. An earlier attempt to extend the scheme to vetU, cf and
# alpha was measured on the tree of 09-09-2026 and rejected: 32.03 s without stored derivatives,
# 28.91 s with hDDdD alone, 29.85 s with the extension. That attempt stacked the extension on an
# hDDdD that was itself in AUXEVOL, so it carried twenty-eight arrays where the change below
# carries ten, and it ran before the register-pressure statement ordering and the inlining of the
# finite-difference helpers, which is what put rhs_eval at the FP64 issue peak where trading
# memory traffic for arithmetic pays. Measured for SinhCylindrical, fd_order 8, double.
# Diagonal RK3 uses all three evolved-field arrays during stage 2, so none
# can serve as scratch for stored metric derivatives.
enable_hDDdD_gridfunctions = (
    separate_Ricci_and_BSSN_RHS
    and parallelization == "cuda"
    and fp_type == "double"
    and not enable_RK3_accumulation
)
# The same tensor-product identity for the BSSN right-hand sides: store the first derivatives of
# cf, alpha and vetU that its fifteen mixed second derivatives are built from, so that each
# becomes a nine-point first derivative of a stored gridfunction instead of a 64-term
# tensor-product stencil. These are ordinary AUXEVOL gridfunctions rather than SCRATCH, because
# rhs_eval reads them with a stencil while writing the Method of Lines buffer, so they cost memory:
# NUM_AUXEVOL_GFS goes 6 -> 16, about 61 MB and 10% of the run's footprint on the standard grid,
# in device memory and again in the host mirror (see cfdD_alphadD_vetUdD_eval.py, which also
# records why ten gridfunctions and not five). Off by default for that reason. CUDA builds only:
# on the RTX 4060 Ti the standard 64x64x128 SinhCylindrical benchmark through t_final=0.5 measures
# 24.97 s -> 22.74 s, with rhs_eval itself 16.95 ms -> 13.50 ms per call, because that kernel runs
# at 85% of the FP64 issue peak and this removes 20.6% of its FP64 instructions. Measured for
# SinhCylindrical, fd_order 8, double.
enable_cfdD_alphadD_vetUdD_gridfunctions_for_GPU = False
if enable_cfdD_alphadD_vetUdD_gridfunctions_for_GPU and parallelization != "cuda":
    raise ValueError(
        "enable_cfdD_alphadD_vetUdD_gridfunctions_for_GPU requires --cuda."
    )
enable_parallel_codegen = True
enable_rfm_precompute = True  # WIP: Will remove; for ease of maintenance we are no longer supporting disabled
enable_intrinsics = True  # WIP: Will remove; for ease of maintenance we are no longer supporting disabled
enable_fd_functions = True
boundary_conditions_desc = "outgoing radiation"

set_of_CoordSystems = {CoordSystem}
num_cuda_streams = 1
enable_bhahaha = parallelization == "openmp"
if enable_bhahaha and fp_type != "double":
    raise ValueError(
        "BHaHAHA integration currently requires --floating_point_precision double."
    )
if enable_cce_diagnostics and (parallelization == "cuda" or fp_type != "double"):
    raise ValueError(
        "--cce requires OpenMP (no --cuda) and --floating_point_precision double."
    )

# Resolve HDF5 compile/link flags for --cce before deleting the project directory:
# env vars -> pkg-config -> h5cc -show -> RuntimeError.
hdf5_cflags: List[str] = []
hdf5_libs: List[str] = []
if enable_cce_diagnostics:
    env_hdf5_cflags = os.environ.get("HDF5_CFLAGS", "").strip()
    env_hdf5_libs = os.environ.get("HDF5_LIBS", "").strip()
    if env_hdf5_libs:
        hdf5_cflags = shlex.split(env_hdf5_cflags)
        hdf5_libs = shlex.split(env_hdf5_libs)
    else:
        if shutil.which("pkg-config") is not None:
            for pkg_name in ("hdf5", "hdf5-serial"):
                c_res = subprocess.run(
                    ["pkg-config", "--cflags", pkg_name],
                    capture_output=True,
                    text=True,
                    check=False,
                )
                l_res = subprocess.run(
                    ["pkg-config", "--libs", pkg_name],
                    capture_output=True,
                    text=True,
                    check=False,
                )
                if (
                    c_res.returncode == 0
                    and l_res.returncode == 0
                    and l_res.stdout.strip()
                ):
                    hdf5_cflags = shlex.split(c_res.stdout)
                    hdf5_libs = shlex.split(l_res.stdout)
                    break
        if not hdf5_libs and shutil.which("h5cc") is not None:
            h5cc_res = subprocess.run(
                ["h5cc", "-show"],
                capture_output=True,
                text=True,
                check=False,
            )
            if h5cc_res.returncode == 0 and h5cc_res.stdout.strip():
                for tok in shlex.split(h5cc_res.stdout)[1:]:
                    if tok.startswith(("-I", "-D")):
                        hdf5_cflags.append(tok)
                    elif tok.startswith(("-L", "-l", "-Wl,")) or tok.endswith(
                        (".a", ".so", ".dylib")
                    ):
                        hdf5_libs.append(tok)
        if not hdf5_libs:
            raise RuntimeError(
                "Could not resolve HDF5 compile/link flags for --cce. Install libhdf5 "
                "(pkg-config hdf5 / hdf5-serial or h5cc) or set HDF5_CFLAGS and HDF5_LIBS."
            )

BHaHAHA_subdir = "BHaHAHA"
if fd_order != 6:
    BHaHAHA_subdir = f"BHaHAHA-{fd_order}o"

OMP_collapse = 1
if "Spherical" in CoordSystem:
    par.set_parval_from_str("symmetry_axes", "2")
    OMP_collapse = 2  # about 2x faster
    if CoordSystem == "SinhSpherical":
        sinh_width = 0.2
if "Cylindrical" in CoordSystem:
    par.set_parval_from_str("symmetry_axes", "1")
    OMP_collapse = 2  # might be slightly faster
    if CoordSystem == "SinhCylindrical":
        sinh_width = 0.2

project_dir = os.path.join("project", project_name)

# First clean the project directory, if it exists.
shutil.rmtree(project_dir, ignore_errors=True)

# Set NRPy parameters that steer the code generation
par.set_parval_from_str("enable_parallel_codegen", enable_parallel_codegen)
par.set_parval_from_str("fd_order", fd_order)
par.set_parval_from_str("CoordSystem_to_register_CodeParameters", CoordSystem)

#########################################################
# STEP 2: Declare core C functions & register each to
#         cfc.CFunction_dict["function_name"]

if enable_bhahaha:
    try:
        # Attempt to run as a script path
        subprocess.run(
            [
                "python",
                "nrpy/examples/bhahaha.py",
                "--fdorder",
                str(fd_order),
                "--outrootdir",
                project_dir,
            ],
            check=True,
        )
    except subprocess.CalledProcessError:
        # If it fails (e.g., from a pip install), try running as a module
        subprocess.run(
            [
                "python",
                "-m",
                "nrpy.examples.bhahaha",
                "--fdorder",
                str(fd_order),
                "--outrootdir",
                project_dir,
            ],
            check=True,
        )
    BHaH.BHaHAHA.BHaH_implementation.register_CFunction_bhahaha_find_horizons(
        max_horizons=3
    )
if enable_bhahaha or enable_psi4_diagnostics or enable_cce_diagnostics:
    BHaH.BHaHAHA.interpolation_3d_general__uniform_src_grid.register_CFunction_interpolation_3d_general__uniform_src_grid(
        enable_simd=enable_intrinsics,
        project_dir=project_dir,
        use_cpp=(parallelization == "cuda"),
    )

if parallelization == "cuda":
    BHaH.parallelization.cuda_utilities.register_CFunctions_HostDevice__operations()
    BHaH.parallelization.cuda_utilities.register_CFunction_find_global_minimum()
    BHaH.parallelization.cuda_utilities.register_CFunction_find_global_sum()

BHaH.general_relativity.NRPyPN_quasicircular_momenta.register_CFunction_NRPyPN_quasicircular_momenta()
BHaH.general_relativity.TwoPunctures.TwoPunctures_lib.register_C_functions()
BHaH.general_relativity.initial_data.register_CFunction_initial_data(
    IDtype=IDtype,
    IDCoordSystem=IDCoordSystem,
    set_of_CoordSystems=set_of_CoordSystems,
    enable_rfm_precompute=enable_rfm_precompute,
    enable_checkpointing=True,
    enable_conformal_projection=True,
    enable_fCCZ4=enable_fCCZ4,
    ID_persist_struct_str=BHaH.general_relativity.TwoPunctures.ID_persist_struct.ID_persist_str(),
    populate_ID_persist_struct_str=r"""
initialize_ID_persist_struct(commondata, &ID_persist);
// SSL requires alpha=W=(psi+u)^-2 initially; see arXiv:2404.01137.
snprintf(ID_persist.initial_lapse, 100, "W");
TP_solve(&ID_persist);
""",
    free_ID_persist_struct_str=r"""
{
  extern void free_derivs (derivs * v, int n);  // <- Needed to free memory allocated by TwoPunctures.
  // <- Free memory allocated within ID_persist.
  // Now that we're finished with par.v and par.cf_v (needed in setting up ID, we can free up memory for TwoPunctures' grids...
  free_derivs (&ID_persist.v,    ID_persist.npoints_A * ID_persist.npoints_B * ID_persist.npoints_phi);
  free_derivs (&ID_persist.cf_v, ID_persist.npoints_A * ID_persist.npoints_B * ID_persist.npoints_phi);
}
""",
)
BHaH.diagnostics.diagnostics.register_all_diagnostics(
    project_dir=project_dir,
    set_of_CoordSystems=set_of_CoordSystems,
    default_diagnostics_out_every=diagnostics_output_every,
    enable_nearest_diagnostics=True,
    enable_interp_diagnostics=False,
    enable_volume_integration_diagnostics=True,
    enable_free_auxevol=False,
    enable_psi4_diagnostics=enable_psi4_diagnostics,
    enable_bhahaha=enable_bhahaha,
    enable_cce_diagnostics=enable_cce_diagnostics,
)
BHaH.general_relativity.diagnostic_gfs_set.register_CFunction_diagnostic_gfs_set(
    enable_interp_diagnostics=False,
    enable_psi4=enable_psi4_diagnostics,
    enable_hDDdD_gridfunctions=enable_hDDdD_gridfunctions,
)
BHaH.general_relativity.diagnostics_nearest.register_CFunction_diagnostics_nearest()
BHaH.general_relativity.diagnostics_volume_integration.register_CFunction_diagnostics_volume_integration()
if enable_rfm_precompute:
    BHaH.rfm_precompute.register_CFunctions_rfm_precompute(
        set_of_CoordSystems=set_of_CoordSystems,
    )
enable_rhs_eval_with_Ricci = (
    parallelization == "openmp"
    and separate_Ricci_and_BSSN_RHS
    and enable_rfm_precompute
    and not enable_fCCZ4
    and not enable_hDDdD_gridfunctions
    and not enable_cfdD_alphadD_vetUdD_gridfunctions_for_GPU
)
BHaH.general_relativity.rhs_eval.register_CFunction_rhs_eval(
    enable_RK3_accumulation=enable_RK3_accumulation,
    CoordSystem=CoordSystem,
    enable_rfm_precompute=enable_rfm_precompute,
    enable_RbarDD_gridfunctions=separate_Ricci_and_BSSN_RHS,
    enable_T4munu=False,
    enable_intrinsics=enable_intrinsics,
    enable_fd_functions=enable_fd_functions,
    LapseEvolutionOption=LapseEvolutionOption,
    ShiftEvolutionOption=ShiftEvolutionOption,
    enable_KreissOliger_dissipation=enable_KreissOliger_dissipation,
    KreissOliger_strength_gauge=KreissOliger_strength_gauge,
    KreissOliger_strength_nongauge=KreissOliger_strength_nongauge,
    enable_CAKO=enable_CAKO,
    enable_CAHD=enable_CAHD,
    enable_SSL=enable_SSL,
    enable_fCCZ4=enable_fCCZ4,
    enable_YBS_Gamma_constraint_adjustment=enable_YBS_Gamma_constraint_adjustment,
    enable_YBS_momentum_constraint_adjustment=(
        enable_YBS_momentum_constraint_adjustment
    ),
    OMP_collapse=OMP_collapse,
    enable_cfdD_alphadD_vetUdD_gridfunctions=enable_cfdD_alphadD_vetUdD_gridfunctions_for_GPU,
    enable_cpu_tiling=enable_rhs_eval_with_Ricci,
)
if enable_cfdD_alphadD_vetUdD_gridfunctions_for_GPU:
    BHaH.general_relativity.cfdD_alphadD_vetUdD_eval.register_CFunction_cfdD_alphadD_vetUdD_eval(
        CoordSystem=CoordSystem,
        enable_intrinsics=enable_intrinsics,
        enable_fd_functions=enable_fd_functions,
        OMP_collapse=OMP_collapse,
    )
if enable_CAHD or enable_YBS_momentum_constraint_adjustment:
    BHaH.general_relativity.dsmin_gf.register_CFunction_dsmin_auxevol_gridfunction(
        {CoordSystem}
    )
if enable_hDDdD_gridfunctions:
    BHaH.general_relativity.hDDdD_eval.register_CFunction_hDDdD_eval(
        CoordSystem=CoordSystem,
        enable_intrinsics=enable_intrinsics,
        enable_fd_functions=enable_fd_functions,
        OMP_collapse=OMP_collapse,
    )
if separate_Ricci_and_BSSN_RHS:
    BHaH.general_relativity.Ricci_eval.register_CFunction_Ricci_eval(
        CoordSystem=CoordSystem,
        enable_intrinsics=enable_intrinsics,
        enable_fd_functions=enable_fd_functions,
        OMP_collapse=OMP_collapse,
        enable_hDDdD_gridfunctions=enable_hDDdD_gridfunctions,
        enable_cpu_tiling=enable_rhs_eval_with_Ricci,
    )
    if parallelization == "cuda":
        BHaH.general_relativity.Ricci_eval.register_CFunction_Ricci_eval(
            CoordSystem=CoordSystem,
            enable_intrinsics=enable_intrinsics,
            enable_fd_functions=enable_fd_functions,
            OMP_collapse=OMP_collapse,
            host_only_version=True,
        )

if enable_rhs_eval_with_Ricci:
    BHaH.general_relativity.rhs_eval.register_CFunction_rhs_eval_with_Ricci(CoordSystem)

BHaH.general_relativity.enforce_detgbar_equals_detghat_trAzero.register_CFunction_enforce_detgbar_equals_detghat_trAzero(
    CoordSystem=CoordSystem,
    enable_rfm_precompute=enable_rfm_precompute,
    enable_fd_functions=enable_fd_functions,
    OMP_collapse=OMP_collapse,
)
BHaH.general_relativity.constraints_eval.register_CFunction_constraints_eval(
    CoordSystem=CoordSystem,
    enable_T4munu=False,
    enable_fd_functions=enable_fd_functions,
    OMP_collapse=OMP_collapse,
)

if enable_psi4_diagnostics:
    BHaH.general_relativity.psi4.psi4.register_CFunction_psi4(
        CoordSystem=CoordSystem,
        OMP_collapse=OMP_collapse,
        enable_fd_functions=enable_fd_functions,
    )
    BHaH.special_functions.spin_weight_minus2_spherical_harmonics.register_CFunction_spin_weight_minus2_sph_harmonics(
        swm2sh_maximum_l_mode_generated=swm2sh_maximum_l_mode_generated
    )
if enable_cce_diagnostics:
    BHaH.diagnostics.CCE.cce_rfm_to_Cart_metric_single_point.register_CFunction_cce_rfm_to_Cart_metric_single_point(
        CoordSystem=CoordSystem,
    )

if __name__ == "__main__":
    pcg.do_parallel_codegen()
# Does not need to be parallelized.
if enable_psi4_diagnostics:
    BHaH.general_relativity.psi4_spinweightm2_decomposition.register_CFunction_psi4_spinweightm2_decomposition()
if enable_cce_diagnostics:
    BHaH.diagnostics.CCE.cce_worldtube_data_output.register_CFunction_cce_worldtube_data_output(
        enable_rfm_precompute=enable_rfm_precompute,
        enable_RbarDD_gridfunctions=separate_Ricci_and_BSSN_RHS,
        enable_SSL=enable_SSL,
        enable_hDDdD_gridfunctions=enable_hDDdD_gridfunctions,
        fd_order=None,
        default_cce_out_every=diagnostics_output_every,
    )

if num_fisheye_transitions is not None:
    BHaH.fisheye.phys_params_to_fisheye.register_CFunction_fisheye_params_from_physical_N(
        num_transitions=num_fisheye_transitions
    )

BHaH.numerical_grids_and_timestep.register_CFunctions(
    set_of_CoordSystems=set_of_CoordSystems,
    list_of_grid_physical_sizes=[grid_physical_size],
    Nxx_dict=Nxx_dict,
    enable_rfm_precompute=enable_rfm_precompute,
    enable_CurviBCs=True,
)

BHaH.CurviBoundaryConditions.register_all.register_C_functions(
    enable_RK3_accumulation=enable_RK3_accumulation,
    set_of_CoordSystems=set_of_CoordSystems,
    radiation_BC_fd_order=radiation_BC_fd_order,
    set_parity_on_aux=True,
)

rhs_string = ""
if enable_SSL:
    rhs_string += """
// Set SSL strength (SSL_Gaussian_prefactor):
commondata->SSL_Gaussian_prefactor = commondata->SSL_h * exp(-commondata->time * commondata->time / (2 * commondata->SSL_sigma * commondata->SSL_sigma));
"""
if enable_hDDdD_gridfunctions:
    # hDDdD_eval writes the SCRATCH gridfunctions into RK_OUTPUT_GFS, and Ricci_eval
    # reads them back. This is safe because rhs_eval overwrites every interior point
    # of RK_OUTPUT_GFS later in this substep and nothing reads that buffer before
    # rhs_eval, so its contents are dead here; its ghost zones hold stale data either
    # way until the boundary conditions rewrite them. The SCRATCH set must fit in the
    # evolved-gridfunction buffer.
    rhs_string += """
#if NUM_SCRATCH_GFS > NUM_EVOL_GFS
#error "hDDdD scratch gridfunctions do not fit in the Method of Lines buffer that stores them"
#endif
hDDdD_eval(params, RK_INPUT_GFS, RK_OUTPUT_GFS);
Ricci_eval(params, rfmstruct, RK_INPUT_GFS, RK_OUTPUT_GFS, auxevol_gfs);"""
elif separate_Ricci_and_BSSN_RHS:
    rhs_string += "Ricci_eval(params, rfmstruct, RK_INPUT_GFS, auxevol_gfs);"
if enable_cfdD_alphadD_vetUdD_gridfunctions_for_GPU:
    # Must precede rhs_eval, which reads these values within the substep.
    rhs_string += "\ncfdD_alphadD_vetUdD_eval(params, RK_INPUT_GFS, auxevol_gfs);"
rhs_string, rhs_accumulation_string = BHaH.general_relativity.rhs_eval.MoL_rhs_strings(
    pre_rhs_string=rhs_string, enable_rfm_precompute=enable_rfm_precompute
)
if enable_rhs_eval_with_Ricci:
    rhs_string = rhs_string.replace(
        "Ricci_eval(params, rfmstruct, RK_INPUT_GFS, auxevol_gfs);", ""
    ).replace("rhs_eval(", "rhs_eval_with_Ricci(")

BHaH.MoLtimestepping.register_all.register_CFunctions(
    MoL_method=MoL_method,
    rhs_string=rhs_string,
    rhs_accumulation_string=rhs_accumulation_string,
    post_rhs_string="""if (strncmp(commondata->outer_bc_type, "extrapolation", 50) == 0)
  apply_bcs_outerextrap_and_inner(commondata, params, bcstruct, RK_OUTPUT_GFS);
  enforce_detgbar_equals_detghat_trAzero(params, rfmstruct, RK_OUTPUT_GFS, auxevol_gfs);""",
    enable_rfm_precompute=enable_rfm_precompute,
    enable_curviBCs=True,
)
BHaH.xx_tofrom_Cart.register_CFunction_Cart_to_xx_and_nearest_i0i1i2_assume_valid(
    CoordSystem
)
BHaH.xx_tofrom_Cart.register_CFunction_xx_to_Cart(CoordSystem)
BHaH.read_checkpoint.register_CFunction_read_checkpoint(enable_bhahaha=enable_bhahaha)
BHaH.write_checkpoint.register_CFunction_write_checkpoint(
    default_checkpoint_every=default_checkpoint_every,
    enable_bhahaha=enable_bhahaha,
)
BHaH.diagnostics.progress_indicator.register_CFunction_progress_indicator()
BHaH.general_relativity.basis_transforms.register_all.register_CFunctions(
    set_of_CoordSystems=set_of_CoordSystems,
)
BHaH.rfm_wrapper_functions.register_CFunctions_CoordSystem_wrapper_funcs()

# Reset CodeParameter defaults according to variables set above.
# Coord system parameters
if "Spherical" in CoordSystem:
    par.adjust_CodeParam_default("CFL_FACTOR", 1.0)
if "Cylindrical" in CoordSystem:
    par.adjust_CodeParam_default("CFL_FACTOR", 0.5)

if CoordSystem == "SinhSpherical":
    par.adjust_CodeParam_default("SINHW", sinh_width)
if CoordSystem == "SinhCylindrical":
    par.adjust_CodeParam_default("AMPLRHO", grid_physical_size)
    par.adjust_CodeParam_default("AMPLZ", grid_physical_size)
    par.adjust_CodeParam_default("SINHWRHO", sinh_width)
    par.adjust_CodeParam_default("SINHWZ", sinh_width)
par.adjust_CodeParam_default("t_final", t_final)
# Initial data parameters
par.adjust_CodeParam_default("initial_sep", initial_sep)
par.adjust_CodeParam_default("mass_ratio", mass_ratio)
par.adjust_CodeParam_default("bbhxy_BH_m_chix", BH_m_chix)
par.adjust_CodeParam_default("bbhxy_BH_M_chix", BH_M_chix)
par.adjust_CodeParam_default("initial_p_t", 0.0)
par.adjust_CodeParam_default("initial_p_r", initial_p_r)
par.adjust_CodeParam_default("TP_npoints_A", TP_npoints_A)
par.adjust_CodeParam_default("TP_npoints_B", TP_npoints_B)
par.adjust_CodeParam_default("TP_npoints_phi", TP_npoints_phi)
# Leave TwoPunctures bare masses unset by default so it solves for them
# to match target ADM masses, as in the original, NRPy1 workflow.
par.adjust_CodeParam_default("TP_bare_mass_m", -1.0)
par.adjust_CodeParam_default("TP_bare_mass_M", -1.0)
# Evolution / diagnostics parameters
par.adjust_CodeParam_default("eta", GammaDriving_eta)
if enable_psi4_diagnostics:
    par.adjust_CodeParam_default(
        "swm2sh_maximum_l_mode_to_compute", swm2sh_maximum_l_mode_to_compute
    )
if enable_bhahaha:
    # Set BHaHAHA defaults for the two individual horizons plus a common horizon.
    par.adjust_CodeParam_default(
        "bah_initial_grid_z_center", [default_BH1_z_posn, default_BH2_z_posn, 0.0]
    )
    par.adjust_CodeParam_default("bah_Nr_interp_max", 40)
    par.adjust_CodeParam_default(
        "bah_M_scale",
        [default_BH1_mass, default_BH2_mass, default_BH1_mass + default_BH2_mass],
    )
    par.adjust_CodeParam_default(
        "bah_max_search_radius",
        [
            0.6 * default_BH1_mass,
            0.6 * default_BH2_mass,
            1.1 * (default_BH1_mass + default_BH2_mass),
        ],
    )
    par.adjust_CodeParam_default(
        "bah_Theta_L2_times_M_tolerance",
        [2e-4, 2e-4, 2e-4],
    )
    par.adjust_CodeParam_default("bah_enable_BBH_mode", 1)
    par.adjust_CodeParam_default("bah_verbosity_level", 0)
if num_fisheye_transitions is not None:
    for parname, value in fisheye_param_defaults.items():
        par.adjust_CodeParam_default(parname, value)

#########################################################
# STEP 3: Generate header files, register C functions and
#         command line parameters, set up boundary conditions,
#         and create a Makefile for this project.
#         Project is output to project/[project_name]/
BHaH.diagnostics.diagnostic_gfs_h_create.diagnostics_gfs_h_create(
    project_dir=project_dir
)
BHaH.CodeParameters.write_CodeParameters_h_files(project_dir=project_dir)
BHaH.CodeParameters.register_CFunctions_params_commondata_struct_set_to_default()
BHaH.cmdline_input_and_parfiles.generate_default_parfile(
    project_dir=project_dir, project_name=project_name
)
BHaH.cmdline_input_and_parfiles.register_CFunction_cmdline_input_and_parfile_parser(
    project_name=project_name, cmdline_inputs=["convergence_factor"]
)
copy_files(
    package="nrpy.infrastructures.BHaH.general_relativity.TwoPunctures",
    filenames_list=["TwoPunctures.h", "TP_utilities.h"],
    project_dir=project_dir,
    subdirectory="TwoPunctures",
)
gpu_defines_filename = BHaH.BHaH_device_defines_h.output_device_headers(
    project_dir,
    num_streams=num_cuda_streams,
    set_parity_on_aux=True,
)
BHaH.BHaH_defines_h.output_BHaH_defines_h(
    additional_includes=[
        str(Path("TwoPunctures") / Path("TwoPunctures.h")),
        *([os.path.join(BHaHAHA_subdir, "BHaHAHA.h")] if enable_bhahaha else []),
    ],
    project_dir=project_dir,
    enable_rfm_precompute=enable_rfm_precompute,
    fin_NGHOSTS_add_one_for_upwinding_or_KO=True,
    DOUBLE_means="double" if fp_type == "float" else "REAL",
    restrict_pointer_type="*" if parallelization == "cuda" else "*restrict",
)
post_non_y_n_auxevol_mallocs = ""
if enable_CAHD or enable_YBS_momentum_constraint_adjustment:
    post_non_y_n_auxevol_mallocs = """for(int grid=0; grid<commondata.NUMGRIDS; grid++) {
    dsmin_auxevol_gridfunction(&griddata[grid].params, griddata[grid].xx, griddata[grid].gridfuncs.auxevol_gfs);
}\n""".replace(
        "griddata", "griddata_device" if parallelization == "cuda" else "griddata"
    )

# Set griddata struct used for calculations to griddata_device for certain parallelizations
compute_griddata = "griddata_device" if parallelization == "cuda" else "griddata"
post_params_struct_set_to_default = ""
if num_fisheye_transitions is not None:
    post_params_struct_set_to_default = BHaH.fisheye.phys_params_to_fisheye.build_post_params_struct_set_to_default_hook(
        num_transitions=num_fisheye_transitions,
        compute_griddata=compute_griddata,
    )

# Define post_MoL_step_forward_in_time string for main function
BHaH.main_c.register_CFunction_main_c(
    MoL_method=MoL_method,
    initial_data_desc=IDtype,
    boundary_conditions_desc=boundary_conditions_desc,
    post_non_y_n_auxevol_mallocs=post_non_y_n_auxevol_mallocs,
    post_params_struct_set_to_default=post_params_struct_set_to_default,
    pre_MoL_step_forward_in_time=(
        f"write_checkpoint(&commondata, "
        f"{'griddata_host, griddata_device' if parallelization == 'cuda' else 'griddata'});\n"
    ),
)
BHaH.griddata_commondata.register_CFunction_griddata_free(
    enable_rfm_precompute=enable_rfm_precompute,
    enable_CurviBCs=True,
    enable_bhahaha=enable_bhahaha,
)

# SIMD intrinsics needed for 3D interpolation, constraints evaluation, etc.
intrinsics_file_list = ["simd_intrinsics.h"]
if parallelization == "cuda":
    # CUDA intrinsics needed for CUDA-enabled projects.
    intrinsics_file_list += ["cuda_intrinsics.h"]
copy_files(
    package="nrpy.helpers",
    filenames_list=intrinsics_file_list,
    project_dir=project_dir,
    subdirectory="intrinsics",
)

BHaH.Makefile_helpers.output_CFunctions_function_prototypes_and_construct_Makefile(
    project_dir=project_dir,
    project_name=project_name,
    exec_or_library_name=project_name,
    compiler_opt_option=("nvcc" if parallelization == "cuda" else "default"),
    addl_CFLAGS=["$(shell gsl-config --cflags)", *hdf5_cflags],
    addl_dirs_to_make=([BHaHAHA_subdir] if enable_bhahaha else []),
    addl_libraries=[
        "$(shell gsl-config --libs)",
        *([f"-L{BHaHAHA_subdir}", f"-l{BHaHAHA_subdir}"] if enable_bhahaha else []),
        *hdf5_libs,
    ],
    CC=("nvcc" if parallelization == "cuda" else "autodetect"),
    src_code_file_ext=("cu" if parallelization == "cuda" else "c"),
)
print(
    f"Finished! Now go into project/{project_name} and type `make` to build, then ./{project_name} to run."
)
print(f"    Parameter file can be found in {project_name}.par")
