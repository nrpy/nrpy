"""
Orchestrator for the CPU numerical-spacetime single-photon geodesic integrator.

This module constructs the standalone C project that evolves one photon through
a numerical spacetime sourced from the combined raytracing ``.bin`` generated
from ``two_blackholes_collide.py --raytracing-time ...``. It retains the batch
example's command-line inputs, numerical interpolation setup, parameter
defaults, and RKF45 registrations, but selects the single-photon integrator and
writes accepted trajectory states to ``trajectory.txt``. Initialization uses
the shared observer-tetrad initializer with one ray and runtime-selectable camera
tile geometry. RKF45 trial and stage diagnostics are enabled by default and
written to ``rkf45_trials.txt`` and ``rkf45_stages.txt``; diagnostic code can be
disabled from the command line. It also records the first RKF45 requests that
use synthetic temporal-stencil nodes outside the numerical time range and prints
the lower/upper flags and request times after integration. Optional terminal
and nonterminal planes record Brent-refined crossing states and local plane
coordinates in ``plane_crossings.txt``.

With ``--fast-light``, geometry is sampled at ``t_start`` throughout propagation,
retaining dynamical temporal derivatives while photon times continue advancing.
With ``--apparent-horizon-bin-path``, the photon stops inside a saved apparent
horizon and the latest horizon check is written to ``horizon_diagnostics.txt``.

Author: Dalton J. Moone
        daltonmoone **at** gmail **dot** com
"""

import argparse
import os
import shutil
import sys
from pathlib import Path

import nrpy.params as par
from nrpy.equations.general_relativity.geodesics import geodesics as geo
from nrpy.infrastructures.BHaH import BHaH_defines_h
from nrpy.infrastructures.BHaH import CodeParameters as CPs
from nrpy.infrastructures.BHaH import Makefile_helpers as Makefile
from nrpy.infrastructures.BHaH import cmdline_input_and_parfiles
from nrpy.infrastructures.BHaH.general_relativity.geodesics import (
    main_single,
    normalization_constraint,
)
from nrpy.infrastructures.BHaH.general_relativity.geodesics.geodesic_codegen import (
    geodesic_openmp_defines,
    numerical_photon_equations,
)
from nrpy.infrastructures.BHaH.general_relativity.geodesics.interpolation import (
    numerical_interpolation_hermite,
    numerical_interpolation_lagrange,
    time_window_manager_numerical,
)
from nrpy.infrastructures.BHaH.general_relativity.geodesics.photon import (
    axial_angular_momentum,
    calculate_ode_rhs_kernel,
    event_detection_manager_kernel,
    find_plane_crossings_brent,
    handle_non_terminal_plane_intersection,
    handle_terminal_plane_intersection,
    normal_observer_log_energy,
    photon_momentum_to_normalized_kernel,
    rkf45_finalize_and_control_kernel,
    rkf45_stage_update,
    set_initial_conditions_kernel,
    single_integrator_numerical,
)
from nrpy.infrastructures.BHaH.general_relativity.geodesics.raytracing_example_helper import (
    add_numerical_photon_cli,
    add_photon_cli,
    adjust_numerical_photon_defaults,
    validate_numerical_photon_cli,
)

if __name__ == "__main__":
    # Step 1: Configure command-line arguments for project generation.
    arg_parser = argparse.ArgumentParser(
        description=(
            "Generate a standalone numerical-spacetime photon geodesic "
            "project using the shared observer-tetrad initializer."
        ),
        epilog=(
            "To generate the example numerical spacetime data, run:\n"
            "python3 two_blackholes_collide.py --raytracing-time 7.5 0.25 "
            "--raytracing-data-mode g4DD --raytracing-coord-system "
            "SinhCylindricalv2n2 --raytracing-Nxx 72 2 12 "
            "--raytracing-domain 7.5 0.25 0.4 0.0625 0.0625\n\n"
            "Then run the generated raytracing export script and invoke:\n"
            "python3 photon_single_geodesic_integrator_numerical.py "
            "--bin-name two_blackholes_collide_z1_0p5_z2_neg0p5_M1_0p5_M2_0p5_"
            "tf_7p5_dt_0p25_SinhCylindricalv2n2_domain_7p5_0p25_0p4_0p0625_"
            "0p0625_72_2_12_g4DD.bin "
            "--coord-system-numerical SinhCylindricalv2n2 "
            "--domain 7.5 0.25 0.4 0.0625 0.0625 "
            "--t-numerical-end 7.5 --dt-spacetime-data 0.25 --t-start 6.0 "
            "--eom normalized --interpolation-family lagrange --interpolation-method g4DD "
            "--observer-position 5 0 0 --observer-look-forward -1 0 0 "
            "--observer-up 0 0 1 --observer-fov 1 1 --escape-radius 7"
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    add_photon_cli(arg_parser, require_fov=False)
    add_numerical_photon_cli(arg_parser)
    trial_debug_group = arg_parser.add_mutually_exclusive_group()
    trial_debug_group.add_argument(
        "--enable-rkf45-trial-debug",
        dest="enable_rkf45_trial_debug",
        action="store_true",
        help="Enable per-trial and per-stage RKF45 diagnostics (default).",
    )
    trial_debug_group.add_argument(
        "--disable-rkf45-trial-debug",
        dest="enable_rkf45_trial_debug",
        action="store_false",
        help="Disable per-trial and per-stage RKF45 diagnostics.",
    )
    arg_parser.set_defaults(enable_rkf45_trial_debug=True)
    if len(sys.argv) == 1:
        arg_parser.print_help()
        sys.exit(0)
    args = arg_parser.parse_args()
    validate_numerical_photon_cli(arg_parser, args)
    normalized_eom = args.eom == "normalized"
    axisymmetric_about_z = args.axisymmetric_about_z
    interpolation_method = args.interpolation_method
    hermite = args.interpolation_family == "hermite"
    rhs_uses_metric_derivatives = interpolation_method != "GammaUDD"

    # Step 2: Define strict project constants and simulation targets
    project_name = f"photon_single_geodesic_integrator_numerical_{interpolation_method}"
    exec_name = project_name
    project_dir = os.path.abspath(os.path.join(args.outdir, project_name))

    # Step 2.a: Define the target spacetime and particle type.
    SPACETIME = "Numerical"
    PARTICLE = "photon"
    GEO_KEY = f"{SPACETIME}_{PARTICLE}"
    coord_system_numerical = args.coord_system_numerical
    enable_simd = False

    # Step 3: Initialize the project directory and select the infrastructure backend
    print(f"Initializing project: {project_name}")
    shutil.rmtree(project_dir, ignore_errors=True)
    os.makedirs(project_dir, exist_ok=True)

    # Step 3.a: Select the BHaH OpenMP backend for this example.
    par.set_parval_from_str("Infrastructure", "BHaH")
    par.set_parval_from_str("parallelization", "openmp")
    par.set_parval_from_str(
        "CoordSystem_to_register_CodeParameters", coord_system_numerical
    )

    # Step 4: Build generic symbolic photon data for numerical evolution.
    print(f" -> Assembling symbolic data for {GEO_KEY}...")
    coordinate_symbols, geodesic_rhs, normalization_constraint_expr = (
        numerical_photon_equations(normalized_eom, rhs_uses_metric_derivatives)
    )
    # Step 5: Register C functions in split-pipeline order.
    print(" -> Registering C functions and local CodeParameters...")

    # Step 5.a: Register photon, candidate, and plane-result structures.
    set_initial_conditions_kernel.register_photon_batch_structs()
    find_plane_crossings_brent.register_plane_crossing_candidates()
    find_plane_crossings_brent.register_plane_crossing_root()
    handle_non_terminal_plane_intersection.register_non_terminal_plane_crossing_result()
    handle_terminal_plane_intersection.register_terminal_plane_crossing_result()
    u_expr, PiD_exprs = geo.GeodesicEquations.photon_momentum_to_normalized_quantities()
    if normalized_eom:
        photon_momentum_to_normalized_kernel.photon_momentum_to_normalized_kernel(
            u_expr, PiD_exprs
        )
    else:
        normal_observer_log_energy.normal_observer_log_energy(u_expr)

    # Step 5.b: Register normalization diagnostics.
    if not normalized_eom:
        # Direct launch validation uses the unscaled contraction.
        normalization_constraint.normalization_constraint(
            normalization_constraint_expr, PARTICLE
        )
    normalization_constraint.normalization_constraint(
        normalization_constraint_expr,
        PARTICLE,
        normalized_eom=normalized_eom,
        scale_photon_momentum=not normalized_eom,
    )
    if axisymmetric_about_z and args.enable_rkf45_trial_debug:
        axial_angular_momentum.axial_angular_momentum(normalized_eom=normalized_eom)

    # Step 5.c: Generate the selected interpolation family.
    time_window_manager_numerical.time_window_manager_numerical(
        interpolation_method,
        hermite=hermite,
    )
    if hermite:
        numerical_interpolation_hermite.register_CFunction_numerical_interpolation_hermite(
            normalized_eom=normalized_eom,
            track_synthetic_slice_usage=True,
            fast_light=args.fast_light,
        )
    else:
        numerical_interpolation_lagrange.register_CFunction_numerical_interpolation_lagrange(
            coord_system_numerical,
            interpolation_method=interpolation_method,
            enable_simd=enable_simd,
            project_dir=project_dir,
            normalized_eom=normalized_eom,
            active_rays_only=True,
            track_synthetic_slice_usage=True,
            fast_light=args.fast_light,
        )

    # Step 5.e: Register RKF45 evolution kernels.
    calculate_ode_rhs_kernel.calculate_ode_rhs_kernel(
        geodesic_rhs,
        coordinate_symbols,
        rhs_uses_metric_derivatives=rhs_uses_metric_derivatives,
        normalized_eom=normalized_eom,
    )
    rkf45_stage_update.rkf45_stage_update()
    find_plane_crossings_brent.plane_crossing_brent_refine_candidate(
        normalized_eom=normalized_eom,
        fast_light=args.fast_light,
        hermite=hermite,
        track_synthetic_slice_usage=True,
    )
    rkf45_finalize_and_control_kernel.rkf45_finalize_and_control_kernel(
        enable_numerical_time_window_step_cap=True,
        normalized_eom=normalized_eom,
        enable_rkf45_trial_debug=args.enable_rkf45_trial_debug,
        retry_interpolation_failures=True,
        enable_metric_gradient_tolerances=rhs_uses_metric_derivatives,
    )

    # Step 5.f: Detect accepted-step crossings and refine them after evolution.
    handle_terminal_plane_intersection.handle_terminal_plane_intersection(
        normalized_eom=normalized_eom
    )
    handle_non_terminal_plane_intersection.handle_non_terminal_plane_intersection(
        normalized_eom=normalized_eom
    )
    event_detection_manager_kernel.event_detection_manager_kernel(
        normalized_eom=normalized_eom,
    )
    find_plane_crossings_brent.find_plane_crossings_brent(
        normalized_eom=normalized_eom,
        fast_light=args.fast_light,
    )

    # Step 5.g: Register the single-photon integration function and C entry point.
    # The numerical interpolation and RKF45 registrations above pull in the
    # shared slot/time-window helpers required by the single integrator.
    single_integrator_numerical.single_integrator_numerical(
        SPACETIME,
        coord_system_numerical,
        interpolation_method=interpolation_method,
        normalized_eom=normalized_eom,
        enable_rkf45_trial_debug=args.enable_rkf45_trial_debug,
        axisymmetric_about_z=axisymmetric_about_z,
        track_synthetic_slice_usage=True,
        fast_light=args.fast_light,
        enable_metric_gradient_tolerances=rhs_uses_metric_derivatives,
    )
    main_single.main_single("single_integrator_numerical")

    # Step 6: Override CodeParameter defaults before parfile generation.
    print(" -> Overriding desired photon CodeParameters before .par generation...")

    adjust_numerical_photon_defaults(args)
    print(
        " -> RKF45 trial/stage debugging: "
        f"{'enabled' if args.enable_rkf45_trial_debug else 'disabled'}"
    )
    print(
        " -> Accepted-step L_z diagnostics: "
        f"{'enabled' if axisymmetric_about_z and args.enable_rkf45_trial_debug else 'disabled'}"
    )
    print(f" -> observer_position: {args.observer_position}")
    print(f" -> observer_look_forward: {args.observer_look_forward}")
    print(f" -> escape_radius: {args.escape_radius}")

    # Step 6.a: Generate C code for parameter handling.
    print(" -> Generating parameter handling code...")
    CPs.write_CodeParameters_h_files(project_dir=project_dir, set_commondata_only=True)
    CPs.register_CFunctions_params_commondata_struct_set_to_default()
    cmdline_input_and_parfiles.generate_default_parfile(
        project_dir=project_dir, project_name=project_name
    )
    parfile_path = Path(project_dir) / f"{project_name}.par"
    parfile_path.write_text(
        f"# Numerical interpolation family = {args.interpolation_family}\n"
        + parfile_path.read_text(encoding="utf-8"),
        encoding="utf-8",
    )
    cmdline_input_and_parfiles.register_CFunction_cmdline_input_and_parfile_parser(
        project_name=project_name,
        cmdline_inputs=[
            "tiles_width",
            "tiles_height",
            "tile_index_width",
            "tile_index_height",
        ],
    )

    # Step 7: Assemble the generated C project.
    print(" -> Assembling C project on disk...")

    # Step 7.a: Map the shared CUDA-style helpers onto OpenMP.
    cpu_macros = geodesic_openmp_defines()

    # Step 7.b: The numerical reader uses the .bin grid metadata for ghost-zone
    # offsets; the finite-difference NGHOSTS below does not set those offsets.
    BHaH_defines_h.output_BHaH_defines_h(
        project_dir=project_dir,
        enable_rfm_precompute=False,
        fin_NGHOSTS_add_one_for_upwinding_or_KO=True,
        supplemental_defines_dict=cpu_macros,
    )

    compiler = "gcc"
    cflags = [
        "-fopenmp",
        "-O3",
        "-fno-omit-frame-pointer",
        "-DDEBUG",
        "-Wno-stringop-truncation",
    ]
    libs = ["-lm"]
    ext = "c"

    print(" -> Generating Makefile")

    # Step 7.c: Select the Makefile optimization profile.
    opt_option = "fast"

    Makefile.output_CFunctions_function_prototypes_and_construct_Makefile(
        project_dir=project_dir,
        project_name=project_name,
        exec_or_library_name=exec_name,
        compiler_opt_option=opt_option,
        addl_CFLAGS=cflags,
        addl_libraries=libs,
        CC=compiler,
        src_code_file_ext=ext,
    )
    # Step 8: Copy the trajectory visualizer and print usage instructions.
    vis_dir = os.path.join(
        os.path.dirname(os.path.abspath(__file__)), "geodesic_visualizations"
    )
    vis_script_src = os.path.join(vis_dir, "visualize_trajectory.py")
    if os.path.exists(vis_script_src):
        shutil.copy(vis_script_src, project_dir)
    else:
        print(
            "Warning: visualize_trajectory.py was not found; the integrator "
            "project was still generated."
        )

    print(f"Finished! Now go into {project_dir}.")
    print(f"    Parameter file can be found at {parfile_path}\n")
    print("    Build and run the photon executable:")
    print("    make")
    print(f"    ./{exec_name} {project_name}.par\n")
    print("    Accepted trajectory samples are written to trajectory.txt.")
    if args.apparent_horizon_bin_path:
        print(f"    Apparent-horizon stopping uses {args.apparent_horizon_bin_path}")
        print(
            "    The latest horizon check is written to "
            "horizon_diagnostics.txt (positive radial gap outside, negative inside)."
        )
    print("    To generate the trajectory plot, install the required Python packages:")
    print("    pip install matplotlib numpy\n")
    print("    To visualize the trajectory, run:")
    print("    python3 visualize_trajectory.py --particle_type Photon\n")
