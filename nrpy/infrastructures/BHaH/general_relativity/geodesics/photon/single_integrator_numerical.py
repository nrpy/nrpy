"""
Generate a standalone CPU project for one photon in a numerical spacetime.

The generated C executable follows the numerical batch integrator's numerical
interpolation, time-window management, initial-condition geometry, and RKF45
control logic, but removes batching, double buffering, device memory, streams,
and blueprint output. It writes one trajectory row after every accepted RKF45
step, including a signed normalization diagnostic. Optional RKF45 debugging
writes trial-level and stage-level records from this single-photon host loop.
Optional terminal and nonterminal planes save accepted crossing steps. After
evolution, fixed-anchor RKF45 trials and Brent refinement write crossing times,
local plane coordinates, and nine refined state components to
``plane_crossings.txt``.

Optional fast-light generation samples geometry at ``t_start`` throughout
propagation and diagnostics while photon coordinate time continues advancing.
An optional ``apparent_horizon_bin_path`` checks accepted photon positions against
saved apparent horizons and writes one ``horizon_diagnostics.txt`` row.

Each attempted RKF45 step excludes spatial nodes whose stored spatial-metric
norm exceeds the configured neighboring-median factor on any selected time
slice. The mask is fixed through the stages and accepted-state checks. The
final normalization check rebuilds the accepted mask from its retained centers,
inspection plane, and original sampling time. Trial and stage debugging append
the mask flag, exclusion count, inspection plane, and locked spatial centers.

Author: Dalton J. Moone
        daltonmoone **at** gmail **dot** com
"""

# pylint: disable=too-many-lines

import nrpy.c_function as cfc
from nrpy.infrastructures.BHaH import BHaH_defines_h
from nrpy.infrastructures.BHaH.general_relativity.geodesics.geodesic_codegen import (
    register_geodesic_escape_radius,
)
from nrpy.infrastructures.BHaH.general_relativity.geodesics.interpolation.time_window_manager_numerical import (
    register_numerical_photon_parameters,
)
from nrpy.infrastructures.BHaH.general_relativity.geodesics.photon import (
    find_plane_crossings_brent,
    handle_non_terminal_plane_intersection,
    handle_terminal_plane_intersection,
)
from nrpy.infrastructures.BHaH.general_relativity.geodesics.photon.find_plane_crossings_brent import (
    numerical_crossing_mask_selection_code,
)
from nrpy.infrastructures.BHaH.general_relativity.geodesics.photon.rkf45_stage_update import (
    RKF45_STAGE_TIME_FRACTIONS,
)
from nrpy.infrastructures.BHaH.general_relativity.geodesics.photon.set_initial_conditions_kernel import (
    register_photon_batch_structs,
    register_photon_tile_counts,
    set_initial_conditions_kernel,
)


def single_integrator_numerical(  # pylint: disable=invalid-name,too-many-locals
    spacetime_name: str,
    dataset_coord_system: str,
    interpolation_method: str = "g4DD",
    normalized_eom: bool = False,
    enable_rkf45_trial_debug: bool = False,
    axisymmetric_about_z: bool = False,
    track_synthetic_slice_usage: bool = False,
    fast_light: bool = False,
    enable_metric_gradient_tolerances: bool = False,
) -> None:
    """
    Register the standalone numerical-spacetime single-photon C integrator.

    :param spacetime_name: Spacetime identifier used to select photon equations.
    :param dataset_coord_system: Coordinate system used by the numerical dataset.
    :param interpolation_method: Stored numerical geometry components to interpolate.
    :param normalized_eom: Whether to evolve normalized coordinate-time equations.
    :param enable_rkf45_trial_debug: Whether to write one diagnostic row for every
        RKF45 trial to ``rkf45_trials.txt`` and one row for each successfully
        interpolated stage to ``rkf45_stages.txt``. When axial symmetry is enabled, this
        also adds accepted-state $L_z$ values to ``trajectory.txt``.
    :param axisymmetric_about_z: Whether the numerical spacetime has rotational
        symmetry about the Cartesian ``z`` axis, allowing $L_z$ diagnostics.
    :param track_synthetic_slice_usage: Whether to enable reporting the first
        RKF45 request that uses synthetic temporal-stencil nodes outside the
        numerical-spacetime time range. The numerical interpolation function
        must be registered with the same option.
    :param fast_light: Whether to map numerical geometry at ``t_start`` while
        photon time advances. Numerical interpolation and plane refinement
        must be registered with the same sampling option.
    :param enable_metric_gradient_tolerances: Whether to accumulate first metric
        derivatives over each RKF45 attempt and pass their maximum to matching
        finalization code. Requires ``g4DD`` or ``g4DD_d0``. Trial debugging
        appends the derivative maxima, controlling stage and component, and
        finalization's actual tolerance scale and effective tolerances.
    :raises ValueError: If the interpolation method or dataset coordinate system
        is unsupported.

    Terminal candidates must identify the terminal plane explicitly; zero
    initialization selects the nonterminal plane during Brent refinement.

    Doctests:
    >>> import nrpy.params as par
    >>> import os
    >>> import tempfile
    >>> from unittest.mock import patch
    >>> import nrpy.c_function as cfc
    >>> with tempfile.TemporaryDirectory() as cache_dir, patch.dict(os.environ, {"XDG_CACHE_HOME": cache_dir}):
    ...     cfc.CFunction_dict.clear()
    ...     single_integrator_numerical("Numerical", "SinhCylindricalv2n2")
    ...     generated = cfc.CFunction_dict["single_integrator_numerical"].full_function
    >>> minimum_step_modes = [generated]
    >>> "# lambda t x y z p^t p^x p^y p^z L_normal norm" in generated
    True
    >>> "const double trajectory_norm = normalization.C;" in generated
    True
    >>> "fabs(normalization.C)" not in generated
    True
    >>> all(f"plane_candidates.terminal_candidate_{candidate}.plane_type = TERMINAL_PLANE_EVENT;" in generated for candidate in range(1, 4))
    True
    >>> with tempfile.TemporaryDirectory() as cache_dir, patch.dict(os.environ, {"XDG_CACHE_HOME": cache_dir}):
    ...     cfc.CFunction_dict.clear()
    ...     single_integrator_numerical("Numerical", "SinhCylindricalv2n2", normalized_eom=True)
    ...     generated = cfc.CFunction_dict["single_integrator_numerical"].full_function
    >>> minimum_step_modes.append(generated)
    >>> for code in minimum_step_modes:
    ...     source = "".join(code.split())
    ...     accepted_check = source.index("if(*status==ACTIVE&&commondata.rkf45_max_consecutive_min_steps>0&&")
    ...     assert source.rfind("event_detection_manager_kernel(", 0, accepted_check) != -1
    ...     assert source.rfind("accepted_steps++;", 0, accepted_check) != -1
    ...     rejected = source.index("elseif(*status==REJECTED)")
    ...     assert source.index("*status=FAILURE_RKF45_MIN_STEP_LIMIT;", rejected) < source.index("*status=ACTIVE;", rejected)
    >>> ("# lambda t x y z u Pi_1 Pi_2 Pi_3 L_normal norm" in generated and
    ...  "const double trajectory_norm = normalization.C - 1.0;" in generated)
    True
    >>> "fabs(normalization.C - 1.0)" not in generated
    True
    >>> "trial_debug_file" not in generated
    True
    >>> "stage_debug_file" not in generated
    True
    >>> with tempfile.TemporaryDirectory() as cache_dir, patch.dict(os.environ, {"XDG_CACHE_HOME": cache_dir}):
    ...     cfc.CFunction_dict.clear()
    ...     single_integrator_numerical(
    ...         "Numerical", "SinhCylindricalv2n2", enable_rkf45_trial_debug=True
    ...     )
    ...     generated = cfc.CFunction_dict["single_integrator_numerical"].full_function
    >>> "rkf45_trials.txt" in generated
    True
    >>> "trial_debug_file" in generated
    True
    >>> "rkf45_stages.txt" in generated
    True
    >>> "stage_debug_file" in generated
    True
    >>> "commondata.tiles_width = 1;" not in generated
    True
    >>> "commondata.tile_index_width = 0;" not in generated
    True
    >>> par.glb_code_params_dict["tiles_width"].add_to_parfile
    True
    >>> par.glb_code_params_dict["tile_index_width"].add_to_parfile
    True
    >>> "Cart_to_xx_and_nearest_i0i1i2_assume_valid" in generated
    True
    >>> "k_bundle[(stage - 1) * 9 + 5]" in generated
    True
    >>> with tempfile.TemporaryDirectory() as cache_dir, patch.dict(os.environ, {"XDG_CACHE_HOME": cache_dir}):
    ...     cfc.CFunction_dict.clear()
    ...     single_integrator_numerical(
    ...         "Numerical", "SinhCylindricalv2n2", track_synthetic_slice_usage=True
    ...     )
    ...     generated = cfc.CFunction_dict["single_integrator_numerical"].full_function
    >>> "Synthetic temporal-stencil nodes outside the retained slice times:" in generated
    True
    >>> "used_lower_endpoint: %s, photon_request_time: %.15e" in generated
    True
    >>> par.glb_code_params_dict["perform_synthetic_slice_check"].add_to_parfile
    True
    >>> with tempfile.TemporaryDirectory() as cache_dir, patch.dict(os.environ, {"XDG_CACHE_HOME": cache_dir}):
    ...     single_integrator_numerical(
    ...         "Numerical", "SinhCylindricalv2n2", interpolation_method="GammaUDD",
    ...         enable_metric_gradient_tolerances=True
    ...     )
    Traceback (most recent call last):
        ...
    ValueError: Metric-gradient tolerances require g4DD or g4DD_d0.
    """
    if interpolation_method not in ("g4DD", "g4DD_d0", "GammaUDD"):
        raise ValueError(
            "interpolation_method must be one of ('g4DD', 'g4DD_d0', 'GammaUDD'); "
            f"found '{interpolation_method}'."
        )
    if enable_metric_gradient_tolerances and interpolation_method == "GammaUDD":
        raise ValueError("Metric-gradient tolerances require g4DD or g4DD_d0.")
    if dataset_coord_system != "SinhCylindricalv2n2":
        raise ValueError(
            "single_integrator_numerical supports only "
            "dataset_coord_system='SinhCylindricalv2n2'; "
            f"found '{dataset_coord_system}'."
        )
    if not isinstance(enable_rkf45_trial_debug, bool):
        raise ValueError(
            "enable_rkf45_trial_debug must be a bool, got "
            f"{type(enable_rkf45_trial_debug).__name__}."
        )
    if not isinstance(axisymmetric_about_z, bool):
        raise ValueError(
            f"axisymmetric_about_z must be a bool, got {type(axisymmetric_about_z).__name__}."
        )
    if not isinstance(track_synthetic_slice_usage, bool):
        raise ValueError(
            "track_synthetic_slice_usage must be a bool, got "
            f"{type(track_synthetic_slice_usage).__name__}."
        )
    enable_accepted_Lz_diagnostic = enable_rkf45_trial_debug and axisymmetric_about_z
    phi_dim = 1

    # Register the shared batch state definitions and metric-tetrad initializer.
    register_photon_batch_structs()
    handle_terminal_plane_intersection.register_photon_plane_validation()
    find_plane_crossings_brent.register_plane_crossing_candidates()
    find_plane_crossings_brent.register_plane_crossing_root()
    handle_non_terminal_plane_intersection.register_non_terminal_plane_crossing_result()
    handle_terminal_plane_intersection.register_terminal_plane_crossing_result()
    BHaH_defines_h.register_BHaH_defines(
        "single_photon_macros",
        """
    #undef BUNDLE_CAPACITY
    #define BUNDLE_CAPACITY 1
    """,
    )
    set_initial_conditions_kernel(
        normalized_eom=normalized_eom,
        initialize_plane_sides=True,
        tile_indices_add_to_parfile=True,
    )

    # The shared initializer uses the batch tile-sampling rules. Expose the tile
    # counts and active tile indices so one single-ray process can reproduce
    # any batch-camera sample exactly. The defaults remain the center ray of
    # one tile. The shared initializer registers the tile indices.
    register_photon_tile_counts(add_to_parfile=True)

    # Step 1: Register single-photon escape and numerical-dataset parameters.
    register_geodesic_escape_radius()
    register_numerical_photon_parameters(track_synthetic_slice_usage)
    trial_spatial_center_setup = r"""
#if !NUMERICAL_INTERPOLATION_HERMITE
    NumericalSpatialStencilCenter trial_spatial_center;
    const REAL trial_cartesian[3] = {
        (REAL)f_start[1], (REAL)f_start[2], (REAL)f_start[3]};
    REAL trial_native[3] = {0};
    int trial_automatic_center_idx[3];
    int trial_selected_center_idx[3];
    if (time_window_manager_numerical_resolve_spatial_target_and_stencil(
            &numerical_params, trial_cartesian, NULL, trial_native,
            trial_automatic_center_idx, trial_selected_center_idx) !=
        TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS) {
      // Preserve the last accepted state and route this ray through the same
      // per-photon spatial-interpolation failure path as the wrapper.
      *status = FAILURE_SPATIAL_INTERPOLATION;
      trial_spatial_center.i0 = 0;
      trial_spatial_center.i2 = 0;
    } else {
      trial_spatial_center.i0 = trial_selected_center_idx[0];
      trial_spatial_center.i2 = trial_selected_center_idx[2];
    } // END ELSE: RKF45 trial spatial center resolved
"""

    geometry_slot_index = "initial_slot_index" if fast_light else "slot_index"
    terminal_geometry_slot_index = (
        "initial_slot_index"
        if fast_light
        else "slot_get_index(&tsm, accepted_mask_selection_available ? accepted_mask_sampling_time : terminal_coordinate_time)"
    )

    trial_stencil_arguments = (
        "NUMERICAL_LAGRANGE_ARGUMENTS(&trial_spatial_center.i0, &trial_spatial_center.i2, "
        "&trial_temporal_center, spatial_mask, &trial_has_excluded_nodes) "
    )
    observer_stencil_arguments = (
        "NUMERICAL_LAGRANGE_ARGUMENTS(NULL, NULL, NULL, NULL, NULL) "
    )

    # Step 2: Select emitted C expressions for the two state conventions.
    if normalized_eom:
        # Normalized state stores affine parameter in f[0].  Its origin is
        # always lambda=0; coordinate time remains the integration parameter.
        initial_state_time = "0.0"
        initial_integration_value = "commondata.t_start"
        coordinate_time_expression = "*integration_param"
        trajectory_lambda_expression = "f[0]"
        trajectory_time_expression = "*integration_param"
        trajectory_header = "# lambda t x y z u Pi_1 Pi_2 Pi_3 L_normal norm\\n"
        interpolation_stage_arguments = (
            trial_stencil_arguments + "integration_param, h, stage,"
        )
        interpolation_initial_arguments = (
            observer_stencil_arguments + "integration_param, h, 1,"
        )
        rhs_integration_arguments = "integration_param, h,"
        momentum_conversion_call = "photon_momentum_to_normalized_kernel(f, metric, chunk_size, BUNDLE_CAPACITY);"
        normalization_kernel_name = "normalization_constraint_photon_normalized"
        normalization_diagnostic_expression = "normalization.C - 1.0"
    else:
        # Direct state stores coordinate time in f[0].  Affine integration
        # parameter starts at lambda=0.
        initial_state_time = "commondata.t_start"
        initial_integration_value = "0.0"
        coordinate_time_expression = "f[0]"
        trajectory_lambda_expression = "*integration_param"
        trajectory_time_expression = "f[0]"
        trajectory_header = "# lambda t x y z p^t p^x p^y p^z L_normal norm\\n"
        interpolation_stage_arguments = trial_stencil_arguments
        interpolation_initial_arguments = observer_stencil_arguments
        rhs_integration_arguments = ""
        momentum_conversion_call = ""
        normalization_kernel_name = "photon_null_residual_direct"
        normalization_diagnostic_expression = "normalization.C"

    initial_normalization_kernel_name = (
        normalization_kernel_name
        if normalized_eom
        else "normalization_constraint_photon"
    )
    temporal_midpoint = (
        "commondata.t_start"
        if fast_light
        else (
            "*integration_param + 0.5 * (*h)"
            if normalized_eom
            else "f_start[0] + 0.5 * (*h) * f_start[4]"
        )
    )
    trial_spatial_center_setup += r"""
    const uint64_t trial_temporal_center =
        time_window_manager_numerical_nearest_selected_slice_for_time(
            &numerical_window, @MIDPOINT@);
""".replace("@MIDPOINT@", temporal_midpoint)
    mask_sampling_time = "commondata.t_start" if fast_light else "coordinate_time"
    trial_spatial_center_setup += r"""
    bool trial_has_excluded_nodes = false;
    const double trial_mask_sampling_time = @SAMPLING_TIME@;
    const int trial_mask_phi_plane = trial_native[1] < 0.0 ||
        trial_native[1] >= 3.14159265358979323846 - 1.0e-12 ? 0 : 1;
    if (*status == ACTIVE && time_window_manager_numerical_build_spatial_mask(
            &commondata, &numerical_params, &numerical_window,
            &trial_spatial_center, trial_mask_phi_plane, trial_temporal_center,
            trial_mask_sampling_time, spatial_mask, &trial_has_excluded_nodes) !=
        TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS)
      *status = FAILURE_SPATIAL_INTERPOLATION;
""".replace("@SAMPLING_TIME@", mask_sampling_time)
    if enable_rkf45_trial_debug:
        trial_spatial_center_setup += r"""
    int trial_excluded_nodes = 0;
    if (trial_has_excluded_nodes)
      for (size_t node = 0; node < spatial_mask_node_count; ++node)
        trial_excluded_nodes += spatial_mask[node] != 0;
"""
        trial_spatial_center_setup += r"""
#else
    const NumericalSpatialStencilCenter trial_spatial_center = {-1, -1};
    const int trial_has_excluded_nodes = 0, trial_excluded_nodes = 0, trial_mask_phi_plane = -1;
    const uint64_t trial_temporal_center = time_window_manager_numerical_nearest_selected_slice_for_time(
        &numerical_window, @SAMPLING_TIME@);
    NumericalHermiteWeights trial_time_weights;
    uint64_t trial_first_slice = trial_temporal_center;
    const bool trial_time_valid = temporal_hermite_interpolation_weights(
        &numerical_window, commondata.hermite_temporal_degree, @SAMPLING_TIME@,
        &trial_first_slice, &trial_time_weights);
    const double trial_first_time = trial_time_valid ? numerical_window.slice_times[trial_first_slice] : NAN;
    const double trial_last_time = trial_time_valid ? numerical_window.slice_times[
        trial_first_slice + (trial_time_weights.count-1) * numerical_window.time_slice_stride] : NAN;
""".replace("@SAMPLING_TIME@", mask_sampling_time)
    trial_spatial_center_setup += "\n#endif\n"
    temporal_cap_disable = (
        "commondata.numerical_spacetime_temporal_max_delta_t = 0.0;"
        if fast_light
        else ""
    )

    event_state_columns = (
        "lambda x y z u Pi_1 Pi_2 Pi_3 L_normal"
        if normalized_eom
        else "t x y z p^t p^x p^y p^z L_normal"
    )
    event_state_format = " ".join(["%.17e"] * 9)
    non_terminal_event_state_arguments = ", ".join(
        f"non_terminal_result.state[{component}]" for component in range(9)
    )
    terminal_event_state_arguments = ", ".join(
        f"terminal_result.state[{component}]" for component in range(9)
    )

    if enable_accepted_Lz_diagnostic:
        trajectory_header = trajectory_header[:-2] + " L_z\\n"
        axial_angular_momentum_metric_argument = "" if normalized_eom else "metric, "
        initial_Lz_evaluation = f"""
  axial_angular_momentum_t initial_angular_momentum;
  axial_angular_momentum_z(
      f,
      {axial_angular_momentum_metric_argument}&initial_angular_momentum,
      chunk_size, BUNDLE_CAPACITY);
  const double initial_Lz = initial_angular_momentum.Lz;
  if (!isfinite(initial_Lz)) {{
    fprintf(stderr, "ERROR: initial axial angular momentum was not finite.\\n");
    exit_status = EXIT_FAILURE;
    goto cleanup;
  }} // END IF: initial L_z diagnostic was invalid
  printf("Initial axial angular momentum L_z = %.17e\\n", initial_Lz);
"""
        accepted_Lz_evaluation = f"""
      axial_angular_momentum_t accepted_angular_momentum;
      axial_angular_momentum_z(
          f,
          {axial_angular_momentum_metric_argument}&accepted_angular_momentum,
          chunk_size, BUNDLE_CAPACITY);
      const double accepted_Lz = accepted_angular_momentum.Lz;
      if (!isfinite(accepted_Lz)) {{
        fprintf(
            stderr,
            "ERROR: accepted-state axial angular momentum was not finite.\\n");
        exit_status = EXIT_FAILURE;
        goto cleanup;
      }} // END IF: accepted-state L_z diagnostic was invalid
"""
        accepted_Lz_before_interpolation = (
            accepted_Lz_evaluation if normalized_eom else ""
        )
        accepted_Lz_after_interpolation = (
            "" if normalized_eom else accepted_Lz_evaluation
        )
        accepted_Lz_format = " %.17e"
        accepted_Lz_argument = ", accepted_Lz"
        failed_interpolation_Lz_format = " %.17e"
        failed_interpolation_Lz_argument = (
            ", accepted_Lz" if normalized_eom else ", NAN"
        )
    else:
        initial_Lz_evaluation = ""
        accepted_Lz_evaluation = ""
        accepted_Lz_before_interpolation = ""
        accepted_Lz_after_interpolation = ""
        accepted_Lz_format = ""
        accepted_Lz_argument = ""
        failed_interpolation_Lz_format = ""
        failed_interpolation_Lz_argument = ""

    accepted_metric_interpolation_arguments = trial_stencil_arguments + (
        "integration_param, h, 1," if normalized_eom else ""
    )
    terminal_metric_interpolation_arguments = (
        "NUMERICAL_LAGRANGE_ARGUMENTS(accepted_mask_selection_available ? &accepted_spatial_center.i0 : NULL, "
        "accepted_mask_selection_available ? &accepted_spatial_center.i2 : NULL, "
        "accepted_mask_selection_available ? &accepted_temporal_center : NULL, "
        "accepted_mask_selection_available ? spatial_mask : NULL, "
        "accepted_mask_selection_available ? &terminal_has_excluded_nodes : NULL) "
        + ("&terminal_coordinate_time, h, 1," if normalized_eom else "")
    )
    initial_temporal_cap_diagnostic = (
        "next_h_before_temporal_cap = *h;" if enable_rkf45_trial_debug else ""
    )
    next_temporal_cap_diagnostic = (
        "next_h_before_temporal_cap = trial_debug.h_before_temporal_cap;"
        if enable_rkf45_trial_debug
        else ""
    )
    synthetic_slice_usage_declarations = (
        r"""
  const long int single_photon_indices[1] = {0};
  synthetic_slice_usage_t synthetic_slice_usage_by_photon[1] = {
      {false, NAN, false, NAN}};
"""
        if track_synthetic_slice_usage
        else ""
    )
    synthetic_slice_usage_stage_arguments = (
        "single_photon_indices,\n          synthetic_slice_usage_by_photon,"
        if track_synthetic_slice_usage
        else ""
    )
    synthetic_slice_usage_null_arguments = (
        "NULL,\n          NULL," if track_synthetic_slice_usage else ""
    )
    synthetic_slice_usage_report = (
        r"""
  if (commondata.perform_synthetic_slice_check) {
    const synthetic_slice_usage_t *usage =
        &synthetic_slice_usage_by_photon[0];
#if NUMERICAL_INTERPOLATION_HERMITE
    printf("Hermite queries beyond the retained slice times:\n");
#else
    printf("Synthetic temporal-stencil nodes outside the retained slice times:\n");
#endif
    printf(
        "  used_lower_endpoint: %s, photon_request_time: %.15e\n",
        usage->used_lower_endpoint ? "true" : "false",
        usage->lower_request_time);
    printf(
        "  used_upper_endpoint: %s, photon_request_time: %.15e\n",
        usage->used_upper_endpoint ? "true" : "false",
        usage->upper_request_time);
  } // END IF: synthetic temporal-stencil reporting enabled
"""
        if track_synthetic_slice_usage
        else ""
    )
    log_energy_evaluation = (
        "const double log_energy_measure = f[4];"
        if normalized_eom
        else "double log_energy_bundle[1];\n"
        "      normal_observer_log_energy(\n"
        "          f, metric, log_energy_bundle, chunk_size, BUNDLE_CAPACITY, stream_idx);\n"
        "      const double log_energy_measure = log_energy_bundle[0];"
    )

    stage_normalization_diagnostic_expression = (
        normalization_diagnostic_expression.replace(
            "normalization.", "stage_normalization."
        )
    )
    if normalized_eom:
        stage_time_expression = """*integration_param +
          rkf45_stage_time_fractions[stage - 1] * *h"""
    else:
        stage_time_expression = "f_temp[0]"

    gradient_validation = ""
    gradient_trial_setup = ""
    gradient_stage_setup = ""
    gradient_stage_update = ""
    gradient_call_argument = ""
    gradient_before_finalize = ""
    gradient_debug_declarations = ""
    gradient_stage_format = ""
    gradient_stage_arguments = ""
    gradient_trial_header = ""
    gradient_trial_format = ""
    gradient_trial_arguments = ""
    if enable_metric_gradient_tolerances:
        gradient_validation = r"""
  if (!isfinite(commondata.L_sense) || commondata.L_sense < 0.0 ||
      !isfinite(commondata.tol_scale_min) ||
      commondata.tol_scale_min <= 0.0 || commondata.tol_scale_min > 1.0) {
    fprintf(stderr, "ERROR: metric-gradient tolerances require finite L_sense >= 0 and 0 < tol_scale_min <= 1.\n");
    return EXIT_FAILURE;
  } // END IF: invalid runtime tolerance parameters
  const bool metric_gradient_tolerances_active =
      commondata.tol_scale_min < 1.0 && commondata.L_sense > 0.0;
"""
        gradient_trial_setup = "    double trial_gradient_max = NAN;\n"
        gradient_call_argument = "&trial_gradient_max,\n        "
        gradient_stage_update = r"""
      if (metric_gradient_tolerances_active && *status == ACTIVE) {
        double stage_max = 0.0;
        for (int comp = 0; comp < 40; ++comp) {
          const double derivative_abs = fabs(rhs_geometry[comp]);
          if (comp == 0 || derivative_abs > stage_max) {
            stage_max = derivative_abs;
@STAGE_COMPONENT@
          } // END IF: first or larger derivative
        } // END LOOP: maximum absolute Cartesian metric derivative
@STAGE_MAXIMUM@
        if (stage == 1 || stage_max > trial_gradient_max) {
          trial_gradient_max = stage_max;
@TRIAL_COMPONENT@
        } // END IF: first or larger stage maximum
      } // END IF: accumulate valid-stage metric derivatives
"""
        stage_component = ""
        stage_maximum = ""
        trial_component = ""
        if enable_rkf45_trial_debug:
            derivative_names = ", ".join(
                f'"g{mu}{nu}_{direction}"'
                for mu in range(4)
                for nu in range(mu, 4)
                for direction in ("t", "x", "y", "z")
            )
            gradient_debug_declarations = (
                f"  const char *metric_derivative_names[40] = {{{derivative_names}}};\n"
            )
            gradient_trial_setup += (
                "    int trial_gradient_max_stage = -1;\n"
                "    int trial_gradient_max_component = -1;\n"
            )
            gradient_stage_setup = (
                "      double stage_gradient_max = NAN;\n"
                "      int stage_gradient_component = -1;\n"
            )
            stage_component = "            stage_gradient_component = comp;"
            stage_maximum = "        stage_gradient_max = stage_max;"
            trial_component = (
                "          trial_gradient_max_stage = stage;\n"
                "          trial_gradient_max_component = stage_gradient_component;"
            )
            gradient_stage_format = " %.17g %s %.17g"
            gradient_stage_arguments = """,
          stage_gradient_max,
          stage_gradient_component >= 0 ? metric_derivative_names[stage_gradient_component] : "NOT_COMPUTED",
          trial_gradient_max"""
            gradient_trial_header = (
                " trial_gradient_max gradient_max_stage gradient_max_component"
                " q tol_scale atol_effective rtol_effective interpolation_status"
            )
            gradient_trial_format = " %.17g %d %s %.17g %.17g %.17g %.17g %s"
            gradient_before_finalize = "    const termination_type_t interpolation_status_before_finalize = *status;"
            gradient_trial_arguments = """,
        trial_debug.trial_gradient_max,
        isfinite(trial_debug.trial_gradient_max) ? trial_gradient_max_stage : -1,
        isfinite(trial_debug.trial_gradient_max) && trial_gradient_max_component >= 0
            ? metric_derivative_names[trial_gradient_max_component] : "NOT_COMPUTED",
        trial_debug.q,
        trial_debug.tol_scale,
        trial_debug.atol_effective,
        trial_debug.rtol_effective,
        status_names[(int)interpolation_status_before_finalize]"""
        gradient_stage_update = (
            gradient_stage_update.replace("@STAGE_COMPONENT@", stage_component)
            .replace("@STAGE_MAXIMUM@", stage_maximum)
            .replace("@TRIAL_COMPONENT@", trial_component)
        )

    if enable_rkf45_trial_debug:
        trial_component_names = (
            r"""
    "lambda",
    "x",
    "y",
    "z",
    "u",
    "Pi_1",
    "Pi_2",
    "Pi_3",
    "L_normal"
"""
            if normalized_eom
            else r"""
    "t",
    "x",
    "y",
    "z",
    "p^0",
    "p^1",
    "p^2",
    "p^3",
    "L_normal"
"""
        )
        trial_debug_declarations = r"""
  FILE *trial_debug_file = NULL;
  double next_h_before_temporal_cap = NAN;
  rkf45_trial_diagnostic_t trial_debug;
  const char *trial_component_names[] = {
{trial_component_names}
  };
"""
        trial_debug_declarations = trial_debug_declarations.replace(
            "{trial_component_names}", trial_component_names
        )
        if normalized_eom:
            stage_debug_header = """# accepted_step trial_number retry_number stage h_trial t_start stage_time lambda x y z r_stage xx0 xx1 xx2 i0 i1 i2 stencil_i0_low stencil_i0_high stencil_i2_low stencil_i2_high stage_norm_error u Pi_1 Pi_1_derivative
"""
        else:
            stage_debug_header = """# accepted_step trial_number retry_number stage h_trial t_start stage_time t x y z r_stage xx0 xx1 xx2 i0 i1 i2 stencil_i0_low stencil_i0_high stencil_i2_low stencil_i2_high stage_norm_error p^0 p^1 p^1_derivative
"""
        if enable_metric_gradient_tolerances:
            stage_debug_header = (
                stage_debug_header.rstrip("\n")
                + " stage_gradient_max stage_gradient_component trial_gradient_max_so_far\n"
            )
        stage_debug_header = stage_debug_header.rstrip("\n") + (
            " temporal_center_slice temporal_center_time temporal_stencil_first_time"
            " temporal_stencil_last_time temporal_max_delta_t h_trial_before_temporal_cap h_trial_after_temporal_cap spatial_mask_used spatial_mask_excluded_nodes spatial_mask_phi_plane spatial_mask_center_i0 spatial_mask_center_i2\n"
        )
        stage_debug_header_c = (
            stage_debug_header.rstrip("\n").replace("\\", "\\\\").replace('"', '\\"')
            + "\\n"
        )
        stage_debug_declarations = (
            r"""
  // Host-side stage logging preserves the sequential order of every trial.
  FILE *stage_debug_file = NULL;
  const double rkf45_stage_time_fractions[] = @RKF45_STAGE_TIME_FRACTIONS@;
""".replace("@RKF45_STAGE_TIME_FRACTIONS@", RKF45_STAGE_TIME_FRACTIONS)
            if normalized_eom
            else r"""
  // Host-side stage logging preserves the sequential order of every trial.
  FILE *stage_debug_file = NULL;
"""
        )
        stage_debug_open = rf"""
  stage_debug_file = fopen("rkf45_stages.txt", "w");
  if (stage_debug_file == NULL) {{
    fprintf(stderr, "ERROR: could not open rkf45_stages.txt for writing.\n");
    exit_status = EXIT_FAILURE;
    goto cleanup;
  }} // END IF: RKF45 stage diagnostics unavailable
  fprintf(stage_debug_file, "{stage_debug_header_c}");
"""
        stage_debug_record = rf"""
      // A failed interpolation intentionally leaves NaN RK scratch data. Do
      // not treat that expected sentinel as a separate diagnostics failure.
      if (*status != FAILURE_SPATIAL_INTERPOLATION &&
          *status != FAILURE_TEMPORAL_INTERPOLATION) {{
      // Record the interpolated stage before the next RKF45 stage update.
      normalization_constraint_t stage_normalization;
      {normalization_kernel_name}(
          f_temp,
          metric,
          &stage_normalization,
          chunk_size, BUNDLE_CAPACITY,
          stream_idx);
      const double stage_norm_error =
          {stage_normalization_diagnostic_expression};
      if (!isfinite(stage_norm_error)) {{
        fprintf(
            stderr,
            "ERROR: stage %d normalization error was not finite.\n",
            stage);
        exit_status = EXIT_FAILURE;
        goto cleanup;
      }} // END IF: stage normalization error invalid

      const REAL stage_cartesian[3] = {{
          (REAL)f_temp[1], (REAL)f_temp[2], (REAL)f_temp[3]}};
      REAL stage_xx[3];
      int stage_indices[3];
      Cart_to_xx_and_nearest_i0i1i2_assume_valid__rfm__SinhCylindricalv2n2(
          &numerical_params,
          stage_cartesian,
          stage_xx,
          stage_indices);
      const double stage_radius = sqrt(
          f_temp[1] * f_temp[1] +
          f_temp[2] * f_temp[2] +
          f_temp[3] * f_temp[3]);
      const double stage_time = {stage_time_expression};
      const double sample_time = {"commondata.t_start" if fast_light else "stage_time"};
#if NUMERICAL_INTERPOLATION_HERMITE
      uint64_t stage_first_slice;
      NumericalHermiteWeights stage_time_weights;
      const bool stage_time_valid = temporal_hermite_interpolation_weights(
          &numerical_window, commondata.hermite_temporal_degree, sample_time, &stage_first_slice, &stage_time_weights);
      const double sample_first_time = stage_time_valid ? numerical_window.slice_times[stage_first_slice] : NAN;
      const double sample_last_time = stage_time_valid ? numerical_window.slice_times[
          stage_first_slice + (stage_time_weights.count-1) * numerical_window.time_slice_stride] : NAN;
      NumericalHermiteSpatialStencil stage_stencil;
      const bool stage_stencil_valid = spatial_hermite_stencil(
          &numerical_params, stage_cartesian, commondata.hermite_spatial_degree, &stage_stencil);
      const int stage_rho_lower = stage_stencil_valid ? (int)(stage_stencil.first_point % numerical_params.Nxx_plus_2NGHOSTS0) : -1;
      const int stage_z_lower = stage_stencil_valid ? (int)(stage_stencil.first_point / stage_stencil.z_stride) : -1;
      const int stage_rho_upper = stage_stencil_valid ? stage_rho_lower + stage_stencil.rho.count - 1 : -1;
      const int stage_z_upper = stage_stencil_valid ? stage_z_lower + stage_stencil.z.count - 1 : -1;
      const uint64_t stage_time_center = time_window_manager_numerical_nearest_selected_slice_for_time(&numerical_window, sample_time);
#else
      const uint64_t stage_time_center = trial_temporal_center;
      const double first_slice_time = numerical_window.slice_times[0];
      const double final_slice_time = numerical_window.slice_times[
          time_window_manager_numerical_final_selected_slice(&numerical_window)];
      const double sample_first_time = sample_time <= first_slice_time ? first_slice_time :
          sample_time >= final_slice_time ? final_slice_time :
          time_window_manager_numerical_temporal_node_time(
              &numerical_window, trial_temporal_center,
              -commondata.numerical_spacetime_temporal_interp_half_width);
      const double sample_last_time = sample_time <= first_slice_time ? first_slice_time :
          sample_time >= final_slice_time ? final_slice_time :
          time_window_manager_numerical_temporal_node_time(
              &numerical_window, trial_temporal_center,
              commondata.numerical_spacetime_temporal_interp_half_width);
      const int stage_rho_lower = stage_indices[0] - commondata.numerical_spacetime_spatial_interp_half_width;
      const int stage_rho_upper = stage_indices[0] + commondata.numerical_spacetime_spatial_interp_half_width;
      const int stage_z_lower = stage_indices[2] - commondata.numerical_spacetime_spatial_interp_half_width;
      const int stage_z_upper = stage_indices[2] + commondata.numerical_spacetime_spatial_interp_half_width;
#endif
      const double stage_pi1_derivative =
          k_bundle[(stage - 1) * 9 + 5];
      fprintf(
          stage_debug_file,
          "%ld %ld %d %d "
          "%.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g "
          "%d %d %d %d %d %d %d "
          "%.17g %.17g %.17g %.17g{gradient_stage_format} %llu %.17g %.17g %.17g %.17g %.17g %.17g %d %d %d %d %d\n",
          accepted_step_before_trial,
          trial_number,
          retry_number_before,
          stage,
          h_trial,
          t_start,
          stage_time,
          f_temp[0],
          f_temp[1],
          f_temp[2],
          f_temp[3],
          stage_radius,
          (double)stage_xx[0],
          (double)stage_xx[1],
          (double)stage_xx[2],
          stage_indices[0],
          stage_indices[1],
          stage_indices[2],
          stage_rho_lower, stage_rho_upper, stage_z_lower, stage_z_upper,
          stage_norm_error,
          f_temp[4],
          f_temp[5],
          stage_pi1_derivative{gradient_stage_arguments},
          (unsigned long long)stage_time_center,
          numerical_window.slice_times[stage_time_center],
          sample_first_time,
          sample_last_time,
          (double)commondata.numerical_spacetime_temporal_max_delta_t,
          h_trial_before_temporal_cap, h_trial,
          (int)trial_has_excluded_nodes, trial_excluded_nodes,
          trial_mask_phi_plane, trial_spatial_center.i0, trial_spatial_center.i2);
      fflush(stage_debug_file);
      }} // END IF: stage interpolation valid
"""
        trial_debug_open = r"""
  trial_debug_file = fopen("rkf45_trials.txt", "w");
  if (trial_debug_file == NULL) {
    fprintf(stderr, "ERROR: could not open rkf45_trials.txt for writing.\n");
    exit_status = EXIT_FAILURE;
    goto cleanup;
  } // END IF: RKF45 trial diagnostics unavailable
  fprintf(
      trial_debug_file,
      "# accepted_step trial_number retry_number_before retry_number_after "
      "status_name status_value t_start h_trial h_error_controller h_proposed "
      "err_norm limiting_component limiting_component_name "
      "limiting_delta_5_minus_4 limiting_error_absolute limiting_scale "
      "limiting_error_normalized trial_result x_start y_start z_start r_start@GRADIENT_HEADER@ temporal_center_slice temporal_center_time temporal_stencil_first_time temporal_stencil_last_time temporal_max_delta_t h_trial_before_temporal_cap h_trial_after_temporal_cap spatial_mask_used spatial_mask_excluded_nodes spatial_mask_phi_plane spatial_mask_center_i0 spatial_mask_center_i2\n");
""".replace("@GRADIENT_HEADER@", gradient_trial_header)
        if enable_metric_gradient_tolerances:
            trial_debug_open += r"""
  fprintf(trial_debug_file,
      "# L_sense=%.17g tol_scale_min=%.17g atol_base=%.17g rtol_base=%.17g\n",
      commondata.L_sense, commondata.tol_scale_min,
      commondata.rkf45_absolute_error_tolerance, commondata.rkf45_error_tolerance);
"""
        trial_debug_trial_metadata = r"""
    const long int accepted_step_before_trial = accepted_steps;
    const long int trial_number = rkf45_attempts + 1;
    const int retry_number_before = *rejection_retries;
    const double t_start = coordinate_time;
    const double h_trial = *h;
    const double h_trial_before_temporal_cap = next_h_before_temporal_cap;
    const double x_start = f_start[1];
    const double y_start = f_start[2];
    const double z_start = f_start[3];
    const double r_start = sqrt(
        x_start * x_start + y_start * y_start + z_start * z_start);
"""
        trial_debug_call_argument = "&trial_debug,\n        "
        trial_debug_record = r"""
    const int trial_status_value = (int)*status;
    const char *trial_status_name =
        (trial_status_value >= 0 && (size_t)trial_status_value < sizeof(status_names) / sizeof(*status_names))
            ? status_names[trial_status_value]
            : "UNKNOWN_STATUS";
    const int trial_component_value = trial_debug.limiting_component;
    const char *trial_component_name =
        (trial_component_value >= 0 && trial_component_value < 9)
            ? trial_component_names[trial_component_value]
            : "UNKNOWN_COMPONENT";
    const int retry_number_after = *rejection_retries;
    const char *trial_result = "FAILED_OTHER";
    if (*status == ACTIVE) {
      trial_result = "ACCEPTED";
    } else if (*status == REJECTED) {
      trial_result = "REJECTED";
    } else if (*status == FAILURE_RKF45_REJECTION_LIMIT) {
      trial_result = "FAILED_REJECTION_LIMIT";
    } else if (*status == FAILURE_SPATIAL_INTERPOLATION) {
      trial_result = "FAILED_SPATIAL_INTERPOLATION";
    } else if (*status == FAILURE_TEMPORAL_INTERPOLATION) {
      trial_result = "FAILED_TEMPORAL_INTERPOLATION";
    } // END ELSE IF: classify RKF45 trial result
    fprintf(
        trial_debug_file,
        "%ld %ld %d %d %s %d %.17g %.17g %.17g %.17g %.17g %d %s "
        "%.17g %.17g %.17g %.17g %s %.17g %.17g %.17g %.17g@GRADIENT_FORMAT@ %llu %.17g %.17g %.17g %.17g %.17g %.17g %d %d %d %d %d\n",
        accepted_step_before_trial,
        trial_number,
        retry_number_before,
        retry_number_after,
        trial_status_name,
        trial_status_value,
        t_start,
        h_trial,
        trial_debug.h_error_controller,
        *h,
        trial_debug.err_norm,
        trial_component_value,
        trial_component_name,
        trial_debug.limiting_delta_5_minus_4,
        trial_debug.limiting_error_absolute,
        trial_debug.limiting_scale,
        trial_debug.limiting_error_normalized,
        trial_result,
        x_start,
        y_start,
        z_start,
        r_start@GRADIENT_ARGUMENTS@,
          (unsigned long long)trial_temporal_center,
          numerical_window.slice_times[trial_temporal_center],
#if NUMERICAL_INTERPOLATION_HERMITE
          trial_first_time, trial_last_time,
#else
          time_window_manager_numerical_temporal_node_time(
              &numerical_window, trial_temporal_center,
              -commondata.numerical_spacetime_temporal_interp_half_width),
          time_window_manager_numerical_temporal_node_time(
              &numerical_window, trial_temporal_center,
              commondata.numerical_spacetime_temporal_interp_half_width),
#endif
          (double)commondata.numerical_spacetime_temporal_max_delta_t,
          h_trial_before_temporal_cap, h_trial,
          (int)trial_has_excluded_nodes, trial_excluded_nodes,
          trial_mask_phi_plane, trial_spatial_center.i0, trial_spatial_center.i2);
    fflush(trial_debug_file);
""".replace("@GRADIENT_FORMAT@", gradient_trial_format).replace(
            "@GRADIENT_ARGUMENTS@", gradient_trial_arguments
        )
        trial_debug_cleanup = r"""
  if (trial_debug_file != NULL)
    fclose(trial_debug_file);
"""
        stage_debug_cleanup = r"""
  if (stage_debug_file != NULL)
    fclose(stage_debug_file);
"""
    else:
        trial_debug_declarations = ""
        stage_debug_header = ""
        stage_debug_declarations = ""
        stage_debug_open = ""
        stage_debug_record = ""
        stage_debug_cleanup = ""
        trial_debug_open = ""
        trial_debug_trial_metadata = ""
        trial_debug_call_argument = ""
        trial_debug_record = ""
        trial_debug_cleanup = ""

    includes = [
        "BHaH_defines.h",
        "BHaH_function_prototypes.h",
        "<math.h>",
        "<ctype.h>",
        "<limits.h>",
        "<stdbool.h>",
        "<stdint.h>",
        "<stdio.h>",
        "<stdlib.h>",
        "<string.h>",
    ]

    desc = rf"""Integrate one photon through a numerical spacetime on the CPU.

The executable constructs one photon from the observer tetrad and camera sample,
maps numerical geometry by the selected sampling-time slot, and advances the state
with the shared six-stage RKF45 method. A trajectory
row, including signed normalization deviation, is written only after an accepted
step. ``initial_state.txt`` stores the initial event and direct contravariant
momentum at full precision before any normalized-state conversion. If the
numerical spacetime is axisymmetric about the Cartesian ``z`` axis
and RKF45 trial debugging is enabled, the initial $L_z$ is printed and each
accepted-state $L_z$ is appended to that row. When RKF45 trial debugging is
enabled, ``rkf45_trials.txt`` records every trial and ``rkf45_stages.txt``
records successfully interpolated RK stages in execution order. With optional
metric-gradient scaling, stage rows append the derivative maximum, its metric
component and derivative direction, and the running trial maximum. Trial rows
append the final maximum, its stage and component, and finalization's actual
q, tolerance scale, and effective absolute and relative tolerances. Uncomputed
derivatives and unused quantities after interpolation failures are NaN.
When a terminal or nonterminal plane is enabled, accepted steps pass through the
shared event detector. After evolution, fixed-anchor RKF45 steps and Brent
refinement locate each saved crossing. ``plane_crossings.txt`` records selected
crossing states, local coordinates, trial counts, and signed plane distances.
An in-range terminal crossing determines the final photon status.

For normalized equations, the state layout is
``(lambda, x, y, z, u, Pi_1, Pi_2, Pi_3, L_normal)``: ``f[0]`` is lambda and
the RKF45 integration parameter is coordinate time. For non-normalized
equations, the state layout is ``(t, x, y, z, p^t, p^x, p^y, p^z, L_normal)``:
the RKF45 integration parameter is lambda and ``f[0]`` is coordinate time.

@param argc Number of command-line arguments.
@param[in] argv Command-line argument array.
@return EXIT_SUCCESS on success, or EXIT_FAILURE after a setup or integration error.

@note The numerical dataset coordinate system is {dataset_coord_system}.
@note The selected analytic photon equation family is {spacetime_name}.
@note Fixed geometry sampling at t_start is {str(fast_light).lower()}.
"""

    cfunc_type = "int"
    name = "single_integrator_numerical"
    params = "int argc, const char *argv[]"
    horizon_lookup_time = (
        "commondata.t_start" if fast_light else coordinate_time_expression
    )

    body = rf"""
  //==========================================
  // 1. COMMONDATA AND PARAMETER SETUP
  //==========================================
  commondata_struct commondata;
  commondata_struct_set_to_default(&commondata);
  cmdline_input_and_parfile_parser(&commondata, argc, argv);
{gradient_validation}

    if (commondata.rkf45_max_consecutive_min_steps < 0) {{
        fprintf(stderr, "ERROR: rkf45_max_consecutive_min_steps must be nonnegative.\n");
        return 1;
    }} // END IF: invalid minimum-step limit


  if (!validate_photon_event_planes(&commondata, false)) return 1;

  const long int num_rays = 1;
  const long int chunk_size = 1;
  const int stream_idx = 0;
  const long int max_accepted_steps = 200000;
  const long int max_rkf45_attempts = 2000000;

  const char *status_names[] = {{
    "STOP_CONDITION_COORD_RADIUS_EXCEEDED",
    "STOP_CONDITION_TERMINAL_PLANE",
    "STOP_CONDITION_EVOLUTION_MEASURE_EXCEEDED",
    "FAILURE_RKF45_REJECTION_LIMIT",
    "STOP_CONDITION_T_MAX_EXCEEDED",
    "FAILURE_SLOT_MANAGER_ERROR",
    "FAILURE_GENERIC",
    "ACTIVE",
    "REJECTED",
    "FAILURE_SPATIAL_INTERPOLATION",
    "FAILURE_TEMPORAL_INTERPOLATION",
    "FAILURE_RKF45_MIN_STEP_LIMIT",
    "STOP_CONDITION_INSIDE_APPARENT_HORIZON",
  }};

  int exit_status = EXIT_SUCCESS;
  FILE *trajectory_file = NULL;
  FILE *plane_crossings_file = NULL;
{trial_debug_declarations}
{stage_debug_declarations}
{gradient_debug_declarations}
{synthetic_slice_usage_declarations}
  bool slot_manager_initialized = false;
  bool numerical_window_initialized = false;
  apparent_horizon_file_t horizons = {{0}};
  puncture_result_t photon_horizon = {{0, HORIZON_OUTSIDE, NAN, NAN}};

#if !NUMERICAL_INTERPOLATION_HERMITE
  unsigned char *spatial_mask = NULL;
  NumericalSpatialStencilCenter accepted_spatial_center = {{0, 0}};
  uint64_t accepted_temporal_center = 0ULL;
  int accepted_mask_phi_plane = 0;
  double accepted_mask_sampling_time = commondata.t_start;
  bool accepted_mask_selection_available = false;
#endif
  double *f = NULL;
  double *f_start = NULL;
  double *f_temp = NULL;
  double *metric = NULL;
  double observer_metric[10];
  double observer_tetrad[4][4];
  double *rhs_geometry = NULL;
  double *k_bundle = NULL;
  double *integration_param = NULL;
  double *h = NULL;
  int *rejection_retries = NULL;
  int *consecutive_min_steps = NULL;
  termination_type_t *status = NULL;
  PhotonStateSoA initial_photon = {{0}};
  bool on_positive_side_of_non_terminal_plane_prev = false;
  bool on_positive_side_of_terminal_plane_prev = false;
  photon_plane_crossing_candidates_t plane_candidates = {{0}};
  plane_candidates.non_terminal_candidate.plane_type = NON_TERMINAL_PLANE_EVENT;
  plane_candidates.terminal_candidate_1.plane_type = TERMINAL_PLANE_EVENT;
  plane_candidates.terminal_candidate_2.plane_type = TERMINAL_PLANE_EVENT;
  plane_candidates.terminal_candidate_3.plane_type = TERMINAL_PLANE_EVENT;
  non_terminal_plane_crossing_result_t non_terminal_result = {{0}};
  terminal_plane_crossing_result_t terminal_result = {{0}};
  const long int event_chunk_index[1] = {{0}};
  const bool event_planes_enabled =
      commondata.non_terminal_plane_enabled || commondata.terminal_plane_enabled;

  //==========================================
  // 2. SINGLE-RAY CPU MEMORY
  //==========================================
  BHAH_MALLOC(f, sizeof(double) * 9);
  BHAH_MALLOC(f_start, sizeof(double) * 9);
  BHAH_MALLOC(f_temp, sizeof(double) * 9);
  BHAH_MALLOC(metric, sizeof(double) * 10);
  BHAH_MALLOC(rhs_geometry, sizeof(double) * 40);
  BHAH_MALLOC(k_bundle, sizeof(double) * 6 * 9);
  BHAH_MALLOC(integration_param, sizeof(double));
  BHAH_MALLOC(h, sizeof(double));
  BHAH_MALLOC(rejection_retries, sizeof(int));
  BHAH_MALLOC(consecutive_min_steps, sizeof(int));
  BHAH_MALLOC(status, sizeof(termination_type_t));

  if (f == NULL || f_start == NULL || f_temp == NULL || metric == NULL ||
      rhs_geometry == NULL || k_bundle == NULL || integration_param == NULL ||
      h == NULL || rejection_retries == NULL || consecutive_min_steps == NULL || status == NULL) {{
    fprintf(stderr, "ERROR: failed to allocate single-photon CPU buffers.\n");
    exit_status = EXIT_FAILURE;
    goto cleanup;
  }} // END IF: single-photon CPU allocation failed

  //==========================================
  // 3. TIME-SLOT AND NUMERICAL-WINDOW SETUP
  //==========================================
  TimeSlotManager tsm;
  const double slot_manager_t_max = commondata.t_start + 1.0e-5;
  slot_manager_init(
      &tsm,
      commondata.slot_manager_t_min,
      slot_manager_t_max,
      commondata.slot_manager_delta_t,
      num_rays);
  slot_manager_initialized = true;

  if (tsm.photon_next_ptrs == NULL || tsm.slot_heads == NULL ||
      tsm.slot_counts == NULL) {{
    fprintf(stderr, "ERROR: failed to allocate TimeSlotManager storage.\n");
    exit_status = EXIT_FAILURE;
    goto cleanup;
  }} // END IF: TimeSlotManager allocation failed

  NumericalTimeWindowManager numerical_window;
  time_window_manager_numerical_set_inert(&numerical_window);

  commondata_struct commondata_for_params_defaults = commondata;
  griddata_struct dummy_griddata[MAXNUMGRIDS];
  params_struct_set_to_default(&commondata_for_params_defaults, dummy_griddata);
  params_struct numerical_params = dummy_griddata[0].params;

  if (commondata.numerical_spacetime_bin_path[0] == '\0') {{
    fprintf(
        stderr,
        "ERROR: numerical_spacetime_bin_path is empty. Set it in the generated "
        "parameter file.\n");
    exit_status = EXIT_FAILURE;
    goto cleanup;
  }} // END IF: numerical_spacetime_bin_path was empty

  if (time_window_manager_numerical_init(
          &numerical_window,
          commondata.numerical_spacetime_bin_path,
          &commondata,
          NUMERICAL_LAGRANGE_ARGUMENTS(commondata.numerical_spacetime_temporal_interp_half_width)
          &numerical_params) != TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS) {{
    fprintf(
        stderr,
        "ERROR: failed to initialize the numerical time-window manager from '%s'.\n",
        commondata.numerical_spacetime_bin_path);
    exit_status = EXIT_FAILURE;
    goto cleanup;
  }} // END IF: numerical time-window manager initialization failed
  numerical_window_initialized = true;
  if (apparent_horizons_open(&horizons, &numerical_window, commondata.apparent_horizon_bin_path)) {{
    fprintf(stderr, "ERROR: cannot read synchronized apparent horizons from %s.\n",
            commondata.apparent_horizon_bin_path);
    exit_status = EXIT_FAILURE;
    goto cleanup;
  }} // END IF: invalid apparent horizon file
  {temporal_cap_disable}
  printf("Numerical spacetime first stored slice time: %.15e\n",
         (double)commondata.t_numerical_initial);

  const REAL observer_position[3] = {{
      (REAL)commondata.observer_x,
      (REAL)commondata.observer_y,
      (REAL)commondata.observer_z}};
  if (time_window_manager_numerical_validate_startup_domain(
          &numerical_window,
          &commondata,
          &numerical_params,
          observer_position,
          "observer_x, observer_y, and observer_z") !=
      TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS) {{
    fprintf(stderr,
            "ERROR: numerical observer/r_escape startup stencil validation failed.\n");
    exit_status = EXIT_FAILURE;
    goto cleanup;
  }} // END IF: startup domain validation failed

  if (numerical_params.Nxx{phi_dim} != 2) {{
    fprintf(
        stderr,
        "ERROR: numerical spatial interpolation expects exactly two stored phi "
        "planes in native dimension {phi_dim}; got Nxx{phi_dim}=%d.\n",
        numerical_params.Nxx{phi_dim});
    exit_status = EXIT_FAILURE;
    goto cleanup;
  }} // END IF: dataset lacked two phi planes

  NumericalSpatialContext spatial_context;
  spatial_context.stored_phi_samples[0] =
      numerical_params.xxmin{phi_dim} + 0.5 * numerical_params.dxx{phi_dim};
  spatial_context.stored_phi_samples[1] =
      numerical_params.xxmin{phi_dim} + 1.5 * numerical_params.dxx{phi_dim};

  //==========================================
  // 4. OBSERVER-TETRAD INITIAL CONDITIONS
  //==========================================
  // Reuse the batch initializer's observer parameters. The single-ray
  // command-line momentum is the observer look-forward direction seed, while q
  // sets the initial observer-frame energy to one.
  // Single-ray execution is the one-sample-per-tile specialization of the
  // shared angular sample mapping. Runtime tile counts and indices permit
  // exact reproduction of any batch-camera pixel; their defaults select the
  // center ray of a one-tile camera.
  commondata.scan_density = 1;
  // The temporary state supplies the observer event to one metric
  // interpolation. The shared initializer overwrites f and h with the
  // validated complete direct tetrad ray.
  f[0] = {initial_state_time};
  f[1] = commondata.observer_x;
  f[2] = commondata.observer_y;
  f[3] = commondata.observer_z;
  for (int component = 4; component < 9; ++component) {{
    f[component] = 0.0;
  }} // END LOOP: for component over temporary momentum

  *integration_param = {initial_integration_value};
  *h = commondata.initial_h;

  for (int component = 0; component < 9; ++component) {{
    if (!isfinite(f[component])) {{
      fprintf(stderr, "ERROR: initial photon state was not finite.\n");
      exit_status = EXIT_FAILURE;
      goto cleanup;
    }} // END IF: one initial photon state component
  }} // END LOOP: for component over initial photon
  // The temporary observer state intentionally has zero momentum. The shared
  // tetrad initializer supplies and validates the complete momentum after the
  // one observer-metric interpolation below.
  if (!isfinite(*h) || *h == 0.0) {{
    fprintf(stderr, "ERROR: initial_h must be finite and nonzero.\n");
    exit_status = EXIT_FAILURE;
    goto cleanup;
  }} // END IF: initial integration step was invalid

  int mapped_slot_index = -1;
  const int initial_slot_index = slot_get_index(&tsm, commondata.t_start);
  if (initial_slot_index < 0) {{
    fprintf(
        stderr,
        "ERROR: t_start=%e is outside the configured TimeSlotManager range.\n",
        (double)commondata.t_start);
    exit_status = EXIT_FAILURE;
    goto cleanup;
  }} // END IF: initial coordinate time outside bounds

  if (time_window_manager_numerical_mmap_for_slot(
          &numerical_window, &tsm, initial_slot_index) !=
      TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS) {{
    fprintf(
        stderr,
        "ERROR: failed to map the initial numerical time window for slot %d.\n",
        initial_slot_index);
    exit_status = EXIT_FAILURE;
    goto cleanup;
  }} // END IF: initial numerical time-window mapping failed
  mapped_slot_index = initial_slot_index;

#if !NUMERICAL_INTERPOLATION_HERMITE
  const size_t spatial_mask_width =
      2 * (size_t)commondata.numerical_spacetime_spatial_interp_half_width + 1;
  const size_t spatial_mask_node_count = spatial_mask_width * spatial_mask_width;
  BHAH_MALLOC(spatial_mask, sizeof(unsigned char) * spatial_mask_node_count);
  if (spatial_mask == NULL) {{
    fprintf(stderr, "ERROR: failed to allocate the single-photon spatial mask.\n");
    exit_status = EXIT_FAILURE;
    goto cleanup;
  }} // END IF: spatial mask allocation failed
#endif

  // Observer interpolation uses a temporary status because failure here means
  // no photon can be initialized; it is therefore a project-level error.
  termination_type_t observer_interpolation_status = ACTIVE;
  NUMERICAL_INTERPOLATOR(
      &commondata,
      &numerical_params,
      &spatial_context,
      &numerical_window,
      f,
      &observer_interpolation_status,
      {interpolation_initial_arguments}
      {synthetic_slice_usage_null_arguments}
      metric,
      NULL,
      chunk_size,
      BUNDLE_CAPACITY);

  if (observer_interpolation_status == FAILURE_SPATIAL_INTERPOLATION ||
      observer_interpolation_status == FAILURE_TEMPORAL_INTERPOLATION) {{
    fprintf(
        stderr,
        "ERROR: observer metric interpolation failed with status %d.\n",
        (int)observer_interpolation_status);
    exit_status = EXIT_FAILURE;
    goto cleanup;
  }} // END IF: observer metric interpolation failed

  // Preserve the one interpolated observer metric while the shared initializer
  // constructs and validates the observer tetrad.
  for (int component = 0; component < 10; ++component) {{
    observer_metric[component] = metric[component];
  }} // END LOOP: for component over observer metric

  initial_photon.f = f;
  initial_photon.h = h;
  initial_photon.integration_param = integration_param;
  initial_photon.on_positive_side_of_non_terminal_plane_prev =
      &on_positive_side_of_non_terminal_plane_prev;
  initial_photon.on_positive_side_of_terminal_plane_prev =
      &on_positive_side_of_terminal_plane_prev;
  set_initial_conditions_kernel(
      &commondata, num_rays, 1, &initial_photon, observer_metric, observer_tetrad);
  // Retain the direct tangent before normalized-EOM conversion. It defines
  // the inertial straight-line reference for an analytic spacetime.
  const double initial_direct_momentum[4] = {{f[4], f[5], f[6], f[7]}};
  {momentum_conversion_call}

  normalization_constraint_t initial_normalization;
  {initial_normalization_kernel_name}(
      f, metric, &initial_normalization, chunk_size, BUNDLE_CAPACITY, stream_idx);
  const double initial_constraint_error =
      fabs(initial_normalization.C - {"1.0" if normalized_eom else "0.0"});
  if (!isfinite(initial_constraint_error) ||
      initial_constraint_error > 1.0e-9) {{
    fprintf(
        stderr,
        "ERROR: initial tetrad-ray constraint residual=%e exceeds tolerance.\n",
        initial_constraint_error);
    exit_status = EXIT_FAILURE;
    goto cleanup;
  }} // END IF: initial tetrad-ray constraint invalid

  for (int component = 0; component < 9; ++component) {{
    if (!isfinite(f[component])) {{
      fprintf(
          stderr,
          "ERROR: initial constrained state component %d was not finite.\n",
          component);
      exit_status = EXIT_FAILURE;
      goto cleanup;
    }} // END IF: one initial constrained state component
  }} // END LOOP: for component over initial state
{initial_Lz_evaluation}

  *rejection_retries = 0;
  *consecutive_min_steps = 0;
  *status = ACTIVE;
  {initial_temporal_cap_diagnostic}
  *h = rkf45_cap_numerical_step(
      &commondata, *h, initial_direct_momentum[0], status);
  if (*status != ACTIVE) {{
    fprintf(stderr, "ERROR: initial step conflicts with numerical step limits.\n");
    exit_status = EXIT_FAILURE;
    goto cleanup;
  }} // END IF: initial numerical step limits incompatible

  if (horizons.bytes != NULL) {{
    const double point[3] = {{f[1], f[2], f[3]}};
    photon_horizon = apparent_horizons_classify(&horizons, &numerical_window, commondata.t_start, point);
    if (photon_horizon.horizon_status == HORIZON_INSIDE)
      *status = STOP_CONDITION_INSIDE_APPARENT_HORIZON;
  }} // END IF: evaluate the observer position

  printf("Initial State:\n");
  printf("  Pos (%.4f, %.4f, %.4f)\n", f[1], f[2], f[3]);
  printf(
      "  Energy/momentum state (f[4], f[5], f[6], f[7]) = "
      "(%.4f, %.4f, %.4f, %.4f)\n",
      f[4],
      f[5],
      f[6],
      f[7]);
  printf("  Integration parameter = %.15e\n", {trajectory_lambda_expression});
  printf("  Coordinate time = %.15e\n", {trajectory_time_expression});

  trajectory_file = fopen("trajectory.txt", "w");
  if (trajectory_file == NULL) {{
    fprintf(stderr, "ERROR: could not open trajectory.txt for writing.\n");
    exit_status = EXIT_FAILURE;
    goto cleanup;
  }} // END IF: trajectory output unavailable
  fprintf(
      trajectory_file,
      "{trajectory_header}");
  FILE *initial_state_file = fopen("initial_state.txt", "w");
  if (initial_state_file == NULL) {{
    fprintf(stderr, "ERROR: could not open initial_state.txt for writing.\n");
    exit_status = EXIT_FAILURE;
    goto cleanup;
  }} // END IF: initial-state output unavailable
  fprintf(initial_state_file, "# t x y z p^t p^x p^y p^z\n");
  fprintf(
      initial_state_file,
      "%.17e %.17e %.17e %.17e %.17e %.17e %.17e %.17e\n",
      (double)commondata.t_start, f[1], f[2], f[3],
      initial_direct_momentum[0], initial_direct_momentum[1],
      initial_direct_momentum[2], initial_direct_momentum[3]);
  if (fclose(initial_state_file) != 0) {{
    fprintf(stderr, "ERROR: failed to close initial_state.txt.\n");
    exit_status = EXIT_FAILURE;
    goto cleanup;
  }} // END IF: initial-state output failed
{trial_debug_open}
{stage_debug_open}

  printf("Starting CPU numerical single-photon integration.\n");
  printf("  spacetime equations: {spacetime_name}\n");
  printf("  dataset coordinates: {dataset_coord_system}\n");
  printf("  normalized_eom: %s\n", {str(normalized_eom).lower()} ? "true" : "false");
  printf("  numerical data: %s\n", commondata.numerical_spacetime_bin_path);

  //==========================================
  // 5. SINGLE-PHOTON RKF45 LOOP
  //==========================================
  long int accepted_steps = 0;
  long int rkf45_attempts = 0;

  while (*status == ACTIVE && accepted_steps < max_accepted_steps &&
         rkf45_attempts < max_rkf45_attempts) {{
    const double coordinate_time = {coordinate_time_expression};
    const int slot_index = slot_get_index(&tsm, coordinate_time);
    if (slot_index < 0) {{
      *status = STOP_CONDITION_T_MAX_EXCEEDED;
      printf(
          "Coordinate time %.15e left the configured numerical slot range.\n",
          coordinate_time);
      break;
    }} // END IF: current time left data window

    if ({geometry_slot_index} != mapped_slot_index) {{
      if (time_window_manager_numerical_mmap_for_slot(
              &numerical_window, &tsm, {geometry_slot_index}) !=
          TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS) {{
        fprintf(
            stderr,
            "ERROR: failed to map numerical time window for slot %d at t=%e.\n",
            {geometry_slot_index},
            coordinate_time);
        exit_status = EXIT_FAILURE;
        goto cleanup;
      }} // END IF: numerical time-window mapping failed
      mapped_slot_index = {geometry_slot_index};
    }} // END IF: geometry mapping slot changed

    const double integration_param_before_step = *integration_param;
    memcpy(f_start, f, sizeof(double) * 9);
    memcpy(f_temp, f, sizeof(double) * 9);
{gradient_trial_setup}
{trial_debug_trial_metadata}
{trial_spatial_center_setup}

    for (int stage = 1; stage <= 6; ++stage) {{
{gradient_stage_setup}
      NUMERICAL_INTERPOLATOR(
          &commondata,
          &numerical_params,
          &spatial_context,
          &numerical_window,
          f_temp,
          status,
          {interpolation_stage_arguments}
          {synthetic_slice_usage_stage_arguments}
          metric,
          rhs_geometry,
          chunk_size,
          BUNDLE_CAPACITY);

{gradient_stage_update}
      calculate_ode_rhs_kernel(
          f_temp,
          metric,
          rhs_geometry,
          {rhs_integration_arguments}
          k_bundle,
          stage,
          chunk_size, BUNDLE_CAPACITY,
          stream_idx);
{stage_debug_record}
      if (stage < 6) {{
        rkf45_stage_update(
            f_start,
            k_bundle,
            h,
            stage,
            chunk_size,
            f_temp, BUNDLE_CAPACITY,
            stream_idx);
      }} // END IF: skip stage-6 intermediate state update
    }} // END LOOP: for stage over RKF45 stages

{gradient_before_finalize}
    rkf45_finalize_and_control(
        &commondata,
        f,
        f_start,
        k_bundle,
        h,
        status,
        integration_param,
        rejection_retries,
        consecutive_min_steps,
        {trial_debug_call_argument}{gradient_call_argument}chunk_size, BUNDLE_CAPACITY,
        stream_idx);
    rkf45_attempts++;
{trial_debug_record}
{next_temporal_cap_diagnostic}

    if (*status == ACTIVE) {{
      for (int component = 0; component < 9; ++component) {{
        if (!isfinite(f[component])) {{
          fprintf(
              stderr,
              "ERROR: accepted state component %d was not finite after attempt %ld.\n",
              component,
              rkf45_attempts);
          exit_status = EXIT_FAILURE;
          goto cleanup;
        }} // END IF: accepted state component invalid
      }} // END LOOP: for component over accepted state

{accepted_Lz_before_interpolation}
#if !NUMERICAL_INTERPOLATION_HERMITE
      accepted_spatial_center = trial_spatial_center;
      accepted_temporal_center = trial_temporal_center;
      accepted_mask_phi_plane = trial_mask_phi_plane;
      accepted_mask_sampling_time = trial_mask_sampling_time;
      accepted_mask_selection_available = true;
#endif
      NUMERICAL_INTERPOLATOR(
          &commondata,
          &numerical_params,
          &spatial_context,
          &numerical_window,
          f,
          status,
          {accepted_metric_interpolation_arguments}
          {synthetic_slice_usage_null_arguments}
          metric,
          NULL,
          chunk_size,
          BUNDLE_CAPACITY);

      if (*status == FAILURE_SPATIAL_INTERPOLATION ||
          *status == FAILURE_TEMPORAL_INTERPOLATION) {{
        // RKF45 already accepted and committed this state. Preserve it in the
        // trajectory even though its normalization diagnostic is unavailable.
        fprintf(
            trajectory_file,
            "%.15e %.15e %.15e %.15e %.15e %.15e %.15e %.15e %.15e %.15e %.15e{failed_interpolation_Lz_format}\n",
            {trajectory_lambda_expression},
            {trajectory_time_expression},
            f[1],
            f[2],
            f[3],
            f[4],
            f[5],
            f[6],
            f[7],
            f[8],
            NAN{failed_interpolation_Lz_argument});
        fflush(trajectory_file);
        accepted_steps++;
        printf(
            "Accepted-state interpolation failed with status %d; "
            "preserving the accepted state.\n",
            (int)*status);
        break;
      }} // END IF: accepted-state interpolation failed

{accepted_Lz_after_interpolation}
      {log_energy_evaluation}
      if (!isfinite(log_energy_measure)) {{
        fprintf(stderr, "ERROR: accepted-state log-energy measure was not finite.\n");
        exit_status = EXIT_FAILURE;
        goto cleanup;
      }} // END IF: accepted-state log-energy measure invalid

      event_detection_manager_kernel(
          &commondata, f, f_start, &log_energy_measure,
          &integration_param_before_step, integration_param, status,
          &on_positive_side_of_non_terminal_plane_prev,
          &on_positive_side_of_terminal_plane_prev, &plane_candidates,
          event_chunk_index, chunk_size, BUNDLE_CAPACITY, stream_idx,
          &horizons, &numerical_window, &photon_horizon, {str(fast_light).lower()});

      normalization_constraint_t normalization;
      {normalization_kernel_name}(
          f, metric, &normalization, chunk_size, BUNDLE_CAPACITY, stream_idx);
      const double trajectory_norm = {normalization_diagnostic_expression};
      if (!isfinite(trajectory_norm)) {{
        fprintf(stderr, "ERROR: accepted-state null residual is non-finite.\n");
        exit_status = EXIT_FAILURE;
        goto cleanup;
      }} // END IF: accepted-state norm invalid

      fprintf(
          trajectory_file,
          "%.15e %.15e %.15e %.15e %.15e %.15e %.15e %.15e %.15e %.15e %.15e{accepted_Lz_format}\n",
          {trajectory_lambda_expression},
          {trajectory_time_expression},
          f[1],
          f[2],
          f[3],
          f[4],
          f[5],
          f[6],
          f[7],
          f[8],
          trajectory_norm{accepted_Lz_argument});
      fflush(trajectory_file);
      accepted_steps++;

      if (*status == ACTIVE && *h == 0.0) {{
        *status = FAILURE_GENERIC;
        printf("RKF45 stopped because the numerical time window permits no next step.\n");
        break;
      }} // END IF: next step unavailable

      if (*status == ACTIVE &&
          commondata.rkf45_max_consecutive_min_steps > 0 &&
          *consecutive_min_steps >= commondata.rkf45_max_consecutive_min_steps) {{
        *status = FAILURE_RKF45_MIN_STEP_LIMIT;
      }} // END IF: consecutive minimum-step limit reached

      if (*status != ACTIVE) {{
        if (*status == STOP_CONDITION_COORD_RADIUS_EXCEEDED) {{
          printf("Photon escaped to r > %.15e.\n", (double)commondata.r_escape);
        }} else if (*status == STOP_CONDITION_EVOLUTION_MEASURE_EXCEEDED) {{
          printf(
              "Evolution measure exceeded %.15e.\n",
              commondata.evolution_measure_max);
        }} else if (*status == STOP_CONDITION_T_MAX_EXCEEDED) {{
          printf("Photon reached the numerical time limit.\n");
        }} else if (*status == FAILURE_GENERIC) {{
          fprintf(stderr, "Accepted-state event detection failed.\n");
          exit_status = EXIT_FAILURE;
        }} else if (*status == FAILURE_RKF45_MIN_STEP_LIMIT) {{
          printf("RKF45 reached its consecutive minimum-step limit (%d).\n",
                 *consecutive_min_steps);
        }} // END ELSE IF: accepted-state stop
        break;
      }} // END IF: event manager stopped the photon
    }} else if (*status == REJECTED) {{
      if (commondata.rkf45_max_consecutive_min_steps > 0 &&
          *consecutive_min_steps >= commondata.rkf45_max_consecutive_min_steps) {{
        *status = FAILURE_RKF45_MIN_STEP_LIMIT;
        printf("RKF45 reached its consecutive minimum-step limit (%d).\n",
               *consecutive_min_steps);
        break;
      }} // END IF: consecutive minimum-step limit reached
      *status = ACTIVE;
      continue;
    }} // END ELSE IF: retry rejected RKF45 step
    else if (*status == FAILURE_RKF45_REJECTION_LIMIT) {{
      printf("RKF45 reached its consecutive-rejection limit.\n");
      break;
    }} else if (*status == FAILURE_GENERIC) {{
      printf("RKF45 could not take a retry step within the numerical time window.\n");
      break;
    }} else if (*status == FAILURE_SPATIAL_INTERPOLATION ||
               *status == FAILURE_TEMPORAL_INTERPOLATION) {{
      printf("Interpolation failed with status %d.\n", (int)*status);
      break;
    }} else {{
      fprintf(stderr, "ERROR: unexpected integration status %d.\n", (int)*status);
      exit_status = EXIT_FAILURE;
      goto cleanup;
  }} // END ELSE: unexpected RKF45 finalization status
  }} // END WHILE: evolve photon through accepted steps

  if ((*status == ACTIVE || *status == REJECTED) &&
      accepted_steps >= max_accepted_steps) {{
    *status = FAILURE_GENERIC;
    printf("Integration stopped at the accepted-step safety limit.\n");
  }} else if ((*status == ACTIVE || *status == REJECTED) &&
             rkf45_attempts >= max_rkf45_attempts) {{
    *status = FAILURE_GENERIC;
    printf("Integration stopped at the RKF45-attempt safety limit.\n");
  }} // END ELSE IF: integration reached the RKF45-attempt safety

  if (horizons.bytes != NULL) {{
    const double photon_time = {coordinate_time_expression};
    const double lookup_time = {horizon_lookup_time};
    FILE *horizon_file = fopen("horizon_diagnostics.txt", "w");
    if (horizon_file == NULL) {{
      fprintf(stderr, "ERROR: cannot write horizon_diagnostics.txt.\n");
      exit_status = EXIT_FAILURE;
      goto cleanup;
    }} // END IF: horizon output open failed
    fprintf(horizon_file,
            "# trajectory_stop_status photon_time lookup_time puncture_id horizon_status horizon_time radial_gap\n");
    fprintf(horizon_file, "%d %.17e %.17e %u %u %.17e %.17e\n",
            (int)*status, photon_time, lookup_time,
            (unsigned)photon_horizon.puncture_id, (unsigned)photon_horizon.horizon_status,
            photon_horizon.horizon_time, photon_horizon.radial_gap);
    const int horizon_write_failed = ferror(horizon_file);
    const int horizon_close_failed = fclose(horizon_file);
    if (horizon_write_failed || horizon_close_failed != 0) {{
      fprintf(stderr, "ERROR: cannot finish writing horizon_diagnostics.txt.\n");
      exit_status = EXIT_FAILURE;
      goto cleanup;
    }} // END IF: horizon output write failed
    const char *horizon_names[4] = {{"unclassified", "puncture_1", "puncture_2", "merged_puncture"}};
    const char *horizon_status_names[3] = {{"outside", "inside", "not_checked"}};
    const char *trajectory_stop_name =
        (unsigned)*status < sizeof(status_names)/sizeof(*status_names)
            ? status_names[*status] : "UNKNOWN_STATUS";
    printf("\nFinal accepted-state apparent-horizon diagnostic:\n");
    printf("  Stop: %s (%d); photon t=%.15e; lookup t=%.15e\n",
           trajectory_stop_name, (int)*status, photon_time, lookup_time);
    printf("  Association: %s; horizon: %s; horizon t=%.15e; radial gap=%.15e (coordinate distance)\n",
           horizon_names[photon_horizon.puncture_id], horizon_status_names[photon_horizon.horizon_status],
           photon_horizon.horizon_time, photon_horizon.radial_gap);
    printf("  Wrote one final-state record to horizon_diagnostics.txt.\n");
  }} // END IF: final horizon diagnostic enabled

  if (event_planes_enabled) {{
    printf("Refining recorded plane crossings with Brent's method...\n");
    fflush(stdout);
    find_plane_crossings_brent(
        &commondata, &numerical_params, &spatial_context, &numerical_window,
        slot_manager_t_max, num_rays, &plane_candidates,
        &non_terminal_result, &terminal_result);
    mapped_slot_index = -1;
    printf("Plane crossing refinement complete.\n");
    if (terminal_result.found) {{
      *status = STOP_CONDITION_TERMINAL_PLANE;
    }}

    plane_crossings_file = fopen("plane_crossings.txt", "w");
    if (plane_crossings_file == NULL) {{
      fprintf(stderr, "ERROR: could not open plane_crossings.txt for writing.\n");
      exit_status = EXIT_FAILURE;
    }} else {{
      fprintf(
          plane_crossings_file,
          "# plane_type coordinate_time affine_parameter local_y local_z {event_state_columns} brent_iterations signed_plane_distance\n");
      if (non_terminal_result.found) {{
        fprintf(
            plane_crossings_file,
            "nonterminal %.17e %.17e %.17e %.17e {event_state_format} %d %.17e\n",
            non_terminal_result.coordinate_time,
            non_terminal_result.physical_lambda,
            non_terminal_result.y_local,
            non_terminal_result.z_local,
            {non_terminal_event_state_arguments},
            non_terminal_result.brent_iterations,
            non_terminal_result.plane_distance);
        printf(
            "Nonterminal-plane crossing: t=%.15e, lambda=%.15e, "
            "local=(%.15e, %.15e)\n",
            non_terminal_result.coordinate_time,
            non_terminal_result.physical_lambda,
            non_terminal_result.y_local,
            non_terminal_result.z_local);
      }} // END IF: write nonterminal crossing
      if (terminal_result.found) {{
        fprintf(
            plane_crossings_file,
            "terminal %.17e %.17e %.17e %.17e {event_state_format} %d %.17e\n",
            terminal_result.coordinate_time,
            terminal_result.physical_lambda,
            terminal_result.y_local,
            terminal_result.z_local,
            {terminal_event_state_arguments},
            terminal_result.brent_iterations,
            terminal_result.plane_distance);
        printf(
            "Terminal-plane crossing %d: t=%.15e, lambda=%.15e, "
            "local=(%.15e, %.15e)\n",
            terminal_result.selected_candidate_number,
            terminal_result.coordinate_time,
            terminal_result.physical_lambda,
            terminal_result.y_local,
            terminal_result.z_local);
      }} // END IF: write terminal crossing
      if (fclose(plane_crossings_file) != 0) {{
        fprintf(stderr, "ERROR: failed to close plane_crossings.txt.\n");
        exit_status = EXIT_FAILURE;
      }} // END IF: crossing file close failed
      plane_crossings_file = NULL;
    }} // END ELSE: crossing file opened
  }} // END IF: plane output requested

  const int final_status_index = (int)*status;
  const char *final_status_name =
      (final_status_index >= 0 && (size_t)final_status_index < sizeof(status_names) / sizeof(*status_names))
          ? status_names[final_status_index]
          : "UNKNOWN_STATUS";
  printf(
      "Integration finished after %ld accepted steps and %ld RKF45 attempts.\n",
      accepted_steps,
      rkf45_attempts);
  printf(
      "Final status: %s (%d), lambda=%.15e, t=%.15e\n",
      final_status_name,
      final_status_index,
      terminal_result.found ? terminal_result.physical_lambda : {trajectory_lambda_expression},
      terminal_result.found ? terminal_result.coordinate_time : {trajectory_time_expression});

  //==========================================
  // 6. OPTIONAL TERMINAL NORMALIZATION CHECK
  //==========================================
  if (commondata.perform_normalization_check) {{
    const double *terminal_state = terminal_result.found ? terminal_result.state : f;
    const double terminal_coordinate_time = terminal_result.found
        ? terminal_result.coordinate_time : {coordinate_time_expression};
#if NUMERICAL_INTERPOLATION_HERMITE
    const int terminal_slot_index = {"initial_slot_index" if fast_light else "slot_get_index(&tsm, fmax(terminal_coordinate_time, commondata.slot_manager_t_min))"};
#else
    if (terminal_result.found) {{
      const int candidate_number = terminal_result.selected_candidate_number;
      const photon_plane_crossing_candidate_t *candidate =
          candidate_number == 1 ? &plane_candidates.terminal_candidate_1 :
          candidate_number == 2 ? &plane_candidates.terminal_candidate_2 :
                                  &plane_candidates.terminal_candidate_3;
      const NumericalMaskSelection selection = numerical_crossing_mask_selection(
          &commondata, &numerical_params, &numerical_window, candidate);
      accepted_spatial_center = selection.spatial_center;
      accepted_temporal_center = selection.temporal_center;
      accepted_mask_phi_plane = selection.phi_plane;
      accepted_mask_sampling_time = selection.sampling_time;
      accepted_mask_selection_available = true;
    }} // END IF: use crossing stencil
    const int terminal_slot_index = {terminal_geometry_slot_index};
#endif
    if (terminal_slot_index < 0) {{
      printf(
          "Terminal normalization skipped: t=%.15e is outside the numerical "
          "slot range.\n",
          terminal_coordinate_time);
    }} // END IF: terminal slot unavailable
    else {{
      bool terminal_normalization_ready = true;
      if (terminal_slot_index != mapped_slot_index) {{
        if (time_window_manager_numerical_mmap_for_slot(
                &numerical_window, &tsm, terminal_slot_index) !=
            TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS) {{
          printf(
              "Terminal normalization skipped: failed to map its numerical "
              "time window.\n");
          terminal_normalization_ready = false;
        }} else {{
          mapped_slot_index = terminal_slot_index;
        }} // END ELSE: terminal normalization time window mapped
      }} // END IF: terminal state changed slot

      if (terminal_normalization_ready) {{
#if !NUMERICAL_INTERPOLATION_HERMITE
        bool terminal_has_excluded_nodes = false;
        if (accepted_mask_selection_available &&
            time_window_manager_numerical_build_spatial_mask(
                &commondata, &numerical_params, &numerical_window,
                &accepted_spatial_center, accepted_mask_phi_plane,
                accepted_temporal_center, accepted_mask_sampling_time,
                spatial_mask, &terminal_has_excluded_nodes) !=
            TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS) {{
          printf("Terminal normalization skipped: cannot reconstruct the accepted spatial mask.\n");
          terminal_normalization_ready = false;
        }} // END IF: accepted mask reconstruction failed
#endif
        if (terminal_normalization_ready) {{
        // A separate status prevents this optional diagnostic from replacing
        // the physical termination status established by the evolution.
        termination_type_t terminal_interpolation_status = ACTIVE;
        NUMERICAL_INTERPOLATOR(
            &commondata,
            &numerical_params,
            &spatial_context,
            &numerical_window,
            terminal_state,
            &terminal_interpolation_status,
            {terminal_metric_interpolation_arguments}
            {synthetic_slice_usage_null_arguments}
            metric,
            NULL,
            chunk_size,
            BUNDLE_CAPACITY);

        if (terminal_interpolation_status == FAILURE_SPATIAL_INTERPOLATION ||
            terminal_interpolation_status == FAILURE_TEMPORAL_INTERPOLATION) {{
          printf(
              "Terminal normalization skipped: interpolation failed with "
              "status %d.\n",
              (int)terminal_interpolation_status);
        }} // END IF: terminal metric interpolation failed
        else {{
          normalization_constraint_t normalization;
          {normalization_kernel_name}(
              terminal_state, metric, &normalization, chunk_size, BUNDLE_CAPACITY, stream_idx);
          const double normalization_deviation =
              {normalization_diagnostic_expression};
          if (!isfinite(normalization_deviation)) {{
            printf(
                "Terminal normalization skipped: deviation was not finite.\n");
          }} // END IF: deviation nonfinite
          else {{
            printf(
              "Trajectory-stop signed dimensionless null residual: %.15e\n",
                normalization_deviation);
          }} // END ELSE: terminal normalization deviation is finite
        }} // END ELSE: terminal normalization interpolation succeeded
        }} // END IF: accepted spatial mask available
      }} // END IF: terminal normalization window available
    }} // END ELSE: terminal state inside window
  }} // END IF: terminal normalization diagnostics were requested

  cleanup:
  apparent_horizons_close(&horizons);
{synthetic_slice_usage_report}
{trial_debug_cleanup}
{stage_debug_cleanup}
  if (trajectory_file != NULL)
    fclose(trajectory_file);
  if (plane_crossings_file != NULL)
    fclose(plane_crossings_file);
  if (numerical_window_initialized)
    time_window_manager_numerical_free(&numerical_window);
  if (slot_manager_initialized)
    slot_manager_free(&tsm);

  BHAH_FREE(f);
#if !NUMERICAL_INTERPOLATION_HERMITE
  BHAH_FREE(spatial_mask);
#endif
  BHAH_FREE(f_start);
  BHAH_FREE(f_temp);
  BHAH_FREE(metric);
  BHAH_FREE(rhs_geometry);
  BHAH_FREE(k_bundle);
  BHAH_FREE(integration_param);
  BHAH_FREE(h);
  BHAH_FREE(rejection_retries);
  BHAH_FREE(consecutive_min_steps);
  BHAH_FREE(status);

  return exit_status;
"""

    cfc.register_CFunction(
        includes=includes,
        desc=desc,
        cfunc_type=cfunc_type,
        name=name,
        params=params,
        prefunc=numerical_crossing_mask_selection_code(normalized_eom, fast_light),
        body=body,
    )


if __name__ == "__main__":
    import doctest
    import sys

    results = doctest.testmod()
    if results.failed:
        print(f"Doctest failed: {results.failed} of {results.attempted} test(s)")
        sys.exit(1)
