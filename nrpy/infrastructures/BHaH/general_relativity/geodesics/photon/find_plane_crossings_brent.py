"""
Register saved crossing steps and fixed-anchor RKF45 Brent refinement.

Author: Dalton J. Moone
        daltonmoone **at** gmail **dot** com
"""

import nrpy.c_function as cfc
import nrpy.infrastructures.BHaH.BHaH_defines_h as Bdefines_h
import nrpy.params as par
from nrpy.infrastructures.BHaH.general_relativity.geodesics.photon.rkf45_stage_update import (
    RKF45_STAGE_TIME_FRACTIONS,
)


def register_plane_crossing_candidates() -> None:
    """Register one nonterminal and three terminal candidates per photon."""
    if "photon_plane_crossing_candidates" in par.glb_extras_dict.get(
        "BHaH_defines", {}
    ):
        return

    Bdefines_h.register_BHaH_defines(
        "photon_plane_crossing_candidates",
        r"""
    // One accepted RKF45 step that changed sides of a plane.
    typedef struct {
        bool recorded;
        long int photon_index;
        event_type_t plane_type;
        double state_before[9];
        double parameter_before;
        double parameter_after;
    } photon_plane_crossing_candidate_t;

    // Terminal candidates retain their order along the evolved photon path.
    typedef struct {
        photon_plane_crossing_candidate_t non_terminal_candidate;
        photon_plane_crossing_candidate_t terminal_candidate_1;
        photon_plane_crossing_candidate_t terminal_candidate_2;
        photon_plane_crossing_candidate_t terminal_candidate_3;
        int terminal_candidate_count;
        bool additional_terminal_crossing_detected;
    } photon_plane_crossing_candidates_t;
""",
    )


def register_plane_crossing_root() -> None:
    """Register one refined plane state and its numerical result."""
    if "photon_plane_crossing_root" in par.glb_extras_dict.get("BHaH_defines", {}):
        return
    Bdefines_h.register_BHaH_defines(
        "photon_plane_crossing_root",
        r"""
    typedef enum {
        PLANE_CROSSING_ROOT_FOUND = 0,
        PLANE_CROSSING_ROOT_INVALID_INPUT = 1,
        PLANE_CROSSING_ROOT_INVALID_BRACKET = 2,
        PLANE_CROSSING_ROOT_RKF45_FAILURE = 3,
        PLANE_CROSSING_ROOT_ITERATION_LIMIT = 4
    } photon_plane_crossing_root_status_t;

    typedef struct {
        bool found;
        photon_plane_crossing_root_status_t status;
        double state[9];
        double parameter;
        double plane_distance;
        double parameter_interval_width;
        int iterations;
    } photon_plane_crossing_root_t;
""",
    )


def register_plane_crossing_writer() -> None:
    """Register the binary writer for the selected plane crossings."""
    if "write_plane_crossings" in cfc.CFunction_dict:
        return
    cfc.register_CFunction(
        includes=["BHaH_defines.h"],
        desc="""Write selected photon crossings in tile sample order.

@param[in] path Plane-crossing output filename.
@param num_rays Number of photons in the tile.
@param[in] non_terminal_results Selected nonterminal events.
@param[in] terminal_results Selected terminal events.
@param terminal_plane Whether to write terminal events.
""",
        cfunc_type="void",
        name="write_plane_crossings",
        params=(
            "const char *restrict path, const long int num_rays, "
            "const non_terminal_plane_crossing_result_t *restrict non_terminal_results, "
            "const terminal_plane_crossing_result_t *restrict terminal_results, "
            "const bool terminal_plane"
        ),
        include_CodeParameters_h=False,
        body=r"""
    FILE *restrict output = fopen(path, "wb");
    if (output == NULL) {
        fprintf(stderr, "ERROR: Could not open plane crossing file '%s'.\n", path);
        exit(EXIT_FAILURE);
    } // END IF: crossing file open failed
    for (long int photon_index = 0; photon_index < num_rays; ++photon_index) {
        const non_terminal_plane_crossing_result_t *non_terminal =
            &non_terminal_results[photon_index];
        const terminal_plane_crossing_result_t *terminal =
            &terminal_results[photon_index];
        if (!(terminal_plane ? terminal->found : non_terminal->found)) continue;
        plane_crossing_record_t record = {0};
        record.photon_index = (uint64_t)photon_index;
        record.brent_iterations = terminal_plane
            ? terminal->brent_iterations : non_terminal->brent_iterations;
        record.integration_param = terminal_plane
            ? terminal->integration_param : non_terminal->integration_param;
        record.y_local = terminal_plane
            ? terminal->y_local : non_terminal->y_local;
        record.z_local = terminal_plane
            ? terminal->z_local : non_terminal->z_local;
        for (int component = 0; component < 9; ++component) {
            record.state[component] = terminal_plane
                ? terminal->state[component] : non_terminal->state[component];
        } // END LOOP: for component over state
        if (fwrite(&record, sizeof(record), 1, output) != 1) {
            fprintf(stderr, "ERROR: Could not write plane crossing to '%s'.\n", path);
            fclose(output);
            exit(EXIT_FAILURE);
        } // END IF: crossing write failed
    } // END LOOP: for photon_index over tile
    if (fclose(output) != 0) {
        fprintf(stderr, "ERROR: Could not close plane crossing file '%s'.\n", path);
        exit(EXIT_FAILURE);
    } // END IF: crossing file close failed
""",
    )


def plane_crossing_brent_refine_candidate(
    normalized_eom: bool = False,
    spacetime_name: str = "",
    fast_light: bool = False,
    hermite: bool = False,
    track_synthetic_slice_usage: bool = False,
) -> None:
    """
    Register fixed-anchor fifth-order RKF45 and Brent plane refinement.

    :param normalized_eom: Whether coordinate time is the integration parameter.
    :param spacetime_name: Analytical metric name; empty selects numerical data.
    :param fast_light: Whether numerical geometry samples the observer time.
    :param hermite: Whether numerical geometry uses Hermite interpolation.
    :param track_synthetic_slice_usage: Whether the interpolator takes diagnostic buffers.
    """
    register_plane_crossing_candidates()
    register_plane_crossing_root()
    par.register_CodeParameter(
        "REAL",
        __name__,
        "plane_crossing_residual_tolerance",
        1.0e-12,
        commondata=True,
        add_to_parfile=True,
        description="Maximum absolute signed plane distance at a refined crossing.",
    )
    par.register_CodeParameter(
        "REAL",
        __name__,
        "plane_crossing_parameter_tolerance",
        1.0e-12,
        commondata=True,
        add_to_parfile=True,
        description="Maximum integration-parameter interval width at a crossing.",
    )
    parameter_array = (
        "double integration_parameter[1] = {candidate->parameter_before};"
        if normalized_eom
        else ""
    )
    interpolation_args = "integration_parameter, h, stage, " if normalized_eom else ""
    rhs_args = "integration_parameter, h, " if normalized_eom else ""
    analytical = bool(spacetime_name)
    interpolation_name = (
        "numerical_interpolation_hermite"
        if hermite
        else "numerical_interpolation_lagrange"
    )
    fixed_stencils = not analytical and not hermite
    synthetic_args = "NULL, NULL, " if track_synthetic_slice_usage else ""
    host_suffix = (
        "_host_trial" if par.parval_from_str("parallelization") == "cuda" else ""
    )
    trial_geometry_params = (
        ""
        if analytical
        else "const params_struct *numerical_params,\n"
        "    const NumericalSpatialContext *spatial_context,\n"
        "    const NumericalTimeWindowManager *numerical_window,\n    "
    )
    trial_stencil_params = (
        ""
        if not fixed_stencils
        else "const int stencil_i0, const int stencil_i2,\n    "
        "const uint64_t stencil_temporal_center,\n    "
        "const unsigned char *stencil_mask, const bool stencil_has_excluded_nodes,\n    "
    )
    trial_geometry_desc = (
        ""
        if analytical
        else """
 * @param[in] numerical_params Stored numerical grid parameters.
 * @param[in] spatial_context Stored azimuthal planes.
 * @param[in] numerical_window Mapped spacetime slices.
"""
    )
    trial_stencil_desc = (
        ""
        if not fixed_stencils
        else """
 * @param stencil_i0 Locked native radial center index.
 * @param stencil_i2 Locked native vertical center index.
 * @param stencil_temporal_center Locked retained temporal center index.
 * @param[in] stencil_mask Locked spatial exclusion mask.
 * @param stencil_has_excluded_nodes Whether any spatial nodes are excluded.
"""
    )
    trial_stencil_setup = (
        ""
        if not fixed_stencils
        else "int selected_i0 = stencil_i0;\n    int selected_i2 = stencil_i2;"
    )
    stencil_args = (
        "&selected_i0, &selected_i2, &stencil_temporal_center, "
        "stencil_mask, &stencil_has_excluded_nodes, "
        if fixed_stencils
        else ""
    )
    trial_geometry_point = ""
    trial_time_fractions = ""
    geometry_state = "stage_state"
    if analytical and normalized_eom:
        geometry_state = "geometry_point"
        trial_time_fractions = f"static const double rkf45_stage_time_fractions[] = {RKF45_STAGE_TIME_FRACTIONS};"
        trial_geometry_point = """
        const double geometry_point[4] = {
            integration_parameter[0] + rkf45_stage_time_fractions[stage - 1] * h_value,
            stage_state[1], stage_state[2], stage_state[3]
        };"""
    trial_geometry_call = (
        f"g4DD_metric_{spacetime_name}(commondata, {geometry_state}, metric);\n"
        f"        connections_{spacetime_name}(commondata, {geometry_state}, geometry);"
        if analytical
        else f"{interpolation_name}(\n"
        "            commondata, numerical_params, spatial_context, numerical_window,\n"
        f"            stage_state, &status, {stencil_args}\n"
        f"            {interpolation_args}{synthetic_args}metric, geometry,\n"
        "            chunk_size, 1);"
    )
    trial_status_declaration = (
        "" if analytical else "termination_type_t status = ACTIVE;"
    )
    trial_status_check = "" if analytical else "if (status != ACTIVE) return false;"
    prefunc = rf"""
{trial_time_fractions}
static double plane_crossing_signed_distance(
    const double *state, const double *normal, const double *center) {{
    return normal[0] * (state[1] - center[0]) +
           normal[1] * (state[2] - center[1]) +
           normal[2] * (state[3] - center[2]);
}} // END FUNCTION: plane_crossing_signed_distance

/**
 * Take one fifth-order RKF45 step from the saved plane-crossing anchor.
 *
 * @param[in] commondata Photon evolution and interpolation parameters.{trial_geometry_desc.rstrip()}
 * @param[in] candidate Saved state and integration interval.{trial_stencil_desc.rstrip()}
 * @param trial_parameter Integration parameter at the requested trial endpoint.
 * @param[out] trial_state Photon state at the requested trial endpoint.
 * @return True if the trial produces a finite state, false on failure.
 */
static bool plane_crossing_rk5_trial(
    const commondata_struct *commondata,
    {trial_geometry_params}
    const photon_plane_crossing_candidate_t *candidate,
    {trial_stencil_params}
    const double trial_parameter, double *trial_state) {{
    const long int chunk_size = 1;
    const int stream_idx = 0;
    const double h_value = trial_parameter - candidate->parameter_before;
    if (!isfinite(h_value)) return false;
    double h[1] = {{h_value}};
    {parameter_array}
    double stage_state[9];
    double metric[10];
    double geometry[40];
    double k[54] = {{0.0}};
    {trial_status_declaration}
    {trial_stencil_setup}
    for (int component = 0; component < 9; ++component) {{
        stage_state[component] = candidate->state_before[component];
    }} // END LOOP: component copies anchor state
    for (int stage = 1; stage <= 6; ++stage) {{{trial_geometry_point}
        {trial_geometry_call}
        {trial_status_check}
        for (int component = 0; component < 10; ++component) {{
            if (!isfinite(metric[component])) return false;
        }} // END LOOP: component validates metric
        for (int component = 0; component < 40; ++component) {{
            if (!isfinite(geometry[component])) return false;
        }} // END LOOP: component validates Christoffels
        calculate_ode_rhs_kernel{host_suffix}(
            stage_state, metric, geometry, {rhs_args}k,
            stage, chunk_size, 1, stream_idx);
        for (int component = 0; component < 9; ++component) {{
            if (!isfinite(k[(stage - 1) * 9 + component])) return false;
        }} // END LOOP: component validates RKF45 derivatives
        if (stage < 6) {{
            rkf45_stage_update{host_suffix}(
                candidate->state_before, k, h, stage,
                (int)chunk_size, stage_state, 1, stream_idx);
        }} // END IF: advance intermediate RKF45 stage
    }} // END LOOP: evaluate RKF45 stages
    for (int component = 0; component < 9; ++component) {{
        const double update =
            (16.0 / 135.0) * k[component] +
            (6656.0 / 12825.0) * k[18 + component] +
            (28561.0 / 56430.0) * k[27 + component] -
            (9.0 / 50.0) * k[36 + component] +
            (2.0 / 55.0) * k[45 + component];
        trial_state[component] = candidate->state_before[component] +
                                 h_value * update;
        if (!isfinite(trial_state[component])) return false;
    }} // END LOOP: update trial photon state
    return true;
}} // END FUNCTION: plane_crossing_rk5_trial
"""
    body = r"""
    enum { MAX_BRENT_ITERATIONS = 75 };
    *root = (photon_plane_crossing_root_t){0};
    root->status = PLANE_CROSSING_ROOT_INVALID_INPUT;
    root->parameter = NAN;
    root->plane_distance = NAN;
    root->parameter_interval_width = NAN;
    for (int component = 0; component < 9; ++component) {
        root->state[component] = NAN;
    } // END LOOP: component initializes root state
    if (!candidate->recorded ||
        !isfinite(candidate->parameter_before) ||
        !isfinite(candidate->parameter_after) ||
        candidate->parameter_before == candidate->parameter_after ||
        !isfinite(commondata->plane_crossing_residual_tolerance) ||
        commondata->plane_crossing_residual_tolerance <= 0.0 ||
        !isfinite(commondata->plane_crossing_parameter_tolerance) ||
        commondata->plane_crossing_parameter_tolerance <= 0.0) return;
    for (int component = 0; component < 9; ++component) {
        if (!isfinite(candidate->state_before[component])) return;
    } // END LOOP: component validates anchor state

    double normal[3], center[3];
    if (candidate->plane_type == NON_TERMINAL_PLANE_EVENT) {
        normal[0] = commondata->non_terminal_plane_normal_x;
        normal[1] = commondata->non_terminal_plane_normal_y;
        normal[2] = commondata->non_terminal_plane_normal_z;
        center[0] = commondata->non_terminal_plane_center_x;
        center[1] = commondata->non_terminal_plane_center_y;
        center[2] = commondata->non_terminal_plane_center_z;
    } // END IF: select nonterminal plane geometry
    else if (candidate->plane_type == TERMINAL_PLANE_EVENT) {
        normal[0] = commondata->terminal_plane_normal_x;
        normal[1] = commondata->terminal_plane_normal_y;
        normal[2] = commondata->terminal_plane_normal_z;
        center[0] = commondata->terminal_plane_center_x;
        center[1] = commondata->terminal_plane_center_y;
        center[2] = commondata->terminal_plane_center_z;
    } // END ELSE IF: select terminal plane geometry
    else return;
    const double normal_length = hypot(hypot(normal[0], normal[1]), normal[2]);
    if (!isfinite(normal_length) || normal_length <= 1.0e-14) return;
    for (int axis = 0; axis < 3; ++axis) {
        if (!isfinite(center[axis])) return;
        normal[axis] /= normal_length;
    } // END LOOP: axis normalizes plane normal

    const REAL anchor_cartesian[3] = {
        (REAL)candidate->state_before[1],
        (REAL)candidate->state_before[2],
        (REAL)candidate->state_before[3]};
    REAL anchor_native[3];
    int automatic_center[3], selected_center[3];
    if (time_window_manager_numerical_resolve_spatial_target_and_stencil(
            numerical_params, anchor_cartesian, NULL, anchor_native,
            automatic_center, selected_center) !=
        TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS) {
        root->status = PLANE_CROSSING_ROOT_RKF45_FAILURE;
        return;
    } // END IF: anchor stencil unavailable

    @TEMPORAL_CENTER_SETUP@
    double endpoint_state[9];
    if (!plane_crossing_rk5_trial(
            commondata, numerical_params, spatial_context, numerical_window,
            candidate, selected_center[0], selected_center[2], selected_temporal_center,
            candidate->parameter_after, endpoint_state)) {
        root->status = PLANE_CROSSING_ROOT_RKF45_FAILURE;
        return;
    } // END IF: endpoint RKF45 trial failed
    const double anchor_distance = plane_crossing_signed_distance(
        candidate->state_before, normal, center);
    const double endpoint_distance = plane_crossing_signed_distance(
        endpoint_state, normal, center);
    if (!isfinite(anchor_distance) || !isfinite(endpoint_distance)) {
        root->status = PLANE_CROSSING_ROOT_RKF45_FAILURE;
        return;
    } // END IF: endpoint plane distance nonfinite
    // Endpoint roots have zero parameter interval width.
    if (anchor_distance == 0.0 || endpoint_distance == 0.0) {
        const bool at_anchor = anchor_distance == 0.0;
        root->found = true;
        root->status = PLANE_CROSSING_ROOT_FOUND;
        root->parameter = at_anchor ? candidate->parameter_before
                                    : candidate->parameter_after;
        root->plane_distance = 0.0;
        root->parameter_interval_width = 0.0;
        const double *state = at_anchor ? candidate->state_before : endpoint_state;
        for (int component = 0; component < 9; ++component) {
            root->state[component] = state[component];
        } // END LOOP: component copies endpoint root
        return;
    } // END IF: endpoint lies on plane

    if (signbit(anchor_distance) == signbit(endpoint_distance)) {
        root->status = PLANE_CROSSING_ROOT_INVALID_BRACKET;
        return;
    } // END IF: endpoints do not bracket crossing

    // Brent-Dekker keeps the better endpoint at b and the preceding b values
    // at c and d. Keep the two endpoint states with their signed distances.
    double a = candidate->parameter_before, b = candidate->parameter_after;
    double f_a = anchor_distance, f_b = endpoint_distance;
    double anchor_state[9];
    memcpy(anchor_state, candidate->state_before, sizeof(anchor_state));
    double *state_a = anchor_state, *state_b = endpoint_state;
    double c = NAN, f_c = NAN, d = NAN;
    bool bisected = true;

    root->status = PLANE_CROSSING_ROOT_ITERATION_LIMIT;
    for (int iteration = 0; iteration <= MAX_BRENT_ITERATIONS; ++iteration) {
        if (fabs(f_a) < fabs(f_b)) {
            const double old_a = a, old_f_a = f_a;
            double *old_state_a = state_a;
            a = b;
            f_a = f_b;
            state_a = state_b;
            b = old_a;
            f_b = old_f_a;
            state_b = old_state_a;
        } // END IF: keep smaller residual at b
        if (iteration == 0) {
            c = d = a;
            f_c = f_a;
        } // END IF: initialize Brent step history
        const double width = fabs(b - a);
        const double parameter_tolerance = fmax(commondata->plane_crossing_parameter_tolerance,
            4.0 * DBL_EPSILON * fmax(1.0, fmax(fabs(a), fabs(b))));
        root->iterations = iteration;
        root->parameter = b;
        root->plane_distance = f_b;
        root->parameter_interval_width = f_b == 0.0 ? 0.0 : width;
        // Adjacent doubles bracket the root at the available precision.
        // The smaller signed-distance magnitude gives the closer endpoint.
        if (f_b == 0.0 || nextafter(b, a) == a ||
            (width <= parameter_tolerance &&
             fabs(f_b) <= commondata->plane_crossing_residual_tolerance)) {
            memcpy(root->state, state_b, sizeof(root->state));
            root->found = true;
            root->status = PLANE_CROSSING_ROOT_FOUND;
            return;
        } // END IF: resolved crossing
        if (iteration == MAX_BRENT_ITERATIONS)
            break;

        double trial_parameter;
        if (f_a != f_c && f_b != f_c) {
            trial_parameter =
                a * f_b * f_c / ((f_a - f_b) * (f_a - f_c)) +
                b * f_a * f_c / ((f_b - f_a) * (f_b - f_c)) +
                c * f_a * f_b / ((f_c - f_a) * (f_c - f_b));
        } // END IF: inverse quadratic interpolation
        else {
            trial_parameter = b - f_b * (b - a) / (f_b - f_a);
        } // END ELSE: secant step

        const double limit = a + 0.25 * (b - a);
        const double previous_step = bisected ? fabs(b - c) : fabs(c - d);
        bisected = !isfinite(trial_parameter) ||
            trial_parameter <= fmin(limit, b) || trial_parameter >= fmax(limit, b) ||
            fabs(trial_parameter - b) >= 0.5 * previous_step ||
            previous_step <= parameter_tolerance;
        if (bisected)
            trial_parameter = a + 0.5 * (b - a);

        double trial_state[9];
        if (!plane_crossing_rk5_trial(
                commondata, numerical_params, spatial_context, numerical_window,
                candidate, selected_center[0], selected_center[2], selected_temporal_center,
                trial_parameter, trial_state)) {
            root->status = PLANE_CROSSING_ROOT_RKF45_FAILURE;
            return;
        } // END IF: Brent RKF45 trial failed
        const double trial_distance = plane_crossing_signed_distance(
            trial_state, normal, center);
        if (!isfinite(trial_distance)) {
            root->status = PLANE_CROSSING_ROOT_RKF45_FAILURE;
            return;
        } // END IF: trial plane distance nonfinite
        d = c;
        c = b;
        f_c = f_b;
        if (trial_distance == 0.0 || signbit(f_a) != signbit(trial_distance)) {
            b = trial_parameter;
            f_b = trial_distance;
            memcpy(state_b, trial_state, sizeof(trial_state));
        } // END IF: replace endpoint b
        else {
            a = trial_parameter;
            f_a = trial_distance;
            memcpy(state_a, trial_state, sizeof(trial_state));
        } // END ELSE: replace endpoint a
    } // END LOOP: iteration refines Brent bracket
"""
    temporal_midpoint = (
        "commondata->t_start"
        if fast_light
        else (
            "0.5 * (candidate->parameter_before + candidate->parameter_after)"
            if normalized_eom
            else "candidate->state_before[0] + 0.5 * "
            "(candidate->parameter_after - candidate->parameter_before) * "
            "candidate->state_before[4]"
        )
    )
    temporal_setup = (
        "" if not fixed_stencils else """const uint64_t selected_temporal_center =
        time_window_manager_numerical_nearest_selected_slice_for_time(
            numerical_window, """ + temporal_midpoint + ");"
    )
    if fixed_stencils:
        anchor_sampling_time = (
            "commondata->t_start"
            if fast_light
            else (
                "candidate->parameter_before"
                if normalized_eom
                else "candidate->state_before[0]"
            )
        )
        temporal_setup += r"""
    const int mask_width = 2 * commondata->numerical_spacetime_spatial_interp_half_width + 1;
    unsigned char selected_mask[mask_width * mask_width];
    bool selected_has_excluded_nodes = false;
    const NumericalSpatialStencilCenter mask_center = {selected_center[0], selected_center[2]};
    const int mask_plane = anchor_native[1] < 0.0 ||
        anchor_native[1] >= 3.14159265358979323846 - 1.0e-12 ? 0 : 1;
    if (time_window_manager_numerical_build_spatial_mask(
            commondata, numerical_params, numerical_window, &mask_center,
            mask_plane, selected_temporal_center, @SAMPLING_TIME@,
            selected_mask, &selected_has_excluded_nodes) !=
        TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS) {
        root->status = PLANE_CROSSING_ROOT_RKF45_FAILURE;
        return;
    } // END IF: refinement spatial mask unavailable
""".replace("@SAMPLING_TIME@", anchor_sampling_time)
        body = body.replace(
            "candidate, selected_center[0], selected_center[2], selected_temporal_center,",
            "candidate, selected_center[0], selected_center[2], selected_temporal_center, "
            "selected_mask, selected_has_excluded_nodes,",
        )
    body = body.replace("@TEMPORAL_CENTER_SETUP@", temporal_setup)
    if not fixed_stencils:
        spatial_setup = """    const REAL anchor_cartesian[3] = {
        (REAL)candidate->state_before[1],
        (REAL)candidate->state_before[2],
        (REAL)candidate->state_before[3]};
    REAL anchor_native[3];
    int automatic_center[3], selected_center[3];
    if (time_window_manager_numerical_resolve_spatial_target_and_stencil(
            numerical_params, anchor_cartesian, NULL, anchor_native,
            automatic_center, selected_center) !=
        TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS) {
        root->status = PLANE_CROSSING_ROOT_RKF45_FAILURE;
        return;
    } // END IF: anchor stencil unavailable

"""
        body = body.replace(spatial_setup, "")
    if not analytical and not fixed_stencils:
        body = body.replace(
            "candidate, selected_center[0], selected_center[2], selected_temporal_center,",
            "candidate,",
        )
    if analytical:
        body = body.replace(
            "commondata, numerical_params, spatial_context, numerical_window,\n"
            "            candidate, selected_center[0], selected_center[2], selected_temporal_center,",
            "commondata, candidate,",
        ).replace(
            "commondata, numerical_params, spatial_context, numerical_window,\n"
            "                candidate, selected_center[0], selected_center[2], selected_temporal_center,",
            "commondata, candidate,",
        )
    cfc.register_CFunction(
        includes=["BHaH_defines.h", "BHaH_function_prototypes.h", "float.h"],
        prefunc=prefunc,
        desc=f"""Refine one photon plane crossing by fixed-anchor RKF45 and Brent trials.

@param[in] commondata Photon evolution and plane parameters.{trial_geometry_desc.rstrip()}
@param[in] candidate Crossing interval and its initial photon state.
@param[out] root Refined crossing and convergence status.
""",
        cfunc_type="void",
        name=(
            "plane_crossing_brent_refine_candidate_analytical"
            if analytical
            else "plane_crossing_brent_refine_candidate"
        ),
        params=(
            "const commondata_struct *restrict commondata, "
            + (
                ""
                if analytical
                else "const params_struct *restrict numerical_params, "
                "const NumericalSpatialContext *restrict spatial_context, "
                "const NumericalTimeWindowManager *restrict numerical_window, "
            )
            + "const photon_plane_crossing_candidate_t *restrict candidate, "
            "photon_plane_crossing_root_t *restrict root"
        ),
        include_CodeParameters_h=False,
        body=body,
    )


_PLANE_CROSSING_SELECTION = r"""
/**
 * Select the recorded crossing step by its index in the photon queue.
 *
 * @param[in] photon Photon crossing steps.
 * @param number Zero for the nonterminal plane or one through three for terminal candidates.
 * @return Crossing step stored for that number.
 */
static const photon_plane_crossing_candidate_t *plane_crossing_candidate(
    const photon_plane_crossing_candidates_t *photon, const int number) {
    const photon_plane_crossing_candidate_t *const steps[4] = {
        &photon->non_terminal_candidate, &photon->terminal_candidate_1,
        &photon->terminal_candidate_2, &photon->terminal_candidate_3,
    };
    return steps[number];
} // END FUNCTION: select a recorded crossing step

/**
 * Select the first bounded terminal crossing and retain earlier nonterminal crossings.
 *
 * @param[in] terminal_candidates Refined terminal candidates in trajectory order.
 * @param[out] selected Selected terminal plane crossing.
 * @param[in,out] non_terminal Refined nonterminal crossing.
 * @param normalized_eom Whether the integration parameter is backward coordinate time.
 */
static void select_plane_crossings(
    const terminal_plane_crossing_result_t *terminal_candidates,
    terminal_plane_crossing_result_t *selected,
    non_terminal_plane_crossing_result_t *non_terminal, const bool normalized_eom) {
    for (int candidate_number = 1; candidate_number <= 3;
         ++candidate_number) {
        const terminal_plane_crossing_result_t *trial =
            &terminal_candidates[candidate_number - 1];
        if (trial->found && trial->inside_radial_bounds) {
            *selected = *trial;
            selected->selected_candidate_number = candidate_number;
            break;
        } // END IF: select first bounded crossing
    } // END LOOP: candidate_number selects terminal crossing
    const bool non_terminal_precedes_terminal = normalized_eom
        ? non_terminal->integration_param >= selected->integration_param
        : non_terminal->integration_param <= selected->integration_param;
    if (selected->found && non_terminal->found && !non_terminal_precedes_terminal) {
        *non_terminal = (non_terminal_plane_crossing_result_t){0};
        non_terminal->Lz = NAN;
    } // END IF: discard later nonterminal crossing
} // END FUNCTION: select reported plane crossings

/**
 * Report failures from the saved plane crossing steps.
 *
 * @param terminal_overflow Number of rays with additional terminal crossings.
 * @param outside_slots Number of numerical candidates outside their time slots, or -1 for analytical geometry.
 * @param[in] failures Counts indexed by the Brent result status.
 * @param bad_plane Number of failed plane projections.
 */
static void report_crossing_failures(const long terminal_overflow, const long outside_slots,
                                     const long *failures, const long bad_plane) {
    if (!(terminal_overflow || outside_slots > 0 || bad_plane ||
          failures[1] || failures[2] || failures[3] || failures[4])) return;
    fprintf(stderr, "Plane crossing refinement: terminal crossing cap reached=%ld, ", terminal_overflow);
    if (outside_slots >= 0) fprintf(stderr, "outside time slots=%ld, ", outside_slots);
    fprintf(stderr,
            "invalid input=%ld, invalid bracket=%ld, RKF45 or %s geometry failure=%ld, "
            "iteration limit=%ld, plane geometry failure=%ld.\n",
            failures[1], failures[2], outside_slots >= 0 ? "numerical" : "analytical",
            failures[3], failures[4], bad_plane);
} // END FUNCTION: report crossing refinement failures
"""


def numerical_crossing_mask_selection_code(
    normalized_eom: bool, fast_light: bool
) -> str:
    """
    Generate Lagrange stencil selection at the observer or a crossing anchor.

    :param normalized_eom: Whether coordinate time is the integration parameter.
    :param fast_light: Whether to sample geometry at the fixed observer time.
    :return: Generated C stencil selection used by delayed diagnostics.
    """
    return r"""
#if !NUMERICAL_INTERPOLATION_HERMITE
typedef struct {
    NumericalSpatialStencilCenter spatial_center;
    uint64_t temporal_center;
    int phi_plane;
    double sampling_time;
} NumericalMaskSelection;

/**
 * Select mask nodes at the validated observer or a refined crossing anchor.
 *
 * @param[in] commondata Photon evolution and interpolation parameters.
 * @param[in] numerical_params Numerical spatial grid parameters.
 * @param[in] numerical_window Retained numerical slice times.
 * @param[in] candidate Saved crossing anchor, or NULL for the observer.
 * @return Spatial center, temporal center, azimuthal plane, and sampling time.
 *
 * @pre Observer interpolation or crossing refinement has validated the anchor.
 */
static NumericalMaskSelection numerical_crossing_mask_selection(
    const commondata_struct *commondata, const params_struct *numerical_params,
    const NumericalTimeWindowManager *numerical_window,
    const photon_plane_crossing_candidate_t *candidate) {
    const REAL cartesian[3] = {
        candidate == NULL ? commondata->observer_x : candidate->state_before[1],
        candidate == NULL ? commondata->observer_y : candidate->state_before[2],
        candidate == NULL ? commondata->observer_z : candidate->state_before[3]};
    REAL native[3];
    int automatic_center[3], selected_center[3];
    (void)time_window_manager_numerical_resolve_spatial_target_and_stencil(
        numerical_params, cartesian, NULL, native, automatic_center, selected_center);
    const double sampling_time = candidate == NULL ? commondata->t_start : @ANCHOR_TIME@;
    const double midpoint = candidate == NULL ? commondata->t_start : @CROSSING_MIDPOINT@;
    const NumericalMaskSelection selection = {
        {selected_center[0], selected_center[2]},
        time_window_manager_numerical_nearest_selected_slice_for_time(
            numerical_window, midpoint),
        native[1] < 0.0 || native[1] >= 3.14159265358979323846 - 1.0e-12 ? 0 : 1,
        sampling_time};
    return selection;
} // END FUNCTION: numerical_crossing_mask_selection
#endif
""".replace(
        "@ANCHOR_TIME@",
        (
            "commondata->t_start"
            if fast_light
            else (
                "candidate->parameter_before"
                if normalized_eom
                else "candidate->state_before[0]"
            )
        ),
    ).replace(
        "@CROSSING_MIDPOINT@",
        (
            "commondata->t_start"
            if fast_light
            else (
                "0.5 * (candidate->parameter_before + candidate->parameter_after)"
                if normalized_eom
                else "candidate->state_before[0] + 0.5 * "
                "(candidate->parameter_after - candidate->parameter_before) * candidate->state_before[4]"
            )
        ),
    )


def find_plane_crossings_brent(
    normalized_eom: bool = False, fast_light: bool = False
) -> None:
    """
    Register slot-ordered refinement and selection of numerical plane crossings.

    :param normalized_eom: Whether coordinate time is the integration parameter.
    :param fast_light: Whether to map numerical data at ``t_start`` while
        refining crossings in the advancing integration parameter. Requires
        matching numerical interpolation registration.
    """
    anchor_time = (
        "candidate->parameter_before"
        if normalized_eom
        else "candidate->state_before[0]"
    )
    geometry_slot = (
        "slot_get_index(&crossing_slots, commondata->t_start)" if fast_light else "slot"
    )
    body = r"""
    if (num_rays <= 0) return;
    if (num_rays > LONG_MAX / 4 || (size_t)num_rays > SIZE_MAX /
            (3 * sizeof(terminal_plane_crossing_result_t))) {
        fprintf(stderr, "ERROR: too many photon plane candidates.\n");
        exit(EXIT_FAILURE);
    } // END IF: crossing candidate capacity exceeded
    const long int candidate_capacity = 4 * num_rays;
    terminal_plane_crossing_result_t *terminal_candidates =
        (terminal_plane_crossing_result_t *)calloc(
            (size_t)(3 * num_rays), sizeof(*terminal_candidates));
    const long int chunk_capacity = NRPYMIN((long int)BUNDLE_CAPACITY,
                                            candidate_capacity);
    long int *chunk_indices =
        (long int *)malloc((size_t)chunk_capacity * sizeof(*chunk_indices));
    if (terminal_candidates == NULL || chunk_indices == NULL) {
        fprintf(stderr, "ERROR: could not allocate plane crossing results.\n");
        free(terminal_candidates);
        free(chunk_indices);
        exit(EXIT_FAILURE);
    } // END IF: crossing array allocation failed

    TimeSlotManager crossing_slots;
    slot_manager_init(&crossing_slots, commondata->slot_manager_t_min,
                      slot_manager_t_max, commondata->slot_manager_delta_t,
                      candidate_capacity);
    long int failures[5] = {0};
    long int outside_slots = 0;
    long int plane_geometry_failures = 0;
    long int terminal_overflow_count = 0;
    for (long int photon = 0; photon < num_rays; ++photon) {
        if (candidates[photon].additional_terminal_crossing_detected)
            ++terminal_overflow_count;
        non_terminal_results[photon] = (non_terminal_plane_crossing_result_t){0};
        terminal_results[photon] = (terminal_plane_crossing_result_t){0};
        non_terminal_results[photon].Lz = NAN;
        terminal_results[photon].Lz = NAN;
        for (int candidate_number = 0; candidate_number < 4;
             ++candidate_number) {
            const photon_plane_crossing_candidate_t *candidate =
                plane_crossing_candidate(&candidates[photon], candidate_number);
            if (!candidate->recorded) continue;
            const double candidate_time = @ANCHOR_TIME@;
            const int slot = slot_get_index(&crossing_slots, candidate_time);
            if (slot < 0) {
                ++outside_slots;
                continue;
            } // END IF: crossing outside time slots
            slot_add_photon(&crossing_slots, slot,
                            4 * photon + candidate_number);
        } // END LOOP: candidate_number schedules recorded crossings
    } // END LOOP: photon initializes crossing results

    for (int slot = crossing_slots.num_slots - 1; slot >= 0; --slot) {
        if (crossing_slots.slot_counts[slot] == 0) continue;
        const bool window_available =
            time_window_manager_numerical_mmap_for_slot(
                numerical_window, &crossing_slots, @GEOMETRY_SLOT@) ==
            TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS;
        while (crossing_slots.slot_counts[slot] > 0) {
            const long int chunk_size = NRPYMIN(
                chunk_capacity, crossing_slots.slot_counts[slot]);
            slot_remove_chunk(&crossing_slots, slot, chunk_indices, chunk_size);
            #pragma omp parallel for if(chunk_size > 1)
            for (long int lane = 0; lane < chunk_size; ++lane) {
                const long int candidate_index = chunk_indices[lane];
                const long int photon = candidate_index / 4;
                const int candidate_number = (int)(candidate_index % 4);
                const photon_plane_crossing_candidate_t *candidate =
                    plane_crossing_candidate(&candidates[photon], candidate_number);
                if (!window_available) {
                    #pragma omp atomic update
                    ++failures[PLANE_CROSSING_ROOT_RKF45_FAILURE];
                    continue;
                } // END IF: numerical time window unavailable
                photon_plane_crossing_root_t root;
                plane_crossing_brent_refine_candidate(
                    commondata, numerical_params, spatial_context,
                    numerical_window, candidate, &root);
                if (!root.found) {
                    #pragma omp atomic update
                    ++failures[root.status];
                    continue;
                } // END IF: crossing refinement failed
                bool plane_valid;
                if (candidate_number == 0) {
                    plane_valid = handle_non_terminal_plane_intersection(
                        &root, &non_terminal_results[photon], commondata);
                } // END IF: project nonterminal crossing
                else {
                    terminal_plane_crossing_result_t *result =
                        &terminal_candidates[3 * photon + candidate_number - 1];
                    plane_valid = handle_terminal_plane_intersection(
                        &root, result, commondata);
                } // END ELSE: project terminal crossing
                if (!plane_valid) {
                    #pragma omp atomic update
                    ++plane_geometry_failures;
                } // END IF: crossing plane geometry invalid
            } // END LOOP: lane refines crossing candidate
        } // END WHILE: process remaining slot candidates
    } // END LOOP: slot processes crossing times

    for (long int photon = 0; photon < num_rays; ++photon) {
        select_plane_crossings(&terminal_candidates[3 * photon],
                               &terminal_results[photon], &non_terminal_results[photon],
                               @NORMALIZED_EOM@);
    } // END LOOP: photon selects plane results
    report_crossing_failures(terminal_overflow_count, outside_slots, failures, plane_geometry_failures);
    slot_manager_free(&crossing_slots);
    free(chunk_indices);
    free(terminal_candidates);
"""
    body = (
        body.replace("@ANCHOR_TIME@", anchor_time)
        .replace("@NORMALIZED_EOM@", str(normalized_eom).lower())
        .replace("@GEOMETRY_SLOT@", geometry_slot)
    )
    cfc.register_CFunction(
        includes=[
            "BHaH_defines.h",
            "BHaH_function_prototypes.h",
            "<limits.h>",
            "<stdint.h>",
            "<stdlib.h>",
            "<stdio.h>",
            "<math.h>",
        ],
        prefunc=_PLANE_CROSSING_SELECTION,
        desc="""Refine saved crossing steps in numerical time slots and select plane results.

@param[in] commondata Photon evolution and plane parameters.
@param[in] numerical_params Spacetime grid parameters.
@param[in] spatial_context Spatial interpolation data.
@param[in,out] numerical_window Spacetime slices mapped for each coordinate-time slot.
@param slot_manager_t_max Upper time bound for the crossing slots.
@param num_rays Number of photons.
@param[in] candidates Crossing intervals saved during evolution.
@param[out] non_terminal_results First nonterminal crossings preceding terminal events.
@param[out] terminal_results First terminal crossings within the radial bounds.
""",
        cfunc_type="void",
        name="find_plane_crossings_brent",
        params=(
            "const commondata_struct *restrict commondata, "
            "const params_struct *restrict numerical_params, "
            "const NumericalSpatialContext *restrict spatial_context, "
            "NumericalTimeWindowManager *restrict numerical_window, "
            "const double slot_manager_t_max, "
            "const long int num_rays, "
            "const photon_plane_crossing_candidates_t *restrict candidates, "
            "non_terminal_plane_crossing_result_t *restrict non_terminal_results, "
            "terminal_plane_crossing_result_t *restrict terminal_results"
        ),
        include_CodeParameters_h=False,
        body=body,
    )


def find_plane_crossings_brent_analytical(
    spacetime_name: str, normalized_eom: bool = False
) -> None:
    """
    Register analytical Brent refinement and select plane crossings.

    :param spacetime_name: Analytical spacetime metric name.
    :param normalized_eom: Whether coordinate time is the integration parameter.
    """
    plane_crossing_brent_refine_candidate(normalized_eom, spacetime_name)
    body = r"""
    if (num_rays <= 0) return;
    long int failures[5] = {0};
    long int plane_geometry_failures = 0;
    long int terminal_overflow_count = 0;
    #pragma omp parallel for if(num_rays > 1) reduction(+:plane_geometry_failures,terminal_overflow_count)
    for (long int photon = 0; photon < num_rays; ++photon) {
        if (candidates[photon].additional_terminal_crossing_detected)
            ++terminal_overflow_count;
        terminal_plane_crossing_result_t terminal_candidates[3] = {0};
        non_terminal_results[photon] = (non_terminal_plane_crossing_result_t){0};
        terminal_results[photon] = (terminal_plane_crossing_result_t){0};
        non_terminal_results[photon].Lz = NAN;
        terminal_results[photon].Lz = NAN;
        for (int candidate_number = 0; candidate_number < 4; ++candidate_number) {
            const photon_plane_crossing_candidate_t *candidate =
                plane_crossing_candidate(&candidates[photon], candidate_number);
            if (!candidate->recorded) continue;
            photon_plane_crossing_root_t root;
            plane_crossing_brent_refine_candidate_analytical(
                commondata, candidate, &root);
            if (!root.found) {
                #pragma omp atomic update
                ++failures[root.status];
                continue;
            } // END IF: crossing refinement failed
            bool plane_valid;
            if (candidate_number == 0) {
                plane_valid = handle_non_terminal_plane_intersection(
                    &root, &non_terminal_results[photon], commondata);
            } // END IF: project nonterminal crossing
            else {
                terminal_plane_crossing_result_t *result =
                    &terminal_candidates[candidate_number - 1];
                plane_valid = handle_terminal_plane_intersection(
                    &root, result, commondata);
            } // END ELSE: project terminal crossing
            if (!plane_valid) ++plane_geometry_failures;
        } // END LOOP: candidate_number refines recorded crossings
        select_plane_crossings(terminal_candidates, &terminal_results[photon],
                               &non_terminal_results[photon], @NORMALIZED_EOM@);
    } // END LOOP: photon refines plane crossings
    report_crossing_failures(terminal_overflow_count, -1, failures, plane_geometry_failures);
""".replace("@NORMALIZED_EOM@", str(normalized_eom).lower())
    cfc.register_CFunction(
        includes=[
            "BHaH_defines.h",
            "BHaH_function_prototypes.h",
            "<stdint.h>",
            "<stdlib.h>",
            "<stdio.h>",
            "<math.h>",
        ],
        prefunc=_PLANE_CROSSING_SELECTION,
        desc="""Refine analytical photon plane crossings and select plane results.

@param[in] commondata Photon evolution and plane parameters.
@param num_rays Number of photons.
@param[in] candidates Crossing intervals saved during evolution.
@param[out] non_terminal_results First nonterminal crossings preceding terminal events.
@param[out] terminal_results First terminal crossings within the radial bounds.
""",
        cfunc_type="void",
        name="find_plane_crossings_brent_analytical",
        params=(
            "const commondata_struct *restrict commondata, "
            "const long int num_rays, "
            "const photon_plane_crossing_candidates_t *restrict candidates, "
            "non_terminal_plane_crossing_result_t *restrict non_terminal_results, "
            "terminal_plane_crossing_result_t *restrict terminal_results"
        ),
        include_CodeParameters_h=False,
        body=body,
    )
