"""
Common code generation for geodesic parameters, kernels, and progress.

Author: Dalton J. Moone
        daltonmoone **at** gmail **dot** com
"""

from typing import Dict, List, Tuple

import sympy as sp

import nrpy.params as par
from nrpy.c_codegen import c_codegen
from nrpy.equations.general_relativity.geodesics.geodesics import GeodesicEquations
from nrpy.reference_metric import reference_metric


def register_geodesic_escape_radius() -> None:
    """Register the Cartesian escape radius for particle and photon trajectories."""
    if "r_escape" not in par.glb_code_params_dict:
        par.register_CodeParameter(
            "REAL", __name__, "r_escape", 150.0, commondata=True, add_to_parfile=True
        )


def numerical_photon_equations(
    normalized_eom: bool, rhs_uses_metric_derivatives: bool
) -> Tuple[List[sp.Symbol], List[sp.Expr], sp.Expr]:
    """
    Select the coordinate symbols, photon geodesic RHS, and null constraint.

    :param normalized_eom: Whether coordinate time is the integration parameter.
    :param rhs_uses_metric_derivatives: Whether the right-hand side receives metric derivatives.
    :return: Coordinate symbols, nine geodesic derivatives, and the null constraint.
    """
    coordinate_symbols = list(sp.symbols("t x y z", real=True))
    if rhs_uses_metric_derivatives:
        geodesic_rhs = (
            GeodesicEquations.geodesic_eom_rhs_photon_normalized()
            if normalized_eom
            else GeodesicEquations.geodesic_eom_rhs_photon()
        )
    else:
        geodesic_rhs = (
            GeodesicEquations.geodesic_eom_rhs_photon_normalized_christoffel()
            if normalized_eom
            else GeodesicEquations.geodesic_eom_rhs_photon_christoffel()
        )
    normalization_constraint_expr = (
        GeodesicEquations.normalization_constraint_photon_normalized()
        if normalized_eom
        else GeodesicEquations.normalization_constraint()
    )
    return coordinate_symbols, geodesic_rhs, normalization_constraint_expr


def cylindrical_derivative_jacobian() -> str:
    """
    Transform native derivatives to Cartesian derivatives on SinhCylindricalv2n2.

    The interpolators supply (d/dphi)/xx0. Cancel xx0 analytically in the
    angular row so all entries have finite limits on the symmetry axis.

    :return: C assignments for the scaled inverse Jacobian.
    """
    rfm = reference_metric["SinhCylindricalv2n2"]
    u, phi, v = rfm.xx
    rho = rfm.xx_to_Cart[0].subs(phi, 0)
    drho = sp.diff(rho, u)
    dz = sp.diff(rfm.xx_to_Cart[2], v)
    rho_over_u = sp.Add(*(term / u for term in sp.Add.make_args(rho)))
    expressions = [
        sp.cos(phi) / drho,
        sp.sin(phi) / drho,
        sp.S.Zero,
        -sp.sin(phi) / rho_over_u,
        sp.cos(phi) / rho_over_u,
        sp.S.Zero,
        sp.S.Zero,
        sp.S.Zero,
        1 / dz,
    ]
    substitutions = {
        symbol: sp.Symbol(f"params->{symbol}")
        for expression in expressions
        for symbol in expression.free_symbols
        if symbol not in (u, phi, v)
    }
    return c_codegen(
        [expression.xreplace(substitutions) for expression in expressions],
        [f"inverse_jacobian[{i}][{j}]" for i in range(3) for j in range(3)],
        include_braces=False,
        verbose=False,
    ).rstrip()


def rkf45_trial_debug(
    normalized_eom: bool,
    extra_columns: str = "",
    extra_format: str = "",
    extra_arguments: str = "",
) -> Tuple[str, str, str]:
    """
    Generate the common single-photon RKF45 trial log.

    :param normalized_eom: Select the coordinate-time state component names.
    :param extra_columns: Additional numerical interpolation column names.
    :param extra_format: Corresponding fprintf format fields.
    :param extra_arguments: Corresponding fprintf arguments including their leading comma.
    :return: Trial declarations, file initialization, and one trial record.
    """
    components = (
        ("lambda", "x", "y", "z", "u", "Pi_1", "Pi_2", "Pi_3", "L_normal")
        if normalized_eom
        else ("t", "x", "y", "z", "p^0", "p^1", "p^2", "p^3", "L_normal")
    )
    names = ", ".join(f'"{name}"' for name in components)
    declarations = f"""
    FILE *trial_debug_file = NULL;
    rkf45_trial_diagnostic_t trial_debug;
    const char *trial_component_names[] = {{{names}}};
"""
    open_file = r"""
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
      "limiting_error_normalized trial_result x_start y_start z_start r_start@EXTRA_COLUMNS@\n");
""".replace("@EXTRA_COLUMNS@", extra_columns)
    interpolation_failures = (
        r"""
    } else if (*status == FAILURE_SPATIAL_INTERPOLATION) {
      trial_result = "FAILED_SPATIAL_INTERPOLATION";
    } else if (*status == FAILURE_TEMPORAL_INTERPOLATION) {
      trial_result = "FAILED_TEMPORAL_INTERPOLATION";
"""
        if extra_columns
        else ""
    )
    record = (
        r"""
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
@EXTRA_STATUS@      } // END ELSE IF: classify RKF45 trial result
      fprintf(
        trial_debug_file,
        "%ld %ld %d %d %s %d %.17g %.17g %.17g %.17g %.17g %d %s "
        "%.17g %.17g %.17g %.17g %s %.17g %.17g %.17g %.17g@EXTRA_FORMAT@\n",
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
        r_start@EXTRA_ARGUMENTS@);
      fflush(trial_debug_file);
""".replace("@EXTRA_STATUS@", interpolation_failures)
        .replace("@EXTRA_FORMAT@", extra_format)
        .replace("@EXTRA_ARGUMENTS@", extra_arguments)
    )
    return declarations, open_file, record


def geodesic_openmp_defines(hybrid_cuda: bool = False) -> Dict[str, str]:
    """
    Return scalar OpenMP definitions for the generated geodesic kernels.

    :param hybrid_cuda: Whether the project uses the standard CUDA allocation and synchronization macros.
    :return: C preprocessor definitions by macro name.
    """
    definitions = {
        "ReadCUDA(ptr)": "#define ReadCUDA(ptr) (*(ptr))\n",
        "WriteCUDA(ptr, val)": "#define WriteCUDA(ptr, val) (*(ptr) = (val))\n",
        "BHAH_MALLOC_DEVICE(a, sz)": (
            "#define BHAH_MALLOC_DEVICE(a, sz) BHAH_MALLOC(a, sz)\n"
        ),
        "BHAH_FREE_DEVICE(a)": "#define BHAH_FREE_DEVICE(a) BHAH_FREE(a)\n",
        "MulCUDA(a, b)": "#define MulCUDA(a, b) ((a) * (b))\n",
        "DivCUDA(a, b)": "#define DivCUDA(a, b) ((a) / (b))\n",
        "AddCUDA(a, b)": "#define AddCUDA(a, b) ((a) + (b))\n",
        "FusedMulAddCUDA(a, b, c)": (
            "#define FusedMulAddCUDA(a, b, c) ((a) * (b) + (c))\n"
        ),
        "AbsCUDA(val)": "#define AbsCUDA(val) fabs(val)\n",
        "SqrtCUDA(val)": "#define SqrtCUDA(val) sqrt(val)\n",
        "PowCUDA(a, b)": "#define PowCUDA(a, b) pow(a, b)\n",
        "BHAH_HD_FUNC": "#define BHAH_HD_FUNC\n",
        "BHAH_HD_INLINE": "#define BHAH_HD_INLINE static inline\n",
        "BHAH_WARP_ATOMIC_ADD(ptr, val)": (
            "#define BHAH_WARP_ATOMIC_ADD(ptr, val) "
            '_Pragma("omp atomic") *(ptr) += (val)\n'
        ),
        "GLOBAL_COMMONDATA_EXTERN": (
            "// CPU passes commondata by reference, no global needed.\n"
        ),
        "BHAH_DEVICE_SYNC()": "#define BHAH_DEVICE_SYNC() do {} while(0)\n",
    }

    if hybrid_cuda:
        for macro in (
            "BHAH_MALLOC_DEVICE(a, sz)",
            "BHAH_FREE_DEVICE(a)",
            "BHAH_DEVICE_SYNC()",
        ):
            del definitions[macro]
    return definitions


def photon_batch_progress_helpers() -> str:
    """
    Generate the host progress display shared by both photon batch integrators.

    :return: C definitions for timing and reporting completed photon attempts.
    """
    return r"""
typedef struct {
    struct timespec interval_start;
    double attempts_per_second;
} PhotonBatchProgress; // END STRUCT: photon batch progress

static PhotonBatchProgress start_photon_batch_progress(void) {
    PhotonBatchProgress progress = {{0, 0}, 0.0};
    printf("\n\n\n\n\n\n\n\n");
    clock_gettime(CLOCK_MONOTONIC, &progress.interval_start);
    return progress;
} // END FUNCTION: start photon batch progress

/**
 * Report the completed chunk after applying terminal stop conditions.
 *
 * @param[in,out] progress Clock and smoothed RKF45 attempt rate.
 * @param num_rays Photon count in the tile.
 * @param active Number of photons still queued or in flight.
 * @param slot_index Coordinate-time slot being processed.
 * @param slot_time Lower coordinate-time boundary of the slot.
 * @param attempts Number of photons in the completed chunk.
 * @param[in] status Final status of each photon in the chunk.
 * @param[in] trial_status Status before RKF45 finalization, or NULL for analytical geometry.
 */
static void report_photon_batch_progress(
    PhotonBatchProgress *progress, const long num_rays, const long active,
    const int slot_index, const double slot_time, const long attempts,
    const termination_type_t *status, const termination_type_t *trial_status) {
    const double averaging_time = 1.0;
    struct timespec interval_end;
    clock_gettime(CLOCK_MONOTONIC, &interval_end);
    const double seconds = (interval_end.tv_sec - progress->interval_start.tv_sec) +
        (interval_end.tv_nsec - progress->interval_start.tv_nsec) * 1.0e-9;
    if (seconds > 0.0) {
        const double rate = (double)attempts / seconds;
        const double weight = seconds / (averaging_time + seconds);
        progress->attempts_per_second = progress->attempts_per_second > 0.0
            ? (1.0 - weight) * progress->attempts_per_second + weight * rate
            : rate;
    } // END IF: update the attempt rate

    long rkf45_rejections = 0, spatial_rejections = 0, temporal_rejections = 0;
    for (long i = 0; i < attempts; ++i) {
        if (status[i] != REJECTED)
            continue;
        const termination_type_t cause = trial_status != NULL ? trial_status[i] : ACTIVE;
        if (cause == FAILURE_SPATIAL_INTERPOLATION)
            ++spatial_rejections;
        else if (cause == FAILURE_TEMPORAL_INTERPOLATION)
            ++temporal_rejections;
        else
            ++rkf45_rejections;
    } // END LOOP: count retryable rejections by cause
    const long rejections = rkf45_rejections + spatial_rejections + temporal_rejections;
    const double percent_per_attempt = 100.0 / (double)attempts;

    const double fraction_done = 1.0 - (double)active / (double)num_rays;
    const int marker = (int)(20 * fraction_done);
    char bar[21];
    for (int i = 0; i < 20; ++i) {
        if (i < marker)
            bar[i] = '=';
        else
            bar[i] = i == marker ? '>' : ' ';
    } // END LOOP: draw photon progress
    bar[20] = '\0';

    printf("\033[8A");
    printf("--------------------------------------------------\n");
    printf(" Progress:   [%s] %5.1f%% \033[K\n", bar, 100.0 * fraction_done);
    printf(" Active:     %ld / %ld \033[K\n", active, num_rays);
    printf(" Slot Time:  Slot %d (t = %.1f) \033[K\n", slot_index, slot_time);
    printf(" Speed:      %.2e RKF45 attempts/s, %.0fs avg \033[K\n",
           progress->attempts_per_second, averaging_time);
    printf(" Rejects:    %ld (%.1f%%) \033[K\n", rejections, rejections * percent_per_attempt);
    printf("             RKF45 %.1f%% | Spatial %.1f%% | Temporal %.1f%% \033[K\n",
           rkf45_rejections * percent_per_attempt, spatial_rejections * percent_per_attempt,
           temporal_rejections * percent_per_attempt);
    printf("--------------------------------------------------\n");
    fflush(stdout);
    clock_gettime(CLOCK_MONOTONIC, &progress->interval_start);
} // END FUNCTION: report photon batch progress
"""
