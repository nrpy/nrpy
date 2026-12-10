"""
Common code generation for geodesic parameters, kernels, and progress.

Author: Dalton J. Moone
        daltonmoone **at** gmail **dot** com
"""

from typing import Dict, List, Tuple

import sympy as sp

import nrpy.params as par
from nrpy.equations.general_relativity.geodesics.geodesics import GeodesicEquations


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
