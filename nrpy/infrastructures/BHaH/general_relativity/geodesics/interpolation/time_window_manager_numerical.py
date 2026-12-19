# nrpy/infrastructures/BHaH/general_relativity/geodesics/interpolation/time_window_manager_numerical.py
"""
Define C helpers for numerical-spacetime time-window mmap management.

The NumericalTimeWindowManager maps adjacent 3D-grid time slices from one
combined numerical-spacetime binary file. It
depends on shared TimeSlotManager definitions for slot time bounds, but keeps
mmap and numerical file state out of analytic builds.

The key design constraint is that numerical-spacetime data is expensive to
load, while photons are already grouped by coordinate time through the
TimeSlotManager. This manager therefore chooses one contiguous range of
numerical 3D-grid time slices for an entire photon slot instead of loading
data ray-by-ray. The mapped range for one slot is intentionally conservative:
reverse ray tracing receives additional lower-time lookahead below the slot
boundary, and then both ends are widened by the centered temporal
interpolation halo so RKF45 steps can remain inside the active mapping while
photons cross slot boundaries.

Author: Dalton J. Moone
        daltonmoone **at** gmail **dot** com
"""

import nrpy.params as par
from nrpy.infrastructures.BHaH import BHaH_defines_h as Bdefines_h


def register_numerical_interpolation_types() -> None:
    """Register the azimuthal planes and frozen-time diagnostics for numerical interpolation."""
    if "azimuthal_symmetry_interpolation_types" in par.glb_extras_dict.get(
        "BHaH_defines", {}
    ):
        return
    Bdefines_h.register_BHaH_defines(
        "azimuthal_symmetry_interpolation_types",
        r"""
typedef struct {
  double stored_phi_samples[2];
} NumericalSpatialContext; // END STRUCT: NumericalSpatialContext

// Record the first query at either frozen time endpoint.
typedef struct {
  bool used_lower_endpoint;
  double lower_request_time;
  bool used_upper_endpoint;
  double upper_request_time;
} synthetic_slice_usage_t; // END STRUCT: synthetic_slice_usage_t
""",
    )


def register_numerical_photon_parameters(track_endpoint_queries: bool) -> None:
    """
    Register the spacetime file and numerical photon diagnostic parameters.

    :param track_endpoint_queries: Register the flag for recording endpoint requests.
    """
    par.register_CodeParameter(
        "char[4096]",
        __name__,
        "numerical_spacetime_bin_path",
        "",
        commondata=True,
        add_to_parfile=True,
        description="Path to the combined numerical raytracing .bin file.",
    )
    par.register_CodeParameter(
        "bool",
        __name__,
        "perform_normalization_check",
        False,
        commondata=True,
        add_to_parfile=True,
    )
    if track_endpoint_queries:
        par.register_CodeParameter(
            "bool",
            __name__,
            "perform_synthetic_slice_check",
            False,
            commondata=True,
            add_to_parfile=True,
            description="Record the first interpolation request using each time endpoint.",
        )


def time_window_manager_numerical(
    interpolation_method: str = "g4DD",
    include_batch_startup_validation: bool = False,
    hermite: bool = False,
    cuda_hermite: bool = False,
) -> None:
    """
    Register NumericalTimeWindowManager helpers in BHaH_defines.h.

    The selected interpolation method is fixed in the generated C code. It
    determines the expected combined-file magic and point-record width; the
    manager does not inspect or support multiple data formats at runtime.

    This function registers `rkf45_max_delta_t` for backward-time lookahead and
    `numerical_spacetime_temporal_max_delta_t` for the runtime temporal-stencil
    step limit. It also ensures the shared
    TimeSlotManager helper is registered first so the emitted code sees
    `TimeSlotManager`, `slot_lower_time()`, and `slot_upper_time()`, and so
    the commondata slot-lattice parameters already exist.

    The generated slot-window selector intentionally maps a conservative slice
    interval rather than the exact minimal interpolation stencil. The upper
    side only needs the centered temporal-interpolation halo, while the lower
    side also needs the additional backward-time RKF45 lookahead promised by
    `rkf45_max_delta_t`. Exact physical slice times are cached from the
    combined-file slice table and queried through binary search, so the
    mapped slot window remains correct even when stored output times are not
    uniformly spaced. The debugging-only time-slice stride selects every nth
    stored slice without changing the combined file. The nominal
    `dt_numerical_spacetime_data` sets synthesized edge-node times and bounds
    the spacing used to compute the temporal-stencil step limit. Stored
    slice-table times remain authoritative for retained nodes. The companion
    finalization kernel applies that limit to initial, next, and retry steps.

    :param interpolation_method: Stored geometry components to interpolate.
    :param include_batch_startup_validation: Whether to emit the batch-only
        one-time startup validator. Single-photon projects do not need it.
    :param hermite: Whether to map stencils for piecewise Hermite interpolation.
    :param cuda_hermite: Whether the mapped slice window is also staged on CUDA.
    :raises ValueError: If `interpolation_method` is unsupported or conflicts
        with an already registered manager.

    Doctests:
    >>> time_window_manager_numerical()
    >>> generated = par.glb_extras_dict["BHaH_defines"]["time_window_manager_numerical"]
    >>> "time_window_manager_numerical_load_and_validate_slice_table" in generated
    True
    >>> "time_window_manager_numerical_lower_bound_slice_time" in generated
    True
    >>> "time_window_manager_numerical_nearest_selected_slice_for_time" in generated
    True
    >>> "NRPYRTSTACKMET1" in generated
    True
    >>> time_window_manager_numerical(include_batch_startup_validation=True)
    >>> startup = par.glb_extras_dict["BHaH_defines"]["time_window_manager_numerical_batch_startup"]
    >>> "time_window_manager_numerical_validate_batch_startup_from_bin(" in startup
    True
    >>> time_window_manager_numerical(include_batch_startup_validation=True)
    >>> time_window_manager_numerical(cuda_hermite=True)
    Traceback (most recent call last):
    ...
    ValueError: time_window_manager_numerical was already registered for a different interpolation method, family, or CUDA mode.
    >>> par.glb_code_params_dict["numerical_spacetime_time_slice_stride"].defaultvalue
    1
    >>> par.glb_code_params_dict["numerical_spacetime_spatial_mask_threshold"].defaultvalue
    10.0
    """
    if interpolation_method == "g4DD":
        combined_magic = "NRPYRTSTACKMET1"
        point_record_real_count = 13
    elif interpolation_method == "g4DD_d0":
        combined_magic = "NRPYRTSTACKMET2"
        point_record_real_count = 23
    elif interpolation_method == "GammaUDD":
        combined_magic = "NRPYRTSTACK4D"
        point_record_real_count = 53
    else:
        raise ValueError(
            "interpolation_method must be one of ('g4DD', 'g4DD_d0', 'GammaUDD'); "
            f"found '{interpolation_method}'."
        )

    from nrpy.infrastructures.BHaH.general_relativity.geodesics.photon.time_slot_manager_helpers import (  # pylint: disable=import-outside-toplevel
        time_slot_manager_helpers,
    )

    if "time_slot_manager" not in par.glb_extras_dict.get("BHaH_defines", {}):
        time_slot_manager_helpers()

    existing_defines = par.glb_extras_dict.get("BHaH_defines", {}).get(
        "time_window_manager_numerical"
    )
    if existing_defines is not None:
        expected_magic_marker = f'expected_magic[16] = "{combined_magic}"'
        if (
            expected_magic_marker not in existing_defines
            or f"#define NUMERICAL_INTERPOLATION_HERMITE {int(hermite)}"
            not in existing_defines
            or f"#define NUMERICAL_CUDA_HERMITE {int(cuda_hermite)}"
            not in existing_defines
        ):
            raise ValueError(
                "time_window_manager_numerical was already registered for a "
                "different interpolation method, family, or CUDA mode."
            )
        _register_batch_startup_validation(include_batch_startup_validation)
        return

    register_numerical_interpolation_types()

    # Step 1: Register the runtime grid metadata fields this helper copies from
    # the combined numerical-spacetime container into params_struct.
    _ = par.register_CodeParameter(
        "int",
        __name__,
        "numerical_spacetime_nghosts",
        0,
        commondata=False,
        add_to_parfile=False,
    )
    for dirn in range(3):
        _ = par.register_CodeParameter(
            "int",
            __name__,
            f"Nxx{dirn}",
            64,
            commondata=False,
            add_to_parfile=False,
        )
        _ = par.register_CodeParameter(
            "int",
            __name__,
            f"Nxx_plus_2NGHOSTS{dirn}",
            0,
            commondata=False,
            add_to_parfile=False,
        )
        _ = par.register_CodeParameter(
            "REAL",
            __name__,
            f"xxmin{dirn}",
            -10.0,
            commondata=False,
            add_to_parfile=False,
        )
        _ = par.register_CodeParameter(
            "REAL",
            __name__,
            f"xxmax{dirn}",
            10.0,
            commondata=False,
            add_to_parfile=False,
        )
        _ = par.register_CodeParameter(
            "REAL",
            __name__,
            f"dxx{dirn}",
            0.0,
            commondata=False,
            add_to_parfile=False,
        )
        _ = par.register_CodeParameter(
            "REAL",
            __name__,
            f"invdxx{dirn}",
            0.0,
            commondata=False,
            add_to_parfile=False,
        )

    _ = par.register_CodeParameter(
        "REAL",
        __name__,
        "numerical_spacetime_temporal_max_delta_t",
        0.0,
        commondata=True,
        add_to_parfile=False,
        description="Runtime temporal-stencil coordinate-time step limit; zero disables it.",
    )

    if hermite:
        for axis in ("spatial", "temporal"):
            par.register_CodeParameter(
                "int",
                __name__,
                f"hermite_{axis}_degree",
                3,
                commondata=True,
                add_to_parfile=True,
                description=f"{axis.capitalize()} Hermite polynomial degree (3, 5, or 7).",
            )
    else:
        _ = par.register_CodeParameter(
            "REAL",
            __name__,
            "numerical_spacetime_spatial_mask_threshold",
            10.0,
            commondata=True,
            add_to_parfile=True,
            description=(
                "Exclude spatial nodes whose spatial-metric Frobenius norm exceeds "
                "this factor times the median neighboring norm; use a large finite "
                "factor to suppress exclusions. Must be finite and greater than one."
            ),
        )

    # Step 2: Register the shared backward-time RKF45 lookahead parameter.
    _ = par.register_CodeParameter(
        "int",
        __name__,
        "numerical_spacetime_time_slice_stride",
        1,
        commondata=True,
        add_to_parfile=True,
        description=(
            "Debugging-only stride between selected numerical-spacetime time "
            "slices. Set to 1 for normal runs; 2 selects slices 0, 2, 4, "
            "and so on, while 3 selects slices 0, 3, 6, and so on."
        ),
    )
    _ = par.register_CodeParameter(
        "REAL",
        __name__,
        "rkf45_max_delta_t",
        10.0,
        commondata=True,
        add_to_parfile=True,
        description=(
            "Maximum backward coordinate-time lookahead used by the numerical "
            "time-window manager to keep reverse ray tracing inside the mapped "
            "time-slice window."
        ),
    )
    _ = par.register_CodeParameter(
        "REAL",
        __name__,
        "dt_numerical_spacetime_data",
        1.0,
        commondata=True,
        add_to_parfile=True,
        description=(
            "Nominal physical coordinate-time spacing used when synthetic "
            "temporal-stencil edge times are needed. Exported slice times are "
            "authoritative and may be nonuniform; the debugging-only stride "
            "multiplies this nominal spacing for synthesized edge times."
        ),
    )
    _ = par.register_CodeParameter(
        "REAL",
        __name__,
        "t_numerical_initial",
        0.0,
        commondata=True,
        add_to_parfile=False,
        description=(
            "Authoritative coordinate time of the first stored numerical "
            "slice, loaded from the combined .bin file during initialization."
        ),
    )

    _ = par.register_CodeParameter(
        "REAL",
        __name__,
        "t_numerical_end",
        1.0,
        commondata=True,
        add_to_parfile=True,
        description=(
            "Approximate end time of the numerical evolution. The last retained "
            "slice time in the .bin file sets the frozen endpoint."
        ),
    )

    time_window_manager_numerical_c_code = (
        r"""
    //==========================================
    // NUMERICAL TIME-WINDOW MANAGER
    //==========================================
    // Lightweight trusted-input mmap window over one combined numerical-spacetime container.
    // Time slices are assumed ordered by increasing coordinate time, while
    // reverse ray tracing moves from larger t toward smaller t. The manager
    // maps one contiguous slot-derived time window so many photons can reuse
    // the same numerical 3D-grid slices. The mapped window is wider than
    // the slot itself because it includes temporal-interpolation halo slices
    // and lower-time RKF45 lookahead.
#include <fcntl.h>
#include <errno.h>
#include <limits.h>
#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <sys/mman.h>
#include <sys/types.h>
#include <unistd.h>

#define TIME_WINDOW_MANAGER_NUMERICAL_FIXED_HEADER_BYTES 4096ULL
#define TIME_WINDOW_MANAGER_NUMERICAL_SLICE_TABLE_ENTRY_BYTES 96ULL
#define TIME_WINDOW_MANAGER_NUMERICAL_RT_COORDINATE_COMPONENT_COUNT 3ULL
#define TIME_WINDOW_MANAGER_NUMERICAL_RT_G4_COMPONENT_COUNT 10ULL
#define TIME_WINDOW_MANAGER_NUMERICAL_RT_POINT_RECORD_REAL_COUNT {point_record_real_count}

#define TIME_WINDOW_MANAGER_NUMERICAL_HEADER_FIXED_HEADER_BYTES 16U
#define TIME_WINDOW_MANAGER_NUMERICAL_HEADER_ALIGNMENT_BYTES 24U
#define TIME_WINDOW_MANAGER_NUMERICAL_HEADER_METADATA_OFFSET 32U
#define TIME_WINDOW_MANAGER_NUMERICAL_HEADER_METADATA_BYTES 40U
#define TIME_WINDOW_MANAGER_NUMERICAL_HEADER_SLICE_TABLE_OFFSET 48U
#define TIME_WINDOW_MANAGER_NUMERICAL_HEADER_SLICE_TABLE_ENTRY_BYTES 56U
#define TIME_WINDOW_MANAGER_NUMERICAL_HEADER_NUM_TIME_SLICES 64U
#define TIME_WINDOW_MANAGER_NUMERICAL_HEADER_FIRST_PAYLOAD_OFFSET 72U
#define TIME_WINDOW_MANAGER_NUMERICAL_HEADER_PAYLOAD_BYTES_TOTAL 80U
#define TIME_WINDOW_MANAGER_NUMERICAL_HEADER_TOTAL_FILE_BYTES 88U

#define TIME_WINDOW_MANAGER_NUMERICAL_SLICE_ENTRY_TIME 8U
#define TIME_WINDOW_MANAGER_NUMERICAL_SLICE_ENTRY_PAYLOAD_OFFSET 16U
#define TIME_WINDOW_MANAGER_NUMERICAL_SLICE_ENTRY_PAYLOAD_BYTES 24U
#define TIME_WINDOW_MANAGER_NUMERICAL_SLICE_ENTRY_POINT_RECORD_COUNT 32U
#define TIME_WINDOW_MANAGER_NUMERICAL_SLICE_ENTRY_POINT_RECORD_BYTES 40U

#define TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS 0
#define TIME_WINDOW_MANAGER_NUMERICAL_ERROR 1
#define TIME_WINDOW_MANAGER_NUMERICAL_MAX_TEMPORAL_INTERP_HALF_WIDTH 32
#define NUMERICAL_INTERPOLATION_HERMITE {hermite}
#define NUMERICAL_CUDA_HERMITE {cuda_hermite}
#if NUMERICAL_CUDA_HERMITE && defined(__CUDACC__)
  #define NUMERICAL_GEOMETRY_HD __host__ __device__
  static inline void numerical_cuda_check(const cudaError_t result, const char *operation) {
    if (result != cudaSuccess) {
      fprintf(stderr, "ERROR: CUDA %s: %s.\n", operation, cudaGetErrorString(result));
      exit(EXIT_FAILURE);
    }
  } // END FUNCTION: check CUDA result
#else
  #define NUMERICAL_GEOMETRY_HD
#endif

#if NUMERICAL_INTERPOLATION_HERMITE
    #define NUMERICAL_INTERPOLATOR numerical_interpolation_hermite
    #define NUMERICAL_LAGRANGE_ARGUMENTS(...)
    static inline bool valid_hermite_degree(int degree) {
      return degree == 3 || degree == 5 || degree == 7;
    } // END FUNCTION: valid_hermite_degree
#else
    #define NUMERICAL_INTERPOLATOR numerical_interpolation_lagrange
    #define NUMERICAL_LAGRANGE_ARGUMENTS(...) __VA_ARGS__,
#endif

// On the reference plane, u = xx0 is odd in signed cylindrical radius.
// For both g and the log-Cholesky ADM variables, entries 1,2,6,8 are
// O(u), while entry 5 and the difference between entries 7 and 4 are
// O(u^2). Cell centers never lie at u = 0, including in the ghost zones.
/**
 * Remove the known radial powers before interpolating a cell-centered sample.
 *
 * @param u Signed native radial coordinate at the node.
 * @param[in,out] a Metric components or log-Cholesky ADM variables.
 */
static inline NUMERICAL_GEOMETRY_HD void factor_axisymmetric_sample(double u, double a[10]) {
  const double inv = 1.0/u;
  a[1] *= inv;
  a[2] *= inv;
  a[6] *= inv;
  a[8] *= inv;
  a[5] *= inv*inv;
  a[7] = (a[7]-a[4])*inv*inv;
} // END FUNCTION: factor_axisymmetric_sample

/**
 * Restore the radial powers and differentiate them by the product rule.
 *
 * @param u Signed native radial coordinate at the query.
 * @param[in,out] a Interpolated metric components or ADM variables.
 * @param[in,out] du Native radial derivatives.
 * @param[in,out] dv Native vertical derivatives.
 * @param[in,out] dt Optional time derivatives of the same variables.
 * @param[out] angular Rotation-dependent terms divided by u, with the transverse trace removed.
 */
static inline NUMERICAL_GEOMETRY_HD void restore_axisymmetric_sample(
    double u, double a[10], double du[10], double dv[10], double *dt, double angular[10]) {
  for (int n = 0; n < 10; ++n) {
    const bool odd = n == 1 || n == 2 || n == 6 || n == 8;
    const bool quadratic = n == 5 || n == 7;
    angular[n] = odd ? a[n] : quadratic ? u*a[n] : 0.0;
    const double scale = odd ? u : quadratic ? u*u : 1.0;
    du[n] = scale*du[n] + (odd ? a[n] : quadratic ? 2.0*angular[n] : 0.0);
    dv[n] *= scale;
    if (dt != NULL)
      dt[n] *= scale;
    a[n] *= scale;
  } // END LOOP: restore radial powers
  a[7] += a[4];
  du[7] += du[4];
  dv[7] += dv[4];
  if (dt != NULL)
    dt[7] += dt[4];
} // END FUNCTION: restore_axisymmetric_sample

// Numerical startup checks use the existing coordinate converter directly.
NUMERICAL_GEOMETRY_HD void Cart_to_xx_and_nearest_i0i1i2_assume_valid__rfm__SinhCylindricalv2n2(
    const params_struct *restrict params,
    const REAL xCart[3],
    REAL xx[3],
    int Cart_to_i0i1i2[3]);

    // Native dimensions 0 and 2 define one trial-locked spatial stencil.
    typedef struct {
      int i0;
      int i2;
    } NumericalSpatialStencilCenter; // END STRUCT: NumericalSpatialStencilCenter

    // Defined with the ordinary spatial interpolator; reused without new bounds logic.
    int azimuthal_symmetry_spatial_lagrange_point_index_from_full_payload_indices(
        const params_struct *restrict params, const int i0_storage,
        const int i1_storage, const int i2_storage, uint64_t *restrict point_index);

    /**
     * Check the physical bounds of the translated SinhCylindricalv2n2 grid.
     *
     * @param[in] params Runtime grid parameters.
     * @param[in] xCart Cartesian target coordinates.
     * @return Whether the point lies within the radial and vertical bounds.
     */
    static inline NUMERICAL_GEOMETRY_HD bool time_window_manager_numerical_contains_cartesian_point(
        const params_struct *restrict params, const REAL xCart[3]) {
      const double x = (double)xCart[0] - params->Cart_originx;
      const double y = (double)xCart[1] - params->Cart_originy;
      const double z = (double)xCart[2] - params->Cart_originz;
      return hypot(x, y) <= params->AMPLRHO && fabs(z) <= params->AMPLZ;
    } // END FUNCTION: time_window_manager_numerical_contains_cartesian_point

    /**
     * Convert an in-domain Cartesian target to finite native coordinates.
     *
     * @param[in] params Runtime coordinate-map and grid parameters.
     * @param[in] xCart Cartesian target coordinates.
     * @param[out] xx_target Native target coordinates.
     * @param[out] automatic_center_idx Nearest native indices, or NULL for coordinates only.
     * @return TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS or TIME_WINDOW_MANAGER_NUMERICAL_ERROR.
     */
    static inline NUMERICAL_GEOMETRY_HD int time_window_manager_numerical_resolve_spatial_target(
        const params_struct *restrict params, const REAL xCart[3],
        REAL xx_target[3], int automatic_center_idx[3]) {
      if (params == NULL || xCart == NULL || xx_target == NULL ||
          !time_window_manager_numerical_contains_cartesian_point(params, xCart))
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;

      Cart_to_xx_and_nearest_i0i1i2_assume_valid__rfm__SinhCylindricalv2n2(
          params, xCart, xx_target, automatic_center_idx);
      for (int dirn = 0; dirn < 3; dirn++)
        if (!isfinite((double)xx_target[dirn]))
          return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
      return TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS;
    } // END FUNCTION: resolve spatial target

    /**
     * Resolve one Cartesian target and its spatial interpolation centers.
     *
     * @param[in] params Runtime coordinate-map and grid parameters.
     * @param[in] xCart Cartesian target coordinates.
     * @param[in] fixed_center Optional trial-locked native centers.
     * @param[out] xx_target Native target coordinates.
     * @param[out] automatic_center_idx Automatic nearest native indices.
     * @param[out] selected_center_idx Centers selected for interpolation.
     * @return TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS or TIME_WINDOW_MANAGER_NUMERICAL_ERROR.
     */
    static inline NUMERICAL_GEOMETRY_HD int time_window_manager_numerical_resolve_spatial_target_and_stencil(
        const params_struct *restrict params,
        const REAL xCart[3],
        const NumericalSpatialStencilCenter *restrict fixed_center,
        REAL xx_target[3],
        int automatic_center_idx[3],
        int selected_center_idx[3]) {
      if (automatic_center_idx == NULL || selected_center_idx == NULL)
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;

      if (time_window_manager_numerical_resolve_spatial_target(
              params, xCart, xx_target, automatic_center_idx) != TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS)
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;

      for (int dirn = 0; dirn < 3; dirn++)
        selected_center_idx[dirn] = automatic_center_idx[dirn];

      if (fixed_center != NULL) {
        selected_center_idx[0] = fixed_center->i0;
        selected_center_idx[2] = fixed_center->i2;
      } // END IF: trial-locked center supplied

      return TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS;
    } // END FUNCTION: resolve spatial target and stencil

    // Tracks the file mapping for adjacent 3D-grid time slices.
    typedef struct {
      int fd; // Open read-only file descriptor for the combined numerical .bin file.
      long int page_size; // Runtime page size used for mmap offset alignment.

      uint64_t alignment_bytes; // Alignment of grid records in the combined file.
      uint64_t metadata_offset; // Absolute byte offset of the JSON metadata block.
      uint64_t metadata_bytes; // Length in bytes of the JSON metadata block.
      uint64_t num_time_slices; // Number of stored 3D grids.
      uint64_t slice_table_offset; // Absolute byte offset of the slice table.
      uint64_t slice_table_entry_bytes; // Fixed byte size of one slice-table entry.
      uint64_t first_payload_offset; // File byte offset of the first slice's grid records.
      uint64_t payload_bytes_total; // Byte span of the grid records for all slices.
      uint64_t total_file_bytes; // Combined-file size recorded in the header.
      uint32_t nghosts; // Writer-side NGHOSTS stored in JSON metadata.
      uint64_t Nxx[3]; // Interior point counts stored in JSON metadata.
      uint64_t Nxx_plus_2NGHOSTS[3]; // Full logical-grid counts stored in JSON metadata.
      double dxx[3]; // Native coordinate spacings stored in JSON metadata.
      double invdxx[3]; // Reciprocal native coordinate spacings stored in JSON metadata.
      double xxmin[3]; // Native lower bounds stored in JSON metadata.
      double xxmax[3]; // Native upper bounds stored in JSON metadata.
      double cart_origin[3]; // Cartesian grid origin stored in JSON metadata.

      double *slice_times; // Exact physical coordinate times cached from the slice table.
      uint64_t *slice_payload_offsets; // File byte offsets of grid records from the slice table.
      uint64_t *slice_payload_bytes; // Grid record byte counts from the slice table.
      uint64_t time_slice_stride; // Debugging-only stride between selected stored slices.

      int temporal_interp_half_width; // Centered temporal interpolation half-width n.
      int temporal_interp_num_points; // Number of temporal interpolation points, 2n + 1.
      double max_backward_dt_lookahead; // Maximum backward coordinate-time RKF45 lookahead from commondata.
      double dt_numerical_spacetime_data; // Nominal spacing for synthetic edge times.
      double spatial_mask_threshold; // Outlier ratio from the run parameters.
      bool prepare_spatial_outlier_flags; // Prepare both stored planes before batch interpolation.
      uint16_t **spatial_outlier_flags; // Outlier flag arrays indexed by stored slice index.

#if NUMERICAL_INTERPOLATION_HERMITE && !NUMERICAL_CUDA_HERMITE
      double **adm_planes; // Encoded reference planes indexed by stored slice.
#endif
      uint64_t mapped_first_slice; // First mapped slice, inclusive.
      uint64_t mapped_last_slice_exclusive; // One past the final mapped slice.
      uint64_t mapped_file_offset; // Page-aligned file offset passed to mmap().
      size_t mapped_length_bytes; // Length passed to mmap()/munmap().
      const unsigned char *mapped_base; // Pointer returned by mmap(), or NULL.
#if NUMERICAL_CUDA_HERMITE
      const double *const *device_slice_grids; // Device addresses indexed by stored slice.
#endif
    } NumericalTimeWindowManager; // END STRUCT: NumericalTimeWindowManager

    //==========================================
    // NUMERICAL WINDOW LOW-LEVEL READ HELPERS
    //==========================================
    // These helpers assume the trusted combined container uses native little-endian f64/u64 fields.
    static inline uint64_t time_window_manager_numerical_load_u64(const unsigned char *bytes) {
      uint64_t value;
      memcpy(&value, bytes, sizeof(uint64_t));
      return value;
    } // END FUNCTION: time_window_manager_numerical_load_u64

    static inline double time_window_manager_numerical_load_f64(const unsigned char *bytes) {
      double value;
      memcpy(&value, bytes, sizeof(double));
      return value;
    } // END FUNCTION: time_window_manager_numerical_load_f64

    static inline const char *time_window_manager_numerical_skip_json_ws(const char *cursor) {
      while (*cursor == ' ' || *cursor == '\n' || *cursor == '\r' || *cursor == '\t')
        cursor++;
      return cursor;
    } // END FUNCTION: time_window_manager_numerical_skip_json_ws

    /**
     * Read exactly nbytes from one absolute file offset.
     *
     * @param fd Open file descriptor.
     * @param[out] buffer Destination buffer.
     * @param nbytes Number of bytes to read.
     * @param offset Absolute file offset.
     * @return TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS or TIME_WINDOW_MANAGER_NUMERICAL_ERROR.
     */
    static inline int time_window_manager_numerical_read_exact_at(
        int fd, void *buffer, size_t nbytes, uint64_t offset) {
      unsigned char *dst = (unsigned char *)buffer;
      size_t bytes_read = 0U;

      while (bytes_read < nbytes) {
        const ssize_t nread = pread(
            fd, dst + bytes_read, nbytes - bytes_read,
            (off_t)(offset + bytes_read));
        if (nread <= 0)
          return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
        bytes_read += (size_t)nread;
      } // END WHILE: read requested metadata bytes
      return TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS;
    } // END FUNCTION: time_window_manager_numerical_read_exact_at

    /**
     * Read one JSON section from the trusted metadata block.
     *
     * @param[in] json_buffer NUL-terminated metadata bytes.
     * @param metadata_bytes Number of valid bytes in json_buffer, excluding the NUL terminator.
     * @param[in] section_key Exact JSON-section prefix ending in '{'.
     * @param[out] section_begin First byte inside the section object.
     * @param[out] section_end Closing brace of the section object.
     * @return TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS or TIME_WINDOW_MANAGER_NUMERICAL_ERROR.
     */
    static inline int time_window_manager_numerical_find_json_section(
        const char *json_buffer,
        const size_t metadata_bytes,
        const char *section_key,
        const char **section_begin,
        const char **section_end) {
      const char *match = strstr(json_buffer, section_key);
      if (match == NULL || section_begin == NULL || section_end == NULL)
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
      const char *cursor = match + strlen(section_key);
      if ((size_t)(cursor - json_buffer) > metadata_bytes)
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
      *section_begin = cursor;

      int brace_depth = 1;
      while ((size_t)(cursor - json_buffer) < metadata_bytes) {
        if (*cursor == '{') {
          brace_depth++;
        } else if (*cursor == '}') {
          brace_depth--;
          if (brace_depth == 0) {
            *section_end = cursor;
            return TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS;
          } // END IF: matching closing brace found
        } // END ELSE IF: JSON brace nesting depth decreased
        cursor++;
      } // END WHILE: scanning the trusted metadata block
      return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
    } // END FUNCTION: time_window_manager_numerical_find_json_section

    /**
     * Parse one uint64_t scalar from a trusted JSON section.
     *
     * @param[in] section_begin First byte inside the section object.
     * @param[in] section_end Closing brace of the section object.
     * @param[in] key_prefix Exact key prefix ending in ':'.
     * @param[out] value Destination scalar.
     * @return TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS or TIME_WINDOW_MANAGER_NUMERICAL_ERROR.
     */
    static inline int time_window_manager_numerical_parse_json_u64(
        const char *section_begin,
        const char *section_end,
        const char *key_prefix,
        uint64_t *value) {
      const char *cursor = strstr(section_begin, key_prefix);
      if (cursor == NULL || cursor >= section_end || value == NULL)
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
      cursor = time_window_manager_numerical_skip_json_ws(cursor + strlen(key_prefix));

      errno = 0;
      char *parse_end = NULL;
      const unsigned long long parsed_value = strtoull(cursor, &parse_end, 10);
      if (errno != 0 || parse_end == cursor || parse_end > section_end)
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
      *value = (uint64_t)parsed_value;
      return TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS;
    } // END FUNCTION: time_window_manager_numerical_parse_json_u64

    /**
     * Parse one uint64_t array of length three from a trusted JSON section.
     *
     * @param[in] section_begin First byte inside the section object.
     * @param[in] section_end Closing brace of the section object.
     * @param[in] key_prefix Exact key prefix ending in '['.
     * @param[out] values Destination array of length three.
     * @return TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS or TIME_WINDOW_MANAGER_NUMERICAL_ERROR.
     */
    static inline int time_window_manager_numerical_parse_json_u64_array3(
        const char *section_begin,
        const char *section_end,
        const char *key_prefix,
        uint64_t values[3]) {
      const char *cursor = strstr(section_begin, key_prefix);
      if (cursor == NULL || cursor >= section_end || values == NULL)
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
      cursor += strlen(key_prefix);

      for (int dirn = 0; dirn < 3; dirn++) {
        cursor = time_window_manager_numerical_skip_json_ws(cursor);
        errno = 0;
        char *parse_end = NULL;
        const unsigned long long parsed_value = strtoull(cursor, &parse_end, 10);
        if (errno != 0 || parse_end == cursor || parse_end > section_end)
          return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
        values[dirn] = (uint64_t)parsed_value;
        cursor = time_window_manager_numerical_skip_json_ws(parse_end);
        const char expected_delimiter = (dirn < 2) ? ',' : ']';
        if (*cursor != expected_delimiter)
          return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
        cursor++;
      } // END LOOP: for dirn over JSON values
      return TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS;
    } // END FUNCTION: time_window_manager_numerical_parse_json_u64_array3

    /**
     * Parse one double array of length three from a trusted JSON section.
     *
     * @param[in] section_begin First byte inside the section object.
     * @param[in] section_end Closing brace of the section object.
     * @param[in] key_prefix Exact key prefix ending in '['.
     * @param[out] values Destination array of length three.
     * @return TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS or TIME_WINDOW_MANAGER_NUMERICAL_ERROR.
     */
    static inline int time_window_manager_numerical_parse_json_f64_array3(
        const char *section_begin,
        const char *section_end,
        const char *key_prefix,
        double values[3]) {
      const char *cursor = strstr(section_begin, key_prefix);
      if (cursor == NULL || cursor >= section_end || values == NULL)
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
      cursor += strlen(key_prefix);

      for (int dirn = 0; dirn < 3; dirn++) {
        cursor = time_window_manager_numerical_skip_json_ws(cursor);
        errno = 0;
        char *parse_end = NULL;
        const double parsed_value = strtod(cursor, &parse_end);
        if (errno != 0 || parse_end == cursor || parse_end > section_end ||
            !isfinite(parsed_value)) {
          return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
        } // END IF: JSON value parse invalid
        values[dirn] = parsed_value;
        cursor = time_window_manager_numerical_skip_json_ws(parse_end);
        const char expected_delimiter = (dirn < 2) ? ',' : ']';
        if (*cursor != expected_delimiter)
          return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
        cursor++;
      } // END LOOP: for dirn over JSON values
      return TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS;
    } // END FUNCTION: time_window_manager_numerical_parse_json_f64_array3

    /**
     * Load first-slice grid metadata from the trusted JSON metadata block.
     *
     * @param[in,out] ntwm Numerical time-window manager.
     * @return TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS or TIME_WINDOW_MANAGER_NUMERICAL_ERROR.
     */
    static inline int time_window_manager_numerical_load_grid_metadata(
        NumericalTimeWindowManager *ntwm) {
      if (ntwm == NULL || ntwm->fd < 0 ||
          ntwm->metadata_bytes == 0ULL ||
          ntwm->metadata_bytes > (uint64_t)(SIZE_MAX - 1U)) {
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
      } // END IF: metadata block dimensions invalid

      const size_t buffer_bytes = (size_t)ntwm->metadata_bytes + 1U;
      char *metadata_buffer = (char *)malloc(buffer_bytes);
      if (metadata_buffer == NULL)
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;

      if (time_window_manager_numerical_read_exact_at(
              ntwm->fd, metadata_buffer, (size_t)ntwm->metadata_bytes,
              ntwm->metadata_offset) != TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS) {
        free(metadata_buffer);
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
      } // END IF: JSON metadata block unavailable
      metadata_buffer[ntwm->metadata_bytes] = '\0';

      const char *section_begin = NULL;
      const char *section_end = NULL;
      if (time_window_manager_numerical_find_json_section(
              metadata_buffer, (size_t)ntwm->metadata_bytes,
              "\"first_slice_grid_metadata\":{",
              &section_begin, &section_end) !=
          TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS) {
        free(metadata_buffer);
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
      } // END IF: first-slice grid metadata was missing

      uint64_t nghosts = 0ULL;
      if (time_window_manager_numerical_parse_json_u64(
              section_begin, section_end, "\"NGHOSTS\":", &nghosts) !=
          TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS ||
          nghosts > (uint64_t)UINT32_MAX) {
        free(metadata_buffer);
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
      } // END IF: first-slice NGHOSTS metadata was invalid
      ntwm->nghosts = (uint32_t)nghosts;

      if (time_window_manager_numerical_parse_json_u64_array3(
              section_begin, section_end, "\"Nxx\":[", ntwm->Nxx) !=
          TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS ||
          time_window_manager_numerical_parse_json_u64_array3(
              section_begin, section_end, "\"Nxx_plus_2NGHOSTS\":[",
              ntwm->Nxx_plus_2NGHOSTS) !=
              TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS ||
          time_window_manager_numerical_parse_json_f64_array3(
              section_begin, section_end, "\"dxx\":[", ntwm->dxx) !=
              TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS ||
          time_window_manager_numerical_parse_json_f64_array3(
              section_begin, section_end, "\"invdxx\":[", ntwm->invdxx) !=
              TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS ||
          time_window_manager_numerical_parse_json_f64_array3(
              section_begin, section_end, "\"xxmin\":[", ntwm->xxmin) !=
              TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS ||
          time_window_manager_numerical_parse_json_f64_array3(
              section_begin, section_end, "\"xxmax\":[", ntwm->xxmax) !=
              TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS ||
          time_window_manager_numerical_parse_json_f64_array3(
              section_begin, section_end, "\"cart_origin\":[", ntwm->cart_origin) !=
              TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS) {
        free(metadata_buffer);
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
      } // END IF: first-slice metadata invalid

      free(metadata_buffer);
      return TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS;
    } // END FUNCTION: time_window_manager_numerical_load_grid_metadata

    /**
     * Cache and validate the slice table fields needed for interpolation.
     *
     * @param[in,out] ntwm Numerical time-window manager.
     * @param expected_point_record_count Required number of grid-point records per slice.
     * @param expected_point_record_bytes Required size in bytes of one grid-point record.
     * @return TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS or TIME_WINDOW_MANAGER_NUMERICAL_ERROR.
     */
    static inline int time_window_manager_numerical_load_and_validate_slice_table(
        NumericalTimeWindowManager *ntwm,
        const uint64_t expected_point_record_count,
        const uint64_t expected_point_record_bytes) {
      unsigned char entry_bytes[TIME_WINDOW_MANAGER_NUMERICAL_SLICE_TABLE_ENTRY_BYTES];
      double *slice_times = NULL;
      uint64_t *slice_payload_offsets = NULL;
      uint64_t *slice_payload_bytes = NULL;
      double previous_time = 0.0;
      uint64_t previous_payload_end = 0ULL;

      if (ntwm == NULL || ntwm->fd < 0 ||
          ntwm->num_time_slices < (uint64_t)ntwm->temporal_interp_num_points ||
          ntwm->slice_times != NULL ||
          ntwm->num_time_slices > (uint64_t)(SIZE_MAX / sizeof(double)) ||
          ntwm->num_time_slices > (uint64_t)(SIZE_MAX / sizeof(uint64_t))) {
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
      } // END IF: slice-table cache prerequisites invalid

      slice_times = (double *)malloc((size_t)ntwm->num_time_slices * sizeof(double));
      slice_payload_offsets =
          (uint64_t *)malloc((size_t)ntwm->num_time_slices * sizeof(uint64_t));
      slice_payload_bytes =
          (uint64_t *)malloc((size_t)ntwm->num_time_slices * sizeof(uint64_t));
      if (slice_times == NULL || slice_payload_offsets == NULL ||
          slice_payload_bytes == NULL) {
        free(slice_times);
        free(slice_payload_offsets);
        free(slice_payload_bytes);
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
      } // END IF: slice-table cache allocation failed

      for (uint64_t slice_index = 0ULL; slice_index < ntwm->num_time_slices; slice_index++) {
        const uint64_t entry_offset =
            ntwm->slice_table_offset + slice_index * ntwm->slice_table_entry_bytes;
        if (time_window_manager_numerical_read_exact_at(
                ntwm->fd, entry_bytes,
                (size_t)TIME_WINDOW_MANAGER_NUMERICAL_SLICE_TABLE_ENTRY_BYTES,
                entry_offset) != TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS) {
          free(slice_times);
          free(slice_payload_offsets);
          free(slice_payload_bytes);
          return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
        } // END IF: slice-table entry unavailable

        const double this_time = time_window_manager_numerical_load_f64(
            entry_bytes + TIME_WINDOW_MANAGER_NUMERICAL_SLICE_ENTRY_TIME);
        const uint64_t payload_offset = time_window_manager_numerical_load_u64(
            entry_bytes + TIME_WINDOW_MANAGER_NUMERICAL_SLICE_ENTRY_PAYLOAD_OFFSET);
        const uint64_t payload_bytes = time_window_manager_numerical_load_u64(
            entry_bytes + TIME_WINDOW_MANAGER_NUMERICAL_SLICE_ENTRY_PAYLOAD_BYTES);
        const uint64_t point_record_count = time_window_manager_numerical_load_u64(
            entry_bytes + TIME_WINDOW_MANAGER_NUMERICAL_SLICE_ENTRY_POINT_RECORD_COUNT);
        const uint64_t point_record_bytes = time_window_manager_numerical_load_u64(
            entry_bytes + TIME_WINDOW_MANAGER_NUMERICAL_SLICE_ENTRY_POINT_RECORD_BYTES);

        if (!isfinite(this_time) ||
            point_record_count == 0ULL ||
            point_record_bytes != expected_point_record_bytes ||
            point_record_count != expected_point_record_count ||
            payload_bytes == 0ULL ||
            payload_offset < ntwm->first_payload_offset ||
            payload_offset % ntwm->alignment_bytes != 0ULL) {
          free(slice_times);
          free(slice_payload_offsets);
          free(slice_payload_bytes);
          return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
        } // END IF: slice-table entry invalid
        if (point_record_count > UINT64_MAX / point_record_bytes ||
            payload_bytes != point_record_count * point_record_bytes) {
          free(slice_times);
          free(slice_payload_offsets);
          free(slice_payload_bytes);
          return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
        } // END IF: wrong slice byte count
        if (payload_offset > ntwm->total_file_bytes - payload_bytes) {
          free(slice_times);
          free(slice_payload_offsets);
          free(slice_payload_bytes);
          return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
        } // END IF: slice exceeds file bounds
        if (slice_index == 0ULL) {
          if (payload_offset != ntwm->first_payload_offset) {
            free(slice_times);
            free(slice_payload_offsets);
            free(slice_payload_bytes);
            return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
          } // END IF: first slice-table entry mismatched
        } else {
          const double slice_dt = this_time - previous_time;
          if (!isfinite(slice_dt) || slice_dt <= 0.0 ||
              payload_offset < previous_payload_end) {
            free(slice_times);
            free(slice_payload_offsets);
            free(slice_payload_bytes);
            return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
          } // END IF: slice times or offsets invalid
        } // END ELSE: additional slices allow monotonicity checks

        slice_times[slice_index] = this_time;
        slice_payload_offsets[slice_index] = payload_offset;
        slice_payload_bytes[slice_index] = payload_bytes;
        previous_time = this_time;
        previous_payload_end = payload_offset + payload_bytes;
      } // END LOOP: for slice_index over slices

      if (!isfinite(slice_times[0]) ||
          !isfinite(slice_times[ntwm->num_time_slices - 1ULL]) ||
          (ntwm->num_time_slices > 1ULL &&
           slice_times[ntwm->num_time_slices - 1ULL] <= slice_times[0]) ||
          previous_payload_end != ntwm->total_file_bytes) {
        free(slice_times);
        free(slice_payload_offsets);
        free(slice_payload_bytes);
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
      } // END IF: cached slice-table summary invalid

      ntwm->slice_times = slice_times;
      ntwm->slice_payload_offsets = slice_payload_offsets;
      ntwm->slice_payload_bytes = slice_payload_bytes;
      return TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS;
    } // END FUNCTION: time_window_manager_numerical_load_and_validate_slice_table

    /**
     * Return the first slice index whose cached time is not less than target_time.
     *
     * @param[in] ntwm Numerical time-window manager with cached exact slice times.
     * @param target_time Physical coordinate time to bracket.
     * @return Lower-bound slice index in [0, num_time_slices].
     */
    static inline NUMERICAL_GEOMETRY_HD uint64_t time_window_manager_numerical_lower_bound_slice_time(
        const NumericalTimeWindowManager *ntwm,
        const double target_time) {
      uint64_t first = 0ULL;
      uint64_t last = ntwm->num_time_slices;

      while (first < last) {
        const uint64_t mid = first + (last - first) / 2ULL;
        if (ntwm->slice_times[mid] < target_time) {
          first = mid + 1ULL;
        } else {
          last = mid;
        } // END ELSE: lower-bound upper index updated
      } // END WHILE: binary search over cached times
      return first;
    } // END FUNCTION: time_window_manager_numerical_lower_bound_slice_time

    /**
     * Return the first slice index whose cached time is greater than target_time.
     *
     * @param[in] ntwm Numerical time-window manager with cached exact slice times.
     * @param target_time Physical coordinate time to bracket.
     * @return Upper-bound slice index in [0, num_time_slices].
     */
    static inline uint64_t time_window_manager_numerical_upper_bound_slice_time(
        const NumericalTimeWindowManager *ntwm,
        const double target_time) {
      uint64_t first = 0ULL;
      uint64_t last = ntwm->num_time_slices;

      while (first < last) {
        const uint64_t mid = first + (last - first) / 2ULL;
        if (ntwm->slice_times[mid] <= target_time) {
          first = mid + 1ULL;
        } else {
          last = mid;
        } // END ELSE: upper-bound upper index updated
      } // END WHILE: binary search over cached times
      return first;
    } // END FUNCTION: time_window_manager_numerical_upper_bound_slice_time

    /**
     * Return the final slice index selected by the debugging time-slice stride.
     *
     * @param[in] ntwm Numerical time-window manager with a validated stride.
     * @return Final selected stored slice index.
     */
    static inline NUMERICAL_GEOMETRY_HD uint64_t time_window_manager_numerical_final_selected_slice(
        const NumericalTimeWindowManager *ntwm) {
      return ((ntwm->num_time_slices - 1ULL) / ntwm->time_slice_stride) *
          ntwm->time_slice_stride;
    } // END FUNCTION: time_window_manager_numerical_final_selected_slice

    /**
     * Return the selected slice index nearest to one physical target time.
     *
     * @param[in] ntwm Numerical time-window manager with cached exact slice times.
     * @param target_time Physical coordinate time to bracket.
     * @return Nearest selected stored slice index.
     */
    static inline NUMERICAL_GEOMETRY_HD uint64_t time_window_manager_numerical_nearest_selected_slice_for_time(
        const NumericalTimeWindowManager *ntwm,
        const double target_time) {
      const uint64_t right =
          time_window_manager_numerical_lower_bound_slice_time(ntwm, target_time);
      const uint64_t final_selected_slice =
          time_window_manager_numerical_final_selected_slice(ntwm);

      if (right == 0ULL)
        return 0ULL;
      if (right >= ntwm->num_time_slices)
        return final_selected_slice;

      uint64_t right_selected_slice =
          (right / ntwm->time_slice_stride) * ntwm->time_slice_stride;
      if (right_selected_slice < right) {
        if (right_selected_slice >= final_selected_slice)
          return final_selected_slice;
        right_selected_slice += ntwm->time_slice_stride;
      } // END IF: selected slice aligned upward

      if (right_selected_slice == 0ULL)
        return 0ULL;

      const uint64_t left_selected_slice =
          right_selected_slice - ntwm->time_slice_stride;
      const double dt_right =
          fabs(ntwm->slice_times[right_selected_slice] - target_time);
      const double dt_left =
          fabs(target_time - ntwm->slice_times[left_selected_slice]);
      if (dt_left <= dt_right)
        return left_selected_slice;
      return right_selected_slice;
    } // END FUNCTION: time_window_manager_numerical_nearest_selected_slice_for_time

    //==========================================
    // NUMERICAL WINDOW LIFETIME MANAGEMENT
    //==========================================
    /**
     * Compute a coordinate-time step limit from the retained time-node gaps.
     *
     * @param[in] ntwm Initialized numerical time-window manager.
     * @return Conservative positive span, zero for one-node sampling, or NAN.
     */
    static inline double time_window_manager_numerical_temporal_step_limit(
        const NumericalTimeWindowManager *ntwm) {
    #if NUMERICAL_INTERPOLATION_HERMITE
      // The RKF45 controller retains the mapped-window step limit. Hermite
      // evaluates each stage in its own time interval within that window.
      (void)ntwm;
      return 0.0;
    #else
      if (ntwm->temporal_interp_half_width == 0)
        return 0.0;
      double spacing = ntwm->dt_numerical_spacetime_data *
                       (double)ntwm->time_slice_stride;
      const uint64_t last =
          time_window_manager_numerical_final_selected_slice(ntwm);
      for (uint64_t left = 0ULL; left < last;
           left += ntwm->time_slice_stride) {
        const double gap =
            ntwm->slice_times[left + ntwm->time_slice_stride] -
            ntwm->slice_times[left];
        if (!(gap > 0.0) || !isfinite(gap))
          return NAN;
        spacing = fmin(spacing, gap);
      } // END LOOP: retained time-node gaps
      // Include the joins between actual endpoint nodes and synthetic nodes.
      const double nominal_spacing = ntwm->dt_numerical_spacetime_data *
                                     (double)ntwm->time_slice_stride;
      const uint64_t retained_intervals = last / ntwm->time_slice_stride;
      for (uint64_t offset = 0ULL;
           offset < (uint64_t)ntwm->temporal_interp_half_width &&
           offset <= retained_intervals; ++offset) {
        const uint64_t lower_center = offset * ntwm->time_slice_stride;
        const uint64_t upper_center = last - lower_center;
        const double lower_gap = ntwm->slice_times[0] -
            (ntwm->slice_times[lower_center] -
             (double)(offset + 1ULL) * nominal_spacing);
        const double upper_gap =
            ntwm->slice_times[upper_center] +
            (double)(offset + 1ULL) * nominal_spacing -
            ntwm->slice_times[last];
        if (!(lower_gap > 0.0) || !(upper_gap > 0.0) ||
            !isfinite(lower_gap) || !isfinite(upper_gap))
          return NAN;
        spacing = fmin(spacing, fmin(lower_gap, upper_gap));
      } // END LOOP: synthetic endpoint joins
      const double span =
          (2.0 * (double)ntwm->temporal_interp_half_width - 1.0) * spacing;
      return span > 0.0 && isfinite(span) ? nextafter(span, 0.0) : NAN;
    #endif
    } // END FUNCTION: temporal step limit


    /**
     * Return a retained or synthetic node time relative to a selected center.
     *
     * @param[in] ntwm Initialized numerical time-window manager.
     * @param center Retained global center index.
     * @param offset Signed offset in retained nodes.
     * @return Actual stored time, or synthetic endpoint time.
     */
    static inline double time_window_manager_numerical_temporal_node_time(
        const NumericalTimeWindowManager *ntwm,
        const uint64_t center,
        const int offset) {
      const uint64_t last =
          time_window_manager_numerical_final_selected_slice(ntwm);
      if (offset < 0) {
        const uint64_t count = (uint64_t)(-offset);
        if (count <= center / ntwm->time_slice_stride)
          return ntwm->slice_times[center - count * ntwm->time_slice_stride];
      } else { // END IF: lower temporal node
        const uint64_t count = (uint64_t)offset;
        if (count <= (last - center) / ntwm->time_slice_stride)
          return ntwm->slice_times[center + count * ntwm->time_slice_stride];
      } // END ELSE: upper temporal node
      return ntwm->slice_times[center] +
             (double)offset * ntwm->dt_numerical_spacetime_data *
             (double)ntwm->time_slice_stride;
    } // END FUNCTION: temporal node time

    /**
     * Reset a numerical time-window manager to an inert state.
     *
     * @param[in,out] ntwm Numerical time-window manager to reset.
     */
    static inline void time_window_manager_numerical_set_inert(NumericalTimeWindowManager *ntwm) {
      ntwm->fd = -1;
      ntwm->page_size = 0;
      ntwm->alignment_bytes = 0ULL;
      ntwm->metadata_offset = 0ULL;
      ntwm->metadata_bytes = 0ULL;
      ntwm->num_time_slices = 0ULL;
      ntwm->slice_table_offset = 0ULL;
      ntwm->slice_table_entry_bytes = 0ULL;
      ntwm->first_payload_offset = 0ULL;
      ntwm->payload_bytes_total = 0ULL;
      ntwm->total_file_bytes = 0ULL;
      ntwm->nghosts = 0U;
      for (int dirn = 0; dirn < 3; dirn++) {
        ntwm->Nxx[dirn] = 0ULL;
        ntwm->Nxx_plus_2NGHOSTS[dirn] = 0ULL;
        ntwm->dxx[dirn] = 0.0;
        ntwm->invdxx[dirn] = 0.0;
        ntwm->xxmin[dirn] = 0.0;
        ntwm->xxmax[dirn] = 0.0;
        ntwm->cart_origin[dirn] = 0.0;
      } // END LOOP: stored grid dimensions
      ntwm->slice_times = NULL;
      ntwm->slice_payload_offsets = NULL;
      ntwm->slice_payload_bytes = NULL;
      ntwm->time_slice_stride = 0ULL;
      ntwm->temporal_interp_half_width = 0;
      ntwm->temporal_interp_num_points = 0;
      ntwm->max_backward_dt_lookahead = 0.0;
      ntwm->dt_numerical_spacetime_data = 0.0;
      ntwm->spatial_mask_threshold = 0.0;
#if NUMERICAL_INTERPOLATION_HERMITE && !NUMERICAL_CUDA_HERMITE
      ntwm->adm_planes = NULL;
#endif
      ntwm->prepare_spatial_outlier_flags = false;
      ntwm->spatial_outlier_flags = NULL;
      ntwm->mapped_first_slice = 0ULL;
      ntwm->mapped_last_slice_exclusive = 0ULL;
      ntwm->mapped_file_offset = 0ULL;
      ntwm->mapped_length_bytes = 0U;
      ntwm->mapped_base = NULL;
#if NUMERICAL_CUDA_HERMITE
      ntwm->device_slice_grids = NULL;
#endif
    } // END FUNCTION: time_window_manager_numerical_set_inert

    /**
     * Close the active mmap window.
     *
     * @param[in,out] ntwm Numerical time-window manager.
     */
    static inline void time_window_manager_numerical_close_mmap(NumericalTimeWindowManager *ntwm) {
      if (ntwm->mapped_base != NULL)
        munmap((void *)ntwm->mapped_base, ntwm->mapped_length_bytes);
      ntwm->mapped_first_slice = 0ULL;
      ntwm->mapped_last_slice_exclusive = 0ULL;
      ntwm->mapped_file_offset = 0ULL;
      ntwm->mapped_length_bytes = 0U;
      ntwm->mapped_base = NULL;
    } // END FUNCTION: time_window_manager_numerical_close_mmap

    static inline void time_window_manager_numerical_free_outlier_flags(NumericalTimeWindowManager *ntwm) {
      if (ntwm->spatial_outlier_flags != NULL) {
        for (uint64_t s = 0; s < ntwm->num_time_slices; ++s)
          free(ntwm->spatial_outlier_flags[s]);
        free(ntwm->spatial_outlier_flags);
        ntwm->spatial_outlier_flags = NULL;
      } // END IF: release stored outlier flags
    } // END FUNCTION: release outlier flag storage

    /**
     * Unmap the slices, free the slice tables and flags, and close the file.
     *
     * @param[in,out] ntwm Numerical time-window manager.
     */
    static inline void time_window_manager_numerical_free(NumericalTimeWindowManager *ntwm) {
      time_window_manager_numerical_close_mmap(ntwm);
      time_window_manager_numerical_free_outlier_flags(ntwm);
#if NUMERICAL_INTERPOLATION_HERMITE && !NUMERICAL_CUDA_HERMITE
      if (ntwm->adm_planes != NULL) {
        for (uint64_t i = 0; i < ntwm->num_time_slices; ++i)
          free(ntwm->adm_planes[i]);
        free(ntwm->adm_planes);
      } // END IF: release cached reference planes
#endif
      if (ntwm->slice_times != NULL)
        free(ntwm->slice_times);
      if (ntwm->slice_payload_offsets != NULL)
        free(ntwm->slice_payload_offsets);
      if (ntwm->slice_payload_bytes != NULL)
        free(ntwm->slice_payload_bytes);
      if (ntwm->fd >= 0)
        close(ntwm->fd);
      time_window_manager_numerical_set_inert(ntwm);
    } // END FUNCTION: time_window_manager_numerical_free

    /**
     * Copy combined-file grid metadata into a runtime params_struct.
     *
     * Only the grid fields serialized by the numerical-data writer are
     * overwritten here. Parameters set by the caller and unrelated to
     * the numerical dataset geometry remains untouched.
     *
     * @param[in] ntwm Initialized numerical time-window manager.
     * @param[out] params Destination params_struct to populate.
     * @return TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS or TIME_WINDOW_MANAGER_NUMERICAL_ERROR.
     */
    static inline int time_window_manager_numerical_apply_metadata_to_params(
        const NumericalTimeWindowManager *ntwm,
        params_struct *restrict params) {
      if (ntwm == NULL || params == NULL)
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
      if (ntwm->nghosts > (uint32_t)INT_MAX)
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
      params->numerical_spacetime_nghosts = (int)ntwm->nghosts;
      for (int dirn = 0; dirn < 3; dirn++) {
        if (ntwm->Nxx[dirn] > (uint64_t)INT_MAX ||
            ntwm->Nxx_plus_2NGHOSTS[dirn] > (uint64_t)INT_MAX)
          return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
      } // END LOOP: integer grid dimensions

      params->Nxx0 = (int)ntwm->Nxx[0];
      params->Nxx1 = (int)ntwm->Nxx[1];
      params->Nxx2 = (int)ntwm->Nxx[2];
      params->Nxx_plus_2NGHOSTS0 = (int)ntwm->Nxx_plus_2NGHOSTS[0];
      params->Nxx_plus_2NGHOSTS1 = (int)ntwm->Nxx_plus_2NGHOSTS[1];
      params->Nxx_plus_2NGHOSTS2 = (int)ntwm->Nxx_plus_2NGHOSTS[2];
      params->xxmin0 = (REAL)ntwm->xxmin[0];
      params->xxmin1 = (REAL)ntwm->xxmin[1];
      params->xxmin2 = (REAL)ntwm->xxmin[2];
      params->xxmax0 = (REAL)ntwm->xxmax[0];
      params->xxmax1 = (REAL)ntwm->xxmax[1];
      params->xxmax2 = (REAL)ntwm->xxmax[2];
      params->dxx0 = (REAL)ntwm->dxx[0];
      params->dxx1 = (REAL)ntwm->dxx[1];
      params->dxx2 = (REAL)ntwm->dxx[2];
      params->invdxx0 = (REAL)ntwm->invdxx[0];
      params->invdxx1 = (REAL)ntwm->invdxx[1];
      params->invdxx2 = (REAL)ntwm->invdxx[2];
      params->Cart_originx = (REAL)ntwm->cart_origin[0];
      params->Cart_originy = (REAL)ntwm->cart_origin[1];
      params->Cart_originz = (REAL)ntwm->cart_origin[2];
      return TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS;
    } // END FUNCTION: time_window_manager_numerical_apply_metadata_to_params

    /**
     * Validate startup probe stencils against the mapped grid metadata.
     *
     * @param[in] ntwm Initialized numerical time-window manager.
     * @param[in] commondata Common runtime parameters.
     * @param[in] params Metadata-fed coordinate parameters.
     * @param[in] observer_position Cartesian observer/initial-photon position.
     * @param[in] observer_parameter_names Parameter names for that position.
     * @return TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS or TIME_WINDOW_MANAGER_NUMERICAL_ERROR.
     */
    static inline int time_window_manager_numerical_validate_startup_domain(
        const NumericalTimeWindowManager *ntwm,
        const commondata_struct *restrict commondata,
        const params_struct *restrict params,
        const REAL observer_position[3],
        const char *observer_parameter_names) {
      if (ntwm == NULL || commondata == NULL || params == NULL ||
          observer_position == NULL || observer_parameter_names == NULL)
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;

    #if NUMERICAL_INTERPOLATION_HERMITE
      const int spatial_half_width = 0;
    #else
      const int spatial_half_width =
          commondata->numerical_spacetime_spatial_interp_half_width;
    #endif

      if (!isfinite(commondata->r_escape) || commondata->r_escape <= 0.0) {
        fprintf(stderr,
                "ERROR: r_escape must be finite and positive for numerical "
                "startup validation. Set r_escape in the generated .par file.\n");
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
      } // END IF: r_escape was invalid

      const REAL probe_points[4][3] = {
          {observer_position[0], observer_position[1], observer_position[2]},
          {(REAL)commondata->r_escape, (REAL)0.0, (REAL)0.0},
          {(REAL)0.0, (REAL)commondata->r_escape, (REAL)0.0},
          {(REAL)0.0, (REAL)0.0, (REAL)commondata->r_escape}};
      const char *probe_names[4] = {
          "observer", "r_escape x-axis", "r_escape y-axis", "r_escape z-axis"};

      // The reduced-phi interpolator uses stored phi planes; only rho and z
      // require a spatial Lagrange stencil check.
      const int interpolated_native_dims[2] = {0, 2};
      for (int probe_idx = 0; probe_idx < 4; probe_idx++) {
        if (!time_window_manager_numerical_contains_cartesian_point(params, probe_points[probe_idx])) {
          fprintf(stderr, "ERROR: numerical startup %s probe is outside the physical grid. Set %s in the generated .par file.\n",
                  probe_names[probe_idx],
                  probe_idx == 0 ? observer_parameter_names : "r_escape");
          return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
        } // END IF: probe outside physical grid

        REAL xx[3];
        int center_idx[3];
        Cart_to_xx_and_nearest_i0i1i2_assume_valid__rfm__SinhCylindricalv2n2(
            params, probe_points[probe_idx], xx, center_idx);
        for (int dirn = 0; dirn < 3; dirn++) {
          if (!isfinite((double)xx[dirn])) {
            fprintf(stderr,
                    "ERROR: numerical startup %s probe produced a nonfinite "
                    "native coordinate.\n       Parameter: %s.\n",
                    probe_names[probe_idx],
                    probe_idx == 0 ? observer_parameter_names : "r_escape");
            return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
          } // END IF: native coordinate was nonfinite
        } // END LOOP: for dirn over native probes

        for (int interp_dim_idx = 0; interp_dim_idx < 2; interp_dim_idx++) {
          const int dirn = interpolated_native_dims[interp_dim_idx];
          const long long center = (long long)center_idx[dirn];
          const long long stencil_low = center - (long long)spatial_half_width;
          const long long stencil_high = center + (long long)spatial_half_width;
          if (stencil_low < 0LL ||
              stencil_high >= (long long)ntwm->Nxx_plus_2NGHOSTS[dirn]) {
            const char *parameter_names =
                probe_idx == 0 ? observer_parameter_names : "r_escape";
            fprintf(stderr,
                    "ERROR: numerical startup %s probe requires native stencil "
                    "[%lld, %lld] on dimension %d, outside the full logical "
                    "grid [0, %llu). Set %s in the generated .par file, or "
                    "regenerate the numerical .bin with a larger domain.\n",
                    probe_names[probe_idx],
                    stencil_low,
                    stencil_high,
                    dirn,
                    (unsigned long long)ntwm->Nxx_plus_2NGHOSTS[dirn],
                    parameter_names);
            return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
          } // END IF: startup stencil outside logical grid
        } // END LOOP: interpolated dimensions
      } // END LOOP: for probe_idx over startup probes

      return TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS;
    } // END FUNCTION: startup domain validation

    /**
     * Initialize a trusted-input numerical time-window manager.
     *
     * The caller must call time_window_manager_numerical_set_inert() before
     * the first initialization. Reinitialization releases the old mapping and
     * file before opening the replacement container.
     *
     * @param[in,out] ntwm Numerical time-window manager.
     * @param[in] combined_path Path to the combined numerical .bin container.
     * @param[in,out] commondata Common runtime parameters; its
     * t_numerical_initial field is set from the first stored slice time.
{temporal_half_width_doc}     * @param[out] params Optional params_struct updated from the combined-file grid metadata.
     * @return TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS or TIME_WINDOW_MANAGER_NUMERICAL_ERROR.
     *
     * @note The backward-lookahead distance is read from
     * commondata->rkf45_max_delta_t.
     */
    static inline int time_window_manager_numerical_init(
        NumericalTimeWindowManager *ntwm,
        const char *combined_path,
        commondata_struct *restrict commondata,
{temporal_half_width_param}        params_struct *restrict params) {
      unsigned char header_bytes[TIME_WINDOW_MANAGER_NUMERICAL_FIXED_HEADER_BYTES];
      static const unsigned char expected_magic[16] = "{combined_magic}";
      const uint64_t expected_point_record_bytes =
          TIME_WINDOW_MANAGER_NUMERICAL_RT_POINT_RECORD_REAL_COUNT *
          (uint64_t)sizeof(double);
      uint64_t expected_point_record_count = 1ULL;

      if (ntwm == NULL)
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
      time_window_manager_numerical_free(ntwm);
      if (combined_path == NULL || commondata == NULL)
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
    #if NUMERICAL_INTERPOLATION_HERMITE
      if (!valid_hermite_degree(commondata->hermite_spatial_degree) ||
          !valid_hermite_degree(commondata->hermite_temporal_degree)) {
        fprintf(stderr, "ERROR: Hermite spatial and temporal degrees must be 3, 5, or 7.\n");
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
      } // END IF: unsupported Hermite degree
    #else
      if (!isfinite(commondata->numerical_spacetime_spatial_mask_threshold) ||
          commondata->numerical_spacetime_spatial_mask_threshold <= 1.0) {
        fprintf(stderr, "ERROR: numerical_spacetime_spatial_mask_threshold must be finite and greater than one.\n");
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
      } // END IF: spatial mask threshold invalid
      if (temporal_interp_half_width < 0 ||
          temporal_interp_half_width >
              TIME_WINDOW_MANAGER_NUMERICAL_MAX_TEMPORAL_INTERP_HALF_WIDTH)
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
    #endif

      const int numerical_spacetime_time_slice_stride =
          commondata->numerical_spacetime_time_slice_stride;
      if (numerical_spacetime_time_slice_stride < 1)
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
      const double max_backward_dt_lookahead = commondata->rkf45_max_delta_t;
      if (!isfinite(max_backward_dt_lookahead) || max_backward_dt_lookahead < 0.0)
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
      const double dt_numerical_spacetime_data =
          commondata->dt_numerical_spacetime_data;
      if (!isfinite(dt_numerical_spacetime_data) ||
          dt_numerical_spacetime_data <= 0.0) {
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
      } // END IF: synthetic edge spacing invalid

      const long int page_size = sysconf(_SC_PAGESIZE);
      if (page_size <= 0)
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;

      ntwm->fd = open(combined_path, O_RDONLY);
      if (ntwm->fd < 0)
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;

    #if NUMERICAL_INTERPOLATION_HERMITE
      const int temporal_degree = commondata->hermite_temporal_degree;
      ntwm->temporal_interp_num_points = temporal_degree + 2;
    #else
      ntwm->temporal_interp_half_width = temporal_interp_half_width;
      ntwm->temporal_interp_num_points = 2 * temporal_interp_half_width + 1;
      ntwm->spatial_mask_threshold = commondata->numerical_spacetime_spatial_mask_threshold;
    #endif
      ntwm->time_slice_stride =
          (uint64_t)numerical_spacetime_time_slice_stride;
      ntwm->max_backward_dt_lookahead = max_backward_dt_lookahead;
      ntwm->dt_numerical_spacetime_data = dt_numerical_spacetime_data;
      ntwm->page_size = page_size;

      if (time_window_manager_numerical_read_exact_at(
              ntwm->fd, header_bytes,
              (size_t)TIME_WINDOW_MANAGER_NUMERICAL_FIXED_HEADER_BYTES, 0ULL) !=
          TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS) {
        time_window_manager_numerical_free(ntwm);
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
      } // END IF: fixed header read failed

      const uint64_t fixed_header_bytes = time_window_manager_numerical_load_u64(
          header_bytes + TIME_WINDOW_MANAGER_NUMERICAL_HEADER_FIXED_HEADER_BYTES);
      ntwm->alignment_bytes = time_window_manager_numerical_load_u64(
          header_bytes + TIME_WINDOW_MANAGER_NUMERICAL_HEADER_ALIGNMENT_BYTES);
      ntwm->metadata_offset = time_window_manager_numerical_load_u64(
          header_bytes + TIME_WINDOW_MANAGER_NUMERICAL_HEADER_METADATA_OFFSET);
      ntwm->metadata_bytes = time_window_manager_numerical_load_u64(
          header_bytes + TIME_WINDOW_MANAGER_NUMERICAL_HEADER_METADATA_BYTES);
      ntwm->slice_table_offset = time_window_manager_numerical_load_u64(
          header_bytes + TIME_WINDOW_MANAGER_NUMERICAL_HEADER_SLICE_TABLE_OFFSET);
      ntwm->slice_table_entry_bytes = time_window_manager_numerical_load_u64(
          header_bytes + TIME_WINDOW_MANAGER_NUMERICAL_HEADER_SLICE_TABLE_ENTRY_BYTES);
      ntwm->num_time_slices = time_window_manager_numerical_load_u64(
          header_bytes + TIME_WINDOW_MANAGER_NUMERICAL_HEADER_NUM_TIME_SLICES);
      ntwm->first_payload_offset = time_window_manager_numerical_load_u64(
          header_bytes + TIME_WINDOW_MANAGER_NUMERICAL_HEADER_FIRST_PAYLOAD_OFFSET);
      ntwm->payload_bytes_total = time_window_manager_numerical_load_u64(
          header_bytes + TIME_WINDOW_MANAGER_NUMERICAL_HEADER_PAYLOAD_BYTES_TOTAL);
      ntwm->total_file_bytes = time_window_manager_numerical_load_u64(
          header_bytes + TIME_WINDOW_MANAGER_NUMERICAL_HEADER_TOTAL_FILE_BYTES);

      if (ntwm->num_time_slices == 0ULL ||
          ntwm->num_time_slices > (uint64_t)LONG_MAX ||
          ntwm->alignment_bytes == 0ULL ||
          (ntwm->alignment_bytes & (ntwm->alignment_bytes - 1ULL)) != 0ULL ||
          ntwm->metadata_bytes == 0ULL ||
          ntwm->slice_table_entry_bytes != TIME_WINDOW_MANAGER_NUMERICAL_SLICE_TABLE_ENTRY_BYTES ||
          ntwm->payload_bytes_total == 0ULL ||
          fixed_header_bytes != TIME_WINDOW_MANAGER_NUMERICAL_FIXED_HEADER_BYTES ||
          memcmp(header_bytes, expected_magic, sizeof(expected_magic)) != 0) {
        time_window_manager_numerical_free(ntwm);
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
      } // END IF: fixed-header navigation fields invalid
      const uint64_t final_selected_slice =
          time_window_manager_numerical_final_selected_slice(ntwm);
      const uint64_t num_selected_slices =
          final_selected_slice / ntwm->time_slice_stride + 1ULL;
      if (num_selected_slices < (uint64_t)ntwm->temporal_interp_num_points) {
        fprintf(stderr, "ERROR: retained time slices are insufficient for the requested interpolation stencil (%d required).\n",
                ntwm->temporal_interp_num_points);
        time_window_manager_numerical_free(ntwm);
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
      } // END IF: debugging slice selection failed

      const off_t file_size = lseek(ntwm->fd, 0, SEEK_END);
      if (file_size < (off_t)TIME_WINDOW_MANAGER_NUMERICAL_FIXED_HEADER_BYTES) {
        time_window_manager_numerical_free(ntwm);
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
      } // END IF: combined container size invalid
      const uint64_t file_size_bytes = (uint64_t)file_size;
      if (file_size_bytes != ntwm->total_file_bytes) {
        time_window_manager_numerical_free(ntwm);
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
      } // END IF: on-disk file size mismatched

      if (ntwm->metadata_offset < fixed_header_bytes ||
          ntwm->metadata_offset > ntwm->total_file_bytes - ntwm->metadata_bytes) {
        time_window_manager_numerical_free(ntwm);
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
      } // END IF: metadata block bounds invalid

      if (ntwm->num_time_slices >
          UINT64_MAX / ntwm->slice_table_entry_bytes) {
        time_window_manager_numerical_free(ntwm);
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
      } // END IF: slice-table byte count overflowed
      const uint64_t slice_table_bytes =
          ntwm->num_time_slices * ntwm->slice_table_entry_bytes;
      const uint64_t metadata_end = ntwm->metadata_offset + ntwm->metadata_bytes;
      if (ntwm->slice_table_offset > UINT64_MAX - slice_table_bytes) {
        time_window_manager_numerical_free(ntwm);
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
      } // END IF: slice-table end offset overflowed
      const uint64_t slice_table_end =
          ntwm->slice_table_offset + slice_table_bytes;
      if (ntwm->slice_table_offset < metadata_end ||
          ntwm->slice_table_offset % ntwm->alignment_bytes != 0ULL ||
          slice_table_end > ntwm->first_payload_offset ||
          slice_table_end > file_size_bytes) {
        time_window_manager_numerical_free(ntwm);
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
      } // END IF: trusted slice table out-of-bounds

      if (ntwm->first_payload_offset < slice_table_end ||
          ntwm->first_payload_offset % ntwm->alignment_bytes != 0ULL ||
          ntwm->first_payload_offset > ntwm->total_file_bytes ||
          ntwm->payload_bytes_total != ntwm->total_file_bytes - ntwm->first_payload_offset) {
        time_window_manager_numerical_free(ntwm);
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
      } // END IF: invalid grid record offsets

      if (time_window_manager_numerical_load_grid_metadata(ntwm) !=
          TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS) {
        time_window_manager_numerical_free(ntwm);
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
      } // END IF: JSON grid metadata unavailable

      for (int dirn = 0; dirn < 3; dirn++) {
        if (ntwm->Nxx[dirn] == 0ULL ||
            ntwm->Nxx_plus_2NGHOSTS[dirn] !=
                ntwm->Nxx[dirn] + 2ULL * (uint64_t)ntwm->nghosts ||
            ntwm->Nxx_plus_2NGHOSTS[dirn] >
                UINT64_MAX / expected_point_record_count ||
            !isfinite(ntwm->dxx[dirn]) || ntwm->dxx[dirn] <= 0.0 ||
            !isfinite(ntwm->invdxx[dirn]) || ntwm->invdxx[dirn] <= 0.0 ||
            !isfinite(ntwm->xxmin[dirn]) || !isfinite(ntwm->xxmax[dirn]) ||
            ntwm->xxmax[dirn] <= ntwm->xxmin[dirn] ||
            !isfinite(ntwm->cart_origin[dirn])) {
          time_window_manager_numerical_free(ntwm);
          return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
        } // END IF: JSON grid metadata invalid
        expected_point_record_count *= ntwm->Nxx_plus_2NGHOSTS[dirn];
      } // END LOOP: for dirn over JSON grid
      if (ntwm->nghosts > (uint32_t)INT_MAX ||
          expected_point_record_count > UINT64_MAX / expected_point_record_bytes) {
        time_window_manager_numerical_free(ntwm);
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
      } // END IF: ghost-zone or record metadata invalid

    #if NUMERICAL_INTERPOLATION_HERMITE
      const uint64_t required_spatial_samples = (uint64_t)(commondata->hermite_spatial_degree + 2);
      if (ntwm->nghosts == 0 || ntwm->Nxx_plus_2NGHOSTS[0] < required_spatial_samples ||
          ntwm->Nxx_plus_2NGHOSTS[2] < required_spatial_samples) {
        fprintf(stderr, "ERROR: spatial Hermite interpolation requires ghost zones and at least %llu samples in each of rho and z.\n",
                (unsigned long long)required_spatial_samples);
        time_window_manager_numerical_free(ntwm);
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
      } // END IF: grid cannot supply requested Hermite
    #else
      const int spatial_half_width =
          commondata->numerical_spacetime_spatial_interp_half_width;
      if (spatial_half_width < 0) {
        fprintf(stderr,
                "ERROR: numerical_spacetime_spatial_interp_half_width=%d is "
                "negative. Set it to a nonnegative spatial half-width in "
                "the generated .par file.\n",
                spatial_half_width);
        time_window_manager_numerical_free(ntwm);
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
      } // END IF: spatial half-width was negative
      if ((long long)spatial_half_width > (long long)ntwm->nghosts) {
        fprintf(stderr,
                "ERROR: numerical_spacetime_spatial_interp_half_width=%d exceeds "
                "NGHOSTS=%u in the numerical .bin. Set "
                "numerical_spacetime_spatial_interp_half_width <= %u in the "
                "generated .par file, or regenerate the .bin with more "
                "ghost zones.\n",
                spatial_half_width,
                (unsigned int)ntwm->nghosts,
                (unsigned int)ntwm->nghosts);
        time_window_manager_numerical_free(ntwm);
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
      } // END IF: spatial half-width exceeded ghost zones
    #endif

      if (time_window_manager_numerical_load_and_validate_slice_table(
              ntwm, expected_point_record_count, expected_point_record_bytes) !=
          TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS) {
        time_window_manager_numerical_free(ntwm);
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
      } // END IF: slice-table validation failed
      if (!isfinite(ntwm->slice_times[0])) {
        fprintf(stderr,
                "ERROR: first stored numerical slice time is not finite; "
                "the combined .bin file is invalid.\n");
        time_window_manager_numerical_free(ntwm);
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
      } // END IF: first slice time nonfinite
      commondata->t_numerical_initial = (REAL)ntwm->slice_times[0];
      const double temporal_step_limit =
          time_window_manager_numerical_temporal_step_limit(ntwm);
      if (!isfinite(temporal_step_limit)) {
        time_window_manager_numerical_free(ntwm);
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
      } // END IF: retained time-node gaps invalid
      commondata->numerical_spacetime_temporal_max_delta_t =
          (REAL)temporal_step_limit;
      if (!isfinite((double)commondata->t_numerical_end) ||
          commondata->t_numerical_initial >= commondata->t_numerical_end) {
        fprintf(stderr,
                "ERROR: authoritative first stored slice time=%e must be "
                "less than t_numerical_end=%e. Set t_numerical_end in the "
                "generated .par file.\n",
                (double)commondata->t_numerical_initial,
                (double)commondata->t_numerical_end);
        time_window_manager_numerical_free(ntwm);
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
      } // END IF: stored time range invalid
      if (params != NULL &&
          time_window_manager_numerical_apply_metadata_to_params(ntwm, params) !=
              TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS) {
        time_window_manager_numerical_free(ntwm);
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
      } // END IF: params_struct population requested
      return TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS;
    } // END FUNCTION: time_window_manager_numerical_init

    //==========================================
    // NUMERICAL WINDOW SLOT RANGE SELECTION
    //==========================================
    /**
     * Compute the conservative mapped time-slice range for one TimeSlotManager slot.
     *
     * @param[in] ntwm Initialized numerical time-window manager.
     * @param[in] tsm Base time-slot manager.
     * @param slot_idx Slot index.
     * @param[out] first_slice First mapped slice, inclusive.
     * @param[out] last_slice_exclusive One past the final mapped slice.
     * @return TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS or TIME_WINDOW_MANAGER_NUMERICAL_ERROR.
     *
     * @note This mapped interval is intentionally wider than the exact slice
     * set requested later by time_window_manager_numerical_stencil_for_center().
     * The upper side covers the centered temporal-interpolation halo above the
     * slot, while the lower side covers both the centered halo and the extra
     * backward-time RKF45 lookahead stored in
     * ntwm->max_backward_dt_lookahead. The selected-slice stride scales the
     * halo in raw slice indices. The contiguous mmap can therefore include
     * skipped slices. Interpolation reads only the slices selected by the
     * stride. The default stride of one selects every slice.
     */
    static inline int time_window_manager_numerical_required_grid_range(
        const NumericalTimeWindowManager *ntwm,
        const TimeSlotManager *tsm,
        const int slot_idx,
        uint64_t *first_slice,
        uint64_t *last_slice_exclusive) {
      if (ntwm == NULL || tsm == NULL || first_slice == NULL ||
          last_slice_exclusive == NULL || ntwm->slice_times == NULL) {
        if (first_slice != NULL)
          *first_slice = 0ULL;
        if (last_slice_exclusive != NULL)
          *last_slice_exclusive = 0ULL;
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
      } // END IF: slot-range query incomplete

      const double t_lower = slot_lower_time(tsm, slot_idx);
      const double t_upper = slot_upper_time(tsm, slot_idx);
      // The mapped query is biased toward lower coordinate time because the
      // photons are evolved backward in time.
      const double query_min = t_lower - ntwm->max_backward_dt_lookahead;
      const double query_max = t_upper;
      if (!isfinite(query_min) || !isfinite(query_max) || query_max < query_min) {
        *first_slice = 0ULL;
        *last_slice_exclusive = 0ULL;
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
      } // END IF: slot query bounds invalid

      const uint64_t left =
          time_window_manager_numerical_lower_bound_slice_time(ntwm, query_min);
      const uint64_t right =
          time_window_manager_numerical_upper_bound_slice_time(ntwm, query_max);
      uint64_t center_first = 0ULL;
      uint64_t center_last = 0ULL;

      if (left == 0ULL) {
        center_first = 0ULL;
      } else if (left >= ntwm->num_time_slices) {
        center_first = ntwm->num_time_slices - 1ULL;
      } else {
        center_first = left - 1ULL;
      } // END ELSE: lower-bound time available

      if (right == 0ULL) {
        center_last = 0ULL;
      } else if (right >= ntwm->num_time_slices) {
        center_last = ntwm->num_time_slices - 1ULL;
      } else {
        center_last = right;
      } // END ELSE: upper-bound time available

      const uint64_t final_selected_slice =
          time_window_manager_numerical_final_selected_slice(ntwm);
      uint64_t selected_center_first =
          (center_first / ntwm->time_slice_stride) * ntwm->time_slice_stride;
      uint64_t selected_center_last =
          (center_last / ntwm->time_slice_stride) * ntwm->time_slice_stride;
      if (selected_center_last < center_last) {
        if (selected_center_last >= final_selected_slice) {
          selected_center_last = final_selected_slice;
        } else {
          selected_center_last += ntwm->time_slice_stride;
        } // END ELSE: higher selected slice retained
      } // END IF: upper slot endpoint required alignment

      // Conceptually, for temporal half-width n, centered interpolation uses
      // 2n + 1 slices. A photon anywhere in the slot may therefore need
      // about n + 1 halo slices outside the queried coordinate-time
      // interval. Since photons evolve backward in time, the queried
      // interval is extended below the slot before the halo is applied.
    #if NUMERICAL_INTERPOLATION_HERMITE
      // At a file boundary an inward-shifted stencil may need width-1
      // retained neighbors on one side of an interval endpoint.
      const uint64_t halo = (uint64_t)(ntwm->temporal_interp_num_points - 1) * ntwm->time_slice_stride;
    #else
      const uint64_t halo = ((uint64_t)ntwm->temporal_interp_half_width + 1ULL) * ntwm->time_slice_stride;
    #endif
      const uint64_t required_first =
          (selected_center_first < halo) ? 0ULL : selected_center_first - halo;
      uint64_t required_last = final_selected_slice;

      if (selected_center_last < final_selected_slice) {
        required_last =
            (halo >= final_selected_slice ||
             selected_center_last > final_selected_slice - halo)
                ? final_selected_slice
                : selected_center_last + halo;
      } // END IF: upper halo endpoint retained

      if (required_last >= ntwm->num_time_slices ||
          required_last < required_first || required_last == UINT64_MAX) {
        *first_slice = 0ULL;
        *last_slice_exclusive = 0ULL;
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
      } // END IF: clipped conservative slot mapping window

      *first_slice = required_first;
      *last_slice_exclusive = required_last + 1ULL;
      return TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS;
    } // END FUNCTION: time_window_manager_numerical_required_grid_range

    #if !NUMERICAL_INTERPOLATION_HERMITE
    static inline int time_window_manager_numerical_prepare_slice_outlier_flags(
        NumericalTimeWindowManager *ntwm, uint64_t slice_index);
    #endif

    /**
     * Map a slot's required time slices and prepare batch outlier flags.
     *
     * @param[in,out] ntwm Numerical time-window manager.
     * @param[in] tsm Base time-slot manager.
     * @param slot_idx Slot index.
     * @return TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS or TIME_WINDOW_MANAGER_NUMERICAL_ERROR.
     *
     * @pre No interpolation reader may hold pointers to mapped grid records
     * or outlier flags during this call.
     */
    static inline int time_window_manager_numerical_mmap_for_slot(
        NumericalTimeWindowManager *ntwm,
        const TimeSlotManager *tsm,
        const int slot_idx) {
      if (ntwm == NULL || tsm == NULL || ntwm->fd < 0 || ntwm->page_size <= 0 ||
          ntwm->slice_times == NULL ||
          ntwm->slice_payload_offsets == NULL ||
          ntwm->slice_payload_bytes == NULL ||
          ntwm->time_slice_stride == 0ULL ||
          ntwm->num_time_slices < (uint64_t)ntwm->temporal_interp_num_points ||
          ntwm->payload_bytes_total == 0ULL ||
          !isfinite(ntwm->slice_times[0]) ||
          !isfinite(ntwm->slice_times[ntwm->num_time_slices - 1ULL]) ||
          (ntwm->num_time_slices > 1ULL &&
           ntwm->slice_times[ntwm->num_time_slices - 1ULL] <=
               ntwm->slice_times[0]))
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;

      uint64_t first_slice = 0ULL;
      uint64_t last_slice_exclusive = 0ULL;
      if (time_window_manager_numerical_required_grid_range(
              ntwm, tsm, slot_idx, &first_slice, &last_slice_exclusive) !=
          TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS)
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;

      if (ntwm->mapped_base != NULL && ntwm->mapped_first_slice == first_slice &&
          ntwm->mapped_last_slice_exclusive == last_slice_exclusive)
        return TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS;

      if (last_slice_exclusive <= first_slice ||
          last_slice_exclusive > ntwm->num_time_slices)
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;

      const uint64_t last_slice = last_slice_exclusive - 1ULL;
      const uint64_t requested_offset = ntwm->slice_payload_offsets[first_slice];
      const uint64_t last_payload_offset = ntwm->slice_payload_offsets[last_slice];
      const uint64_t last_payload_bytes = ntwm->slice_payload_bytes[last_slice];
      if (requested_offset < ntwm->first_payload_offset ||
          last_payload_offset < requested_offset ||
          last_payload_bytes == 0ULL ||
          last_payload_offset > ntwm->total_file_bytes - last_payload_bytes) {
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
      } // END IF: invalid slot file range

      const uint64_t requested_end =
          last_payload_offset + last_payload_bytes;
      const uint64_t page_size = (uint64_t)ntwm->page_size;
      const uint64_t map_offset =
          requested_offset - (requested_offset % page_size);
      if (requested_end <= map_offset)
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
      const uint64_t map_length_u64 = requested_end - map_offset;
      if (map_length_u64 > (uint64_t)SIZE_MAX)
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
      const size_t map_length = (size_t)map_length_u64;

    #if NUMERICAL_INTERPOLATION_HERMITE && !NUMERICAL_CUDA_HERMITE
      if (ntwm->adm_planes != NULL) {
        for (uint64_t i = ntwm->mapped_first_slice; i < ntwm->mapped_last_slice_exclusive; ++i) {
          if (i < first_slice || i >= last_slice_exclusive) {
            free(ntwm->adm_planes[i]);
            ntwm->adm_planes[i] = NULL;
          } // END IF: slice leaves mapped window
        } // END LOOP: retain overlapping ADM planes
      } // END IF: cached reference planes
    #elif !NUMERICAL_INTERPOLATION_HERMITE
      const uint64_t previous_first = ntwm->mapped_first_slice;
      const uint64_t previous_end = ntwm->mapped_last_slice_exclusive;
    #endif
      time_window_manager_numerical_close_mmap(ntwm);
      void *new_mapping = mmap(NULL, map_length, PROT_READ, MAP_PRIVATE, ntwm->fd,
                               (off_t)map_offset);
      if (new_mapping == MAP_FAILED) {
        time_window_manager_numerical_free_outlier_flags(ntwm);
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
      } // END IF: mapping failed

      ntwm->mapped_first_slice = first_slice;
      ntwm->mapped_last_slice_exclusive = last_slice_exclusive;
      ntwm->mapped_file_offset = map_offset;
      ntwm->mapped_length_bytes = map_length;
      ntwm->mapped_base = (const unsigned char *)new_mapping;

    #if !NUMERICAL_INTERPOLATION_HERMITE
      if (ntwm->prepare_spatial_outlier_flags) {
        if (ntwm->spatial_outlier_flags == NULL) {
          ntwm->spatial_outlier_flags = (uint16_t **)calloc(
              (size_t)ntwm->num_time_slices, sizeof(*ntwm->spatial_outlier_flags));
          if (ntwm->spatial_outlier_flags == NULL) {
            time_window_manager_numerical_close_mmap(ntwm);
            return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
          } // END IF: outlier flag table allocation failed
        } // END IF: allocate the slice index table
        for (uint64_t s = previous_first; s < previous_end; ++s) {
          if (s < first_slice || s >= last_slice_exclusive) {
            free(ntwm->spatial_outlier_flags[s]);
            ntwm->spatial_outlier_flags[s] = NULL;
          } // END IF: release unmapped slice flags
        } // END LOOP: keep flags in the overlap
        for (uint64_t s = first_slice; s < last_slice_exclusive; ++s) {
          if (s % ntwm->time_slice_stride == 0ULL && ntwm->spatial_outlier_flags[s] == NULL &&
              time_window_manager_numerical_prepare_slice_outlier_flags(ntwm, s) !=
                  TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS) {
            time_window_manager_numerical_close_mmap(ntwm);
            time_window_manager_numerical_free_outlier_flags(ntwm);
            return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
          } // END IF: slice flag preparation failed
        } // END LOOP: prepare only new selected slices
      } // END IF: prepare flags for batch interpolation
    #endif
      return TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS;
    } // END FUNCTION: time_window_manager_numerical_mmap_for_slot

    /**
     * Return a pointer to one slice's mapped 3D-grid records.
     *
     * @param[in] ntwm Numerical time-window manager.
     * @param slice_index Global slice index.
     * @return Pointer to the slice's grid records, or NULL if unavailable.
     *
     * @pre slice_index is inside the currently mapped window.
     */
    static inline NUMERICAL_GEOMETRY_HD const double *time_window_manager_numerical_grid_ptr(
        const NumericalTimeWindowManager *ntwm,
        const uint64_t slice_index) {
#if NUMERICAL_CUDA_HERMITE && defined(__CUDA_ARCH__)
      if (ntwm != NULL && ntwm->device_slice_grids != NULL)
        return slice_index < ntwm->num_time_slices ? ntwm->device_slice_grids[slice_index] : NULL;
#endif
      if (ntwm == NULL || ntwm->mapped_base == NULL ||
          ntwm->slice_payload_offsets == NULL ||
          ntwm->slice_payload_bytes == NULL ||
          slice_index < ntwm->mapped_first_slice ||
          slice_index >= ntwm->mapped_last_slice_exclusive) {
        return NULL;
      } // END IF: requested slice out-of-bounds

      const uint64_t payload_offset = ntwm->slice_payload_offsets[slice_index];
      const uint64_t payload_bytes = ntwm->slice_payload_bytes[slice_index];
      if (payload_offset < ntwm->mapped_file_offset ||
          payload_bytes == 0ULL ||
          payload_offset > UINT64_MAX - payload_bytes) {
        return NULL;
      } // END IF: invalid slice record offsets
      const uint64_t payload_relative = payload_offset - ntwm->mapped_file_offset;
      if (payload_relative > (uint64_t)ntwm->mapped_length_bytes ||
          payload_bytes > (uint64_t)ntwm->mapped_length_bytes - payload_relative) {
        return NULL;
      } // END IF: slice exceeds mapped bytes
      return (const double *)(ntwm->mapped_base + payload_relative);
    } // END FUNCTION: time_window_manager_numerical_grid_ptr

    #if !NUMERICAL_INTERPOLATION_HERMITE
    // Stencil positions are lower edge, interior, and upper edge on each axis.
    // A separate bit records a nonfinite norm at the node itself.
    enum { NUMERICAL_SPATIAL_OUTLIER_INVALID_NORM = 1U << 9 };

    static inline double time_window_manager_numerical_spatial_metric_norm(const double *g) {
      const double root_two = 1.4142135623730950488;
      return hypot(hypot(hypot(g[4], g[7]), g[9]),
                   hypot(hypot(root_two * g[5], root_two * g[6]), root_two * g[8]));
    } // END FUNCTION: spatial metric Frobenius norm

    /**
     * Compare a spatial metric norm with the median of its stencil neighbors.
     *
     * @param[in] node Address of the central norm in a row-major array.
     * @param row_width Number of rho nodes per row.
     * @param du_min Minimum relative rho index.
     * @param du_max Maximum relative rho index.
     * @param dv_min Minimum relative z index.
     * @param dv_max Maximum relative z index.
     * @param threshold Factor multiplying the median norm.
     * @return True when the central norm strictly exceeds the scaled median.
     */
    static inline bool time_window_manager_numerical_exclude_spatial_node(
        const double *node, ptrdiff_t row_width, int du_min, int du_max,
        int dv_min, int dv_max, double threshold) {
      double neighbors[8];
      int count = 0;
      for (int dv = dv_min; dv <= dv_max; ++dv) {
        for (int du = du_min; du <= du_max; ++du) {
          if (du == 0 && dv == 0) continue;
          const double value = node[dv * row_width + du];
          int pos = count++;
          while (pos > 0 && neighbors[pos - 1] > value) {
            neighbors[pos] = neighbors[pos - 1];
            --pos;
          } // END WHILE: insert neighboring norm
          neighbors[pos] = value;
        } // END LOOP: rho neighbors
      } // END LOOP: z neighbors
      const double median = count % 2 ? neighbors[count / 2]
          : 0.5 * neighbors[count / 2 - 1] + 0.5 * neighbors[count / 2];
      return *node > threshold * median;
    } // END FUNCTION: apply spatial norm threshold

    /**
     * Compute spatial outlier flags for both stored azimuthal planes of a slice.
     *
     * Each flag compares the node with the neighbors it has at a corner,
     * edge, or interior position in a spatial interpolation stencil.
     *
     * @param[in,out] ntwm Mapped grid and per-slice outlier flag arrays.
     * @param slice_index Index of the stored slice in the combined file.
     * @return TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS or TIME_WINDOW_MANAGER_NUMERICAL_ERROR.
     */
    static inline int time_window_manager_numerical_prepare_slice_outlier_flags(
        NumericalTimeWindowManager *ntwm, uint64_t slice_index) {
      const double *slice = time_window_manager_numerical_grid_ptr(ntwm, slice_index);
      if (slice == NULL) return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;

      const size_t nr = (size_t)ntwm->Nxx_plus_2NGHOSTS[0];
      const size_t nphi = (size_t)ntwm->Nxx_plus_2NGHOSTS[1];
      const size_t nz = (size_t)ntwm->Nxx_plus_2NGHOSTS[2];
      const size_t plane_size = nr * nz;
      const double threshold = ntwm->spatial_mask_threshold;
      uint16_t *flags = (uint16_t *)calloc(2 * plane_size, sizeof(*flags));
      double *norms = (double *)malloc(plane_size * sizeof(*norms));
      if (flags == NULL || norms == NULL) {
        free(flags);
        free(norms);
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
      } // END IF: slice workspace allocation failed

      for (size_t plane = 0; plane < 2; ++plane) {
        for (size_t z = 0; z < nz; ++z) {
          const size_t row = nr * (ntwm->nghosts + plane + nphi * z);
          for (size_t r = 0; r < nr; ++r) {
            const double *g = slice +
                (row + r) * TIME_WINDOW_MANAGER_NUMERICAL_RT_POINT_RECORD_REAL_COUNT + 3;
            norms[z * nr + r] = time_window_manager_numerical_spatial_metric_norm(g);
          } // END LOOP: rho nodes
        } // END LOOP: norms on one stored plane

        for (size_t z = 0; z < nz; ++z) {
          const int dz_min = z == 0 ? 0 : -1;
          const int dz_max = z + 1 == nz ? 0 : 1;
          for (size_t r = 0; r < nr; ++r) {
            const double *node = norms + z * nr + r;
            uint16_t *bits = flags + plane * plane_size + z * nr + r;
            if (!isfinite(*node)) {
              *bits = NUMERICAL_SPATIAL_OUTLIER_INVALID_NORM;
              continue;
            } // END IF: flag nonfinite metric norm
            const int dr_min = r == 0 ? 0 : -1;
            const int dr_max = r + 1 == nr ? 0 : 1;
            double minimum = INFINITY;
            for (int dz = dz_min; dz <= dz_max; ++dz) {
              for (int dr = dr_min; dr <= dr_max; ++dr) {
                if (dr == 0 && dz == 0) continue;
                const double neighbor = node[dz * (ptrdiff_t)nr + dr];
                if (neighbor < minimum) minimum = neighbor;
              } // END LOOP: neighboring rho nodes
            } // END LOOP: minimum over the stored neighbors
            // Include rounding of the even-count median's two halves.
            const double lower_bound = fmin(minimum, 0.5 * minimum + 0.5 * minimum);
            if (*node <= threshold * lower_bound) continue;

            for (int vz = 0; vz < 3; ++vz) {
              const int lo_z = vz == 0 ? 0 : -1;
              const int hi_z = vz == 2 ? 0 : 1;
              if (lo_z < dz_min || hi_z > dz_max) continue;
              for (int ur = 0; ur < 3; ++ur) {
                const int lo_r = ur == 0 ? 0 : -1;
                const int hi_r = ur == 2 ? 0 : 1;
                if (lo_r < dr_min || hi_r > dr_max) continue;
                if (time_window_manager_numerical_exclude_spatial_node(
                        node, (ptrdiff_t)nr, lo_r, hi_r, lo_z, hi_z, threshold))
                  *bits |= (uint16_t)(1U << (3 * vz + ur));
              } // END LOOP: rho positions within plane
            } // END LOOP: z positions within plane
          } // END LOOP: assign flags to rho nodes
        } // END LOOP: assign flags to z rows
      } // END LOOP: prepare both azimuthal planes

      free(norms);
      ntwm->spatial_outlier_flags[slice_index] = flags;
      return TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS;
    } // END FUNCTION: prepare slice outlier flags
    #endif

    /**
     * Return a temporal interpolation stencil around one retained center.
     *
     * @param[in] ntwm Numerical time-window manager with an active mapped slot window.
     * @param center_slice Retained global slice index fixed for this trial.
     * @param temporal_interp_half_width Centered temporal interpolation half-width n.
     * @param[out] slice_indices Global slice indices for available mapped stencil nodes.
     * @param[out] slice_times Physical coordinate times for available mapped stencil nodes.
     * @param[out] slice_payloads Pointers to mapped numerical grids for available stencil nodes.
     * @param[out] num_available_slices Number of available mapped stencil nodes returned.
     * @param[out] missing_slice_times Synthetic physical coordinate times for unmapped stencil nodes.
     * @param[out] num_missing_slices Number of unmapped stencil nodes returned.
     * @return TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS or TIME_WINDOW_MANAGER_NUMERICAL_ERROR.
     *
     * @pre The caller provides arrays of length at least `2*temporal_interp_half_width + 1`.
     * @pre center_slice is returned by time_window_manager_numerical_nearest_selected_slice_for_time().
     *
     * @note This routine always constructs the same conceptual centered
     * stencil of `2*n+1` selected time nodes around the selected
     * numerical slice. Nodes currently backed by the active mmap are returned
     * through `slice_indices`, `slice_times`, and `slice_payloads`, while
     * nodes that conceptually belong to the stencil but fall outside the
     * active mmap are returned only through `missing_slice_times`, using the
     * trusted stored-slice spacing multiplied by the debugging-only stride.
     * The missing nodes are assumed contiguous at one stencil edge; the
     * helper does not attempt to diagnose unsupported internal holes.
     */
    static inline int time_window_manager_numerical_stencil_for_center(
        const NumericalTimeWindowManager *ntwm,
        const uint64_t center_slice,
        const int temporal_interp_half_width,
        uint64_t *restrict slice_indices,
        REAL *restrict slice_times,
        const double **restrict slice_payloads,
        int *restrict num_available_slices,
        REAL *restrict missing_slice_times,
        int *restrict num_missing_slices) {
      if (temporal_interp_half_width < 0 ||
          temporal_interp_half_width >
              TIME_WINDOW_MANAGER_NUMERICAL_MAX_TEMPORAL_INTERP_HALF_WIDTH) {
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
      } // END IF: temporal interpolation half-width invalid
      if (ntwm == NULL || slice_indices == NULL || slice_times == NULL ||
          slice_payloads == NULL || num_available_slices == NULL ||
          missing_slice_times == NULL || num_missing_slices == NULL ||
          ntwm->slice_times == NULL || ntwm->mapped_base == NULL ||
          ntwm->time_slice_stride == 0ULL ||
          !isfinite(ntwm->dt_numerical_spacetime_data) ||
          ntwm->dt_numerical_spacetime_data <= 0.0) {
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
      } // END IF: incomplete temporal stencil inputs
      const int temporal_num_points = 2 * temporal_interp_half_width + 1;
      if (temporal_interp_half_width != ntwm->temporal_interp_half_width ||
          temporal_num_points != ntwm->temporal_interp_num_points) {
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
      } // END IF: requested temporal interpolation stencil disagreed

      *num_available_slices = 0;
      *num_missing_slices = 0;

      const uint64_t final_selected_slice =
          time_window_manager_numerical_final_selected_slice(ntwm);
      const int center_pos = temporal_interp_half_width;
      const double center_time = ntwm->slice_times[center_slice];
      const double selected_slice_dt =
          ntwm->dt_numerical_spacetime_data * (double)ntwm->time_slice_stride;
      if (!isfinite(selected_slice_dt) || selected_slice_dt <= 0.0)
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;

      // Step 1: Return the conceptual centered stencil nodes that are currently
      // backed by the active mmap, or report one missing edge for caller fill.
      for (int s = 0; s < temporal_num_points; s++) {
        const int offset = s - center_pos;
        const double desired_time = center_time +
            (double)offset * selected_slice_dt;
        int desired_slice_valid = 1;
        uint64_t desired_slice = 0ULL;

        if (offset < 0) {
          const uint64_t lower_offset = (uint64_t)(-offset);
          if (lower_offset > center_slice / ntwm->time_slice_stride) {
            desired_slice_valid = 0;
          } else {
            desired_slice =
                center_slice - lower_offset * ntwm->time_slice_stride;
          } // END ELSE: conceptual stencil node inside window
        } else {
          const uint64_t upper_offset = (uint64_t)offset;
          if (upper_offset >
              (final_selected_slice - center_slice) / ntwm->time_slice_stride) {
            desired_slice_valid = 0;
          } else {
            desired_slice =
                center_slice + upper_offset * ntwm->time_slice_stride;
          } // END ELSE: conceptual stencil node inside window
        } // END ELSE: upper stencil node selected

        if (desired_slice_valid &&
            desired_slice < ntwm->num_time_slices) {
          const double *payload_ptr =
              time_window_manager_numerical_grid_ptr(ntwm, desired_slice);
          if (payload_ptr != NULL) {
            const int j = *num_available_slices;
            slice_indices[j] = desired_slice;
            slice_times[j] = (REAL)ntwm->slice_times[desired_slice];
            slice_payloads[j] = payload_ptr;
            (*num_available_slices)++;
            continue;
          } // END IF: conceptual stencil node available
        } // END IF: conceptual stencil node mapped

        const int k = *num_missing_slices;
        missing_slice_times[k] = (REAL)desired_time;
        (*num_missing_slices)++;
      } // END LOOP: for s over conceptual centered

      if (*num_available_slices <= 0)
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
      return TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS;
    } // END FUNCTION: time_window_manager_numerical_stencil_for_center

    #if !NUMERICAL_INTERPOLATION_HERMITE
    /**
     * Construct one spatial exclusion mask from the selected temporal slices.
     *
     * @param[in] commondata Spatial half-width and exclusion threshold.
     * @param[in] params Stored grid dimensions and ghost-zone count.
     * @param[in] ntwm Active mapped numerical slices.
     * @param[in] center Locked spatial center.
     * @param phi_plane Stored azimuthal plane selected at attempt start.
     * @param temporal_center Locked retained temporal center.
     * @param sampling_time Attempt-start geometry time, including fast light.
     * @param[out] mask Row-major exclusion bytes; caller allocates (2*h+1)^2.
     * @param[out] has_excluded_nodes Whether any mask entry is one.
     * @return TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS or TIME_WINDOW_MANAGER_NUMERICAL_ERROR.
     */
    static inline int time_window_manager_numerical_build_spatial_mask(
        const commondata_struct *restrict commondata,
        const params_struct *restrict params,
        const NumericalTimeWindowManager *restrict ntwm,
        const NumericalSpatialStencilCenter *restrict center,
        const int phi_plane, const uint64_t temporal_center,
        const double sampling_time, unsigned char *restrict mask,
        bool *restrict has_excluded_nodes) {
      const int half_width = commondata->numerical_spacetime_spatial_interp_half_width;
      const int count = 2 * half_width + 1;
      memset(mask, 0, (size_t)count * (size_t)count);
      *has_excluded_nodes = false;
      if (half_width == 0)
        return TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS;

      const int temporal_count = ntwm->temporal_interp_num_points;
      const double *slices[temporal_count + 2];
      uint64_t indices[temporal_count + 2];
      int slice_count = 0;
      const uint64_t final_slice = time_window_manager_numerical_final_selected_slice(ntwm);
      if (sampling_time <= ntwm->slice_times[0]) {
        indices[slice_count] = 0ULL;
        slices[slice_count++] = time_window_manager_numerical_grid_ptr(ntwm, 0ULL);
      } // END IF: first stored slice
      else if (sampling_time >= ntwm->slice_times[final_slice]) {
        indices[slice_count] = final_slice;
        slices[slice_count++] = time_window_manager_numerical_grid_ptr(ntwm, final_slice);
      } // END ELSE IF: final selected slice
      else {
        REAL times[temporal_count], missing_times[temporal_count];
        int missing_count = 0;
        if (time_window_manager_numerical_stencil_for_center(
                ntwm, temporal_center, ntwm->temporal_interp_half_width,
                indices, times, slices, &slice_count, missing_times, &missing_count) !=
            TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS)
          return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
        bool need_first = false, need_final = false;
        for (int k = 0; k < missing_count; ++k) {
          need_first |= missing_times[k] <= ntwm->slice_times[0];
          need_final |= missing_times[k] >= ntwm->slice_times[final_slice];
        } // END LOOP: identify synthetic endpoint sources
        if (need_first) {
          indices[slice_count] = 0ULL;
          slices[slice_count++] = time_window_manager_numerical_grid_ptr(ntwm, 0ULL);
        } // END IF: add the first stored slice
        if (need_final) {
          indices[slice_count] = final_slice;
          slices[slice_count++] = time_window_manager_numerical_grid_ptr(ntwm, final_slice);
        } // END IF: add the last selected slice
      } // END ELSE: select mixed temporal stencil

      uint64_t points[count][count];
      for (int v = 0; v < count; ++v)
        for (int u = 0; u < count; ++u)
          if (azimuthal_symmetry_spatial_lagrange_point_index_from_full_payload_indices(
                  params, center->i0 + u - half_width,
                  params->numerical_spacetime_nghosts + phi_plane,
                  center->i2 + v - half_width, &points[v][u]) != 0)
            return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;

      for (int s = 0; s < slice_count; ++s) {
        if (slices[s] == NULL)
          return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
        if (ntwm->spatial_outlier_flags != NULL) {
          const size_t nr = (size_t)ntwm->Nxx_plus_2NGHOSTS[0];
          const size_t nz = (size_t)ntwm->Nxx_plus_2NGHOSTS[2];
          const uint16_t *plane = ntwm->spatial_outlier_flags[indices[s]] + (size_t)phi_plane * nr * nz;
          for (int v = 0; v < count; ++v) {
            const int z_position = v == 0 ? 0 : v == count - 1 ? 2 : 1;
            const uint16_t *row = plane +
                (size_t)(center->i2 + v - half_width) * nr + (size_t)(center->i0 - half_width);
            for (int u = 0; u < count; ++u) {
              const uint16_t bits = row[u];
              if (bits & NUMERICAL_SPATIAL_OUTLIER_INVALID_NORM)
                return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
              const int r_position = u == 0 ? 0 : u == count - 1 ? 2 : 1;
              if (bits & (1U << (3 * z_position + r_position))) {
                mask[v * count + u] = 1;
                *has_excluded_nodes = true;
              } // END IF: exclude this spatial node
            } // END LOOP: rho mask entries
          } // END LOOP: read z-row outlier flags
          continue;
        } // END IF: read cached slice flags

        double norms[count * count];
        for (int v = 0; v < count; ++v) {
          for (int u = 0; u < count; ++u) {
            const double *g = slices[s] +
                points[v][u] * TIME_WINDOW_MANAGER_NUMERICAL_RT_POINT_RECORD_REAL_COUNT + 3;
            norms[v * count + u] = time_window_manager_numerical_spatial_metric_norm(g);
            if (!isfinite(norms[v * count + u]))
              return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
          } // END LOOP: calculate rho metric norms
        } // END LOOP: calculate z metric norms
        for (int v = 0; v < count; ++v) {
          for (int u = 0; u < count; ++u) {
            if (time_window_manager_numerical_exclude_spatial_node(
                    norms + v * count + u, count, u == 0 ? 0 : -1, u == count - 1 ? 0 : 1,
                    v == 0 ? 0 : -1, v == count - 1 ? 0 : 1,
                    commondata->numerical_spacetime_spatial_mask_threshold)) {
              mask[v * count + u] = 1;
              *has_excluded_nodes = true;
            } // END IF: exclude unusually large metric
          } // END LOOP: compare rho node norms
        } // END LOOP: compare z row norms
      } // END LOOP: union exclusions across slices
      return TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS;
    } // END FUNCTION: construct spatial exclusion mask
    #endif

    """.replace("{combined_magic}", combined_magic)
        .replace("{point_record_real_count}", str(point_record_real_count))
        .replace("{hermite}", str(int(hermite)))
        .replace("{cuda_hermite}", str(int(cuda_hermite)))
        .replace(
            "{temporal_half_width_param}",
            "" if hermite else "        const int temporal_interp_half_width,\n",
        )
        .replace(
            "{temporal_half_width_doc}",
            (
                ""
                if hermite
                else "     * @param temporal_interp_half_width Centered temporal interpolation half-width.\n"
            ),
        )
    )
    Bdefines_h.register_BHaH_defines(
        "time_window_manager_numerical",
        time_window_manager_numerical_c_code,
    )
    _register_batch_startup_validation(include_batch_startup_validation)


def _register_batch_startup_validation(include_batch_startup_validation: bool) -> None:
    """
    Register the batch startup validator when requested.

    :param include_batch_startup_validation: Whether to validate the batch observer and escape probes.
    """
    if (
        include_batch_startup_validation
        and "time_window_manager_numerical_batch_startup"
        not in par.glb_extras_dict.get("BHaH_defines", {})
    ):
        batch_startup_validation_c_code = r"""
    void params_struct_set_to_default(
        commondata_struct *restrict commondata,
        griddata_struct *restrict griddata);

    /**
     * Validate batch startup probes once before tile integration.
     *
     * @param[in,out] commondata Batch runtime parameters.
     * @return TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS or TIME_WINDOW_MANAGER_NUMERICAL_ERROR.
     */
    static inline int time_window_manager_numerical_validate_batch_startup_from_bin(
        commondata_struct *restrict commondata) {
      if (commondata == NULL)
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;

      NumericalTimeWindowManager startup_window;
      time_window_manager_numerical_set_inert(&startup_window);
      commondata_struct commondata_for_params_defaults = *commondata;
      griddata_struct dummy_griddata[MAXNUMGRIDS];
      params_struct_set_to_default(
          &commondata_for_params_defaults, dummy_griddata);
      params_struct startup_params = dummy_griddata[0].params;

      if (time_window_manager_numerical_init(
              &startup_window,
              commondata->numerical_spacetime_bin_path,
              commondata,
              NUMERICAL_LAGRANGE_ARGUMENTS(commondata->numerical_spacetime_temporal_interp_half_width)
              &startup_params) != TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS) {
        fprintf(stderr,
                "ERROR: failed to initialize numerical startup validation "
                "from '%s'.\n",
                commondata->numerical_spacetime_bin_path);
        time_window_manager_numerical_free(&startup_window);
        return TIME_WINDOW_MANAGER_NUMERICAL_ERROR;
      } // END IF: startup manager initialization failed

      fprintf(stderr,
              "INFO: checking numerical observer and r_escape probes against "
              "the physical domain and the stored .bin stencil bounds.\n"
              "      The first probe is the observer; the next three are the "
              "positive x-, y-, and z-axis r_escape probes.\n");
      fflush(stderr);

      const REAL observer_position[3] = {
          (REAL)commondata->observer_x, (REAL)commondata->observer_y,
          (REAL)commondata->observer_z,
      };
      const int validation_status =
          time_window_manager_numerical_validate_startup_domain(
              &startup_window,
              commondata,
              &startup_params,
              observer_position,
              "observer_x, observer_y, and observer_z");
      if (validation_status == TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS) {
        fprintf(stderr,
                "INFO: numerical observer and r_escape startup stencil "
                "check passed.\n");
        fflush(stderr);
      } // END IF: batch startup validation passed

      time_window_manager_numerical_free(&startup_window);
      return validation_status;
    } // END FUNCTION: batch startup validation
"""
        Bdefines_h.register_BHaH_defines(
            "time_window_manager_numerical_batch_startup",
            batch_startup_validation_c_code,
        )


if __name__ == "__main__":
    import doctest
    import sys

    results = doctest.testmod()

    if results.failed > 0:
        print(f"Doctest failed: {results.failed} of {results.attempted} test(s)")
        sys.exit(1)
    else:
        print(f"Doctest passed: All {results.attempted} test(s) passed")
