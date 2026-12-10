"""
Generate apparent-horizon containment checks and photon diagnostics.

Read the radial surfaces prepared by the apparent-horizon combiner. The
generated containment check interpolates the radius at a photon direction
and records the horizon ID, containment status, and radial gap.

Author: Dalton J. Moone
        daltonmoone **at** gmail **dot** com
"""

import nrpy.params as par
from nrpy.helpers.generic import copy_files
from nrpy.infrastructures.BHaH import BHaH_defines_h as Bdefines_h


def puncture_diagnostics() -> str:
    """
    Generate the C writer for saved batch horizon checks.

    :return: C definition of the batch horizon output function.
    """
    return r"""
    /**
     * Write ID/status bytes and a radial-gap double per photon.
     *
     * @param[in] photon_horizons Latest horizon check for each photon.
     * @param num_rays Number of photons in this tile.
     * @param[in] filename Binary output path for the per-photon horizon records.
     */
    static void write_puncture_diagnostics(const puncture_result_t *photon_horizons,
                                           const long num_rays, const char *filename) {
        if (photon_horizons == NULL) return;
        FILE *file = fopen(filename, "wb");
        if (file == NULL) {
            fprintf(stderr, "ERROR: cannot open horizon output %s.\n", filename);
            exit(EXIT_FAILURE);
        } // END IF: output open failed
        uint8_t records[4096][2 + sizeof(double)];
        for (long start = 0; start < num_rays; start += 4096) {
            const size_t count = (size_t)((num_rays-start < 4096) ? num_rays-start : 4096);
            for (size_t offset = 0; offset < count; ++offset) {
                const long ray = start + (long)offset;
                const puncture_result_t result = photon_horizons[ray];
                records[offset][0] = result.puncture_id;
                records[offset][1] = result.horizon_status;
                memcpy(records[offset] + 2, &result.radial_gap, sizeof(result.radial_gap));
            } // END LOOP: serialize saved photon horizon checks
            if (fwrite(records, sizeof(records[0]), count, file) != count) {
                fprintf(stderr, "ERROR: cannot write horizon records to %s.\n", filename);
                exit(EXIT_FAILURE);
            } // END IF: output write failed
        } // END LOOP: write bounded record chunks
        if (fclose(file) != 0) {
            fprintf(stderr, "ERROR: cannot close horizon output %s.\n", filename);
            exit(EXIT_FAILURE);
        } // END IF: output close failed
        printf("Wrote %ld puncture records (%zu bytes each) to %s.\n",
               num_rays, sizeof(records[0]), filename);
    } // END FUNCTION: write horizon records
    """


def register_apparent_horizons(project_dir: str) -> None:
    """
    Register the numerical horizon reader and shared containment calculation.

    :param project_dir: Generated project directory for the angular interpolator.
    """
    copy_files(
        package="nrpy.infrastructures.BHaH.interpolation",
        filenames_list=["interpolation_lagrange_uniform_scalar.h"],
        project_dir=project_dir,
        subdirectory="interpolation",
    )
    par.register_CodeParameter(
        "char[4096]",
        __name__,
        "apparent_horizon_bin_path",
        "",
        commondata=True,
        add_to_parfile=True,
        description="Combined apparent horizon file. An empty path disables horizon stopping.",
    )
    # This header section follows the numerical time-window manager definitions.
    Bdefines_h.register_BHaH_defines(
        "time_window_manager_numerical_horizons",
        r"""
    #include "interpolation/interpolation_lagrange_uniform_scalar.h"
    #include <sys/stat.h>

    enum {
        PUNCTURE_UNCLASSIFIED = 0, PUNCTURE_1 = 1, PUNCTURE_2 = 2, MERGED_PUNCTURE = 3,
        HORIZON_OUTSIDE = 0, HORIZON_INSIDE = 1, HORIZON_NOT_CHECKED = 2
    }; // END ENUM: output byte values

    typedef struct {
        int ntheta, nphi;
        double origin[3], roundoff, pole_radius[2];
        const double *radius;
    } puncture_surface_t; // END STRUCT: reconstructed radial horizon

    typedef struct {
        uint8_t puncture_id, horizon_status;
        double horizon_time, radial_gap;
    } puncture_result_t; // END STRUCT: final photon association

    /**
     * Read one radial sample with periodic azimuth and polar reflection.
     *
     * @param[in] surface Loaded cell-centered radial grid.
     * @param i Polar index, including reflected neighbors.
     * @param j Azimuthal index, including periodic neighbors.
     * @return Radial sample after applying spherical angular boundaries.
     */
    static inline double puncture_radial_sample(const puncture_surface_t *surface, int i, int j) {
        if (i < 0) {
            i = -i - 1;
            j += surface->nphi / 2;
        } // END IF: reflect north polar neighbor
        else if (i >= surface->ntheta) {
            i = 2*surface->ntheta - i - 1;
            j += surface->nphi / 2;
        } // END ELSE IF: reflect south polar neighbor
        j = (j % surface->nphi + surface->nphi) % surface->nphi;
        return surface->radius[(size_t)i*surface->nphi+j];
    } // END FUNCTION: apply spherical angular boundaries

    /**
     * Compare a Cartesian photon position with a saved radial horizon.
     *
     * @param[in] surface Saved horizon radii and surface origin.
     * @param[in] point Cartesian photon position.
     * @param[in,out] result Horizon result with containment status and radial gap filled in.
     * @param interpolate_in_time Whether a finite gap is needed at the radial origin.
     */
    static inline void puncture_evaluate_surface(const puncture_surface_t *surface,
                                                 const double point[3], puncture_result_t *result,
                                                 const bool interpolate_in_time) {
        const double dx = point[0]-surface->origin[0], dy = point[1]-surface->origin[1], dz = point[2]-surface->origin[2];
        const double rho = hypot(dx, dy), r = hypot(rho, dz);
        if (r <= surface->roundoff) {
            if (interpolate_in_time) {
                // Use the smaller polar radius where the angular direction is undefined.
                result->radial_gap = r - fmin(surface->pole_radius[0], surface->pole_radius[1]);
            } // END IF: radial gap for interpolation
            result->horizon_status = HORIZON_INSIDE;
            return;
        } // END IF: photon at radial origin
        double radius;
        if (rho <= surface->roundoff) {
            radius = surface->pole_radius[dz >= 0.0 ? 0 : 1];
        } // END IF: use polar radius
        else {
            const double theta_index = acos(fmax(-1.0, fmin(1.0, dz/r))) * surface->ntheta/M_PI - 0.5;
            const double phi_index = (atan2(dy, dx)+M_PI) * surface->nphi/(2.0*M_PI) - 0.5;
            const int i = (int)floor(theta_index + 0.5) - 1;
            const int j = (int)floor(phi_index + 0.5) - 1;
            const REAL nodes[3] = {0.0, 1.0, 2.0};
            REAL inv_denom[3], theta_diffs[3], phi_diffs[3];
            REAL theta_weights[3], phi_weights[3];
            compute_inv_denom(3, inv_denom);
            compute_diffs_xi(3, theta_index-i, nodes, theta_diffs);
            compute_diffs_xi(3, phi_index-j, nodes, phi_diffs);
            compute_lagrange_basis_coeffs_xi(3, inv_denom, theta_diffs, theta_weights);
            compute_lagrange_basis_coeffs_xi(3, inv_denom, phi_diffs, phi_weights);
            radius = 0.0;
            for (int a = 0; a < 3; ++a) {
                for (int b = 0; b < 3; ++b) {
                    radius += theta_weights[a]*phi_weights[b]*puncture_radial_sample(surface,i+a,j+b);
                } // END LOOP: sum azimuthal interpolation weights
            } // END LOOP: sum polar interpolation weights
        } // END ELSE: interpolate nonpolar surface direction
        result->radial_gap = r - radius;
        result->horizon_status = r <= radius + surface->roundoff ? HORIZON_INSIDE : HORIZON_OUTSIDE;
        return;
    } // END FUNCTION: evaluate radial surface

    // Matches the explicit widths in combine_apparent_horizon_time_slices.py.
    enum { AH_HEADER_BYTES = 32, AH_SLICE_BYTES = 40, AH_SURFACE_BYTES = 88 };
    typedef struct {
        const unsigned char *bytes;
        size_t size;
        double common_time;
        double first_time[3], last_time[3];
        uint64_t final_retained_surface_slice[3];
    } apparent_horizon_file_t;

    static inline void apparent_horizons_close(apparent_horizon_file_t *horizons) {
        if (horizons->bytes != NULL) {
            munmap((void *)horizons->bytes, horizons->size);
            horizons->bytes = NULL;
        } // END IF: horizon file mapped
    } // END FUNCTION: release horizon mapping

    /**
     * Map a horizon file and validate its correspondence with the spacetime slices.
     *
     * @param[out] horizons Read-only mapping and time coverage for each horizon.
     * @param[in] window Numerical spacetime slice table and file descriptor.
     * @param[in] path Apparent-horizon filename, or an empty string to disable lookup.
     * @return 0 for a valid mapping or an empty path, 1 if opening or validation fails.
     */
    static inline int apparent_horizons_open(apparent_horizon_file_t *horizons,
        const NumericalTimeWindowManager *window, const char *path) {
        if (path[0] == '\0') return 0;
        const int fd = open(path, O_RDONLY);
        if (fd < 0) return 1;
        struct stat info;
        if (fstat(fd, &info) != 0 || info.st_size < AH_HEADER_BYTES ||
            (uintmax_t)info.st_size > SIZE_MAX) {
            close(fd);
            return 1;
        } // END IF: no readable horizon header
        const size_t size = (size_t)info.st_size;
        const unsigned char *bytes = (const unsigned char *)mmap(NULL, size, PROT_READ, MAP_PRIVATE, fd, 0);
        close(fd);
        if (bytes == MAP_FAILED) return 1;
        horizons->bytes = bytes;
        horizons->size = size;
        const uint64_t count = time_window_manager_numerical_load_u64(bytes + 8);
        const uint64_t metadata = time_window_manager_numerical_load_u64(bytes + 24);
        if (memcmp(bytes, "NRPYAH01", 8) != 0 || count != window->num_time_slices ||
            metadata >= size || metadata < AH_HEADER_BYTES ||
            count > (metadata - AH_HEADER_BYTES) / AH_SLICE_BYTES) {
            apparent_horizons_close(horizons);
            return 1;
        } // END IF: invalid horizon slice table
        horizons->common_time = time_window_manager_numerical_load_f64(bytes + 16);
        bool common_time_recorded = horizons->common_time == INFINITY;
        const uint64_t final_retained = time_window_manager_numerical_final_selected_slice(window);
        for (int h = 0; h < 3; ++h) {
            horizons->first_time[h] = INFINITY;
            horizons->last_time[h] = -INFINITY;
            horizons->final_retained_surface_slice[h] = UINT64_MAX;
        } // END LOOP: initialize recorded coverage
        uint64_t previous_end = AH_HEADER_BYTES + count * AH_SLICE_BYTES;
        for (uint64_t index = 0; index < count; ++index) {
            const unsigned char *entry = bytes + AH_HEADER_BYTES + index * AH_SLICE_BYTES;
            unsigned char spacetime_index[8];
            const double time = time_window_manager_numerical_load_f64(entry + 8);
            if (time != window->slice_times[index] ||
                time_window_manager_numerical_read_exact_at(window->fd, spacetime_index,
                    sizeof(spacetime_index), window->slice_table_offset + index * window->slice_table_entry_bytes) != 0 ||
                memcmp(entry, spacetime_index, sizeof(spacetime_index)) != 0) {
                goto invalid;
            } // END IF: horizon and spacetime output differ
            if (time == horizons->common_time) common_time_recorded = true;
            for (int h = 0; h < 3; ++h) {
                const uint64_t offset = time_window_manager_numerical_load_u64(entry + 16 + 8*h);
                if (!offset) continue;
                if (offset < previous_end || offset % 8 || metadata - previous_end < AH_SURFACE_BYTES ||
                    offset > metadata - AH_SURFACE_BYTES) {
                    goto invalid;
                } // END IF: shape descriptor exceeds file
                uint32_t dims[2];
                memcpy(dims, bytes + offset + 8, sizeof(dims));
                if (dims[0] < 2 || dims[0] > INT_MAX/2 || dims[1] < 2 ||
                    dims[1] > INT_MAX/2 || dims[1] % 2) goto invalid;
                const uint64_t samples = (uint64_t)dims[0] * dims[1];
                if (samples > (metadata - offset - AH_SURFACE_BYTES) / sizeof(double))
                    goto invalid;
                previous_end = offset + AH_SURFACE_BYTES + samples * sizeof(double);
                if (horizons->first_time[h] == INFINITY) horizons->first_time[h] = time;
                horizons->last_time[h] = time;
                if (index <= final_retained) horizons->final_retained_surface_slice[h] = index;
            } // END LOOP: validate horizon array extents
        } // END LOOP: compare synchronized slices
        if (!common_time_recorded) goto invalid;
        return 0;

    invalid:
        apparent_horizons_close(horizons);
        return 1;
    } // END FUNCTION: apparent_horizons_open

    /**
     * Read the radial grid of one saved apparent horizon.
     *
     * @param[in] record Surface descriptor followed by its radial samples.
     * @return Surface origin, angular dimensions, and mapped radial grid.
     */
    static inline puncture_surface_t apparent_horizons_slice_surface(const unsigned char *record) {
        uint32_t dims[2];
        double values[6];
        memcpy(dims, record + 8, sizeof(dims));
        memcpy(values, record + 40, sizeof(values));
        return (puncture_surface_t){
            (int)dims[0], (int)dims[1], {values[0], values[1], values[2]}, values[3],
            {values[4], values[5]}, (const double *)(record + AH_SURFACE_BYTES)
        };
    } // END FUNCTION: decode one apparent-horizon surface

    /**
     * Classify a photon using signed radial gaps interpolated linearly in coordinate time.
     *
     * @param[in] horizons Mapped horizon file and time coverage.
     * @param[in] window Retained spacetime slice times.
     * @param time Photon coordinate time or fixed geometry sampling time.
     * @param[in] point Cartesian photon position.
     * @return Horizon ID, containment status, evaluation time, and signed radial gap.
     */
    static inline puncture_result_t apparent_horizons_classify(
        const apparent_horizon_file_t *horizons, const NumericalTimeWindowManager *window,
        double time, const double point[3]) {
        puncture_result_t result = {PUNCTURE_UNCLASSIFIED, HORIZON_NOT_CHECKED, NAN, NAN};
        if (!isfinite(time)) return result;
        const uint64_t final_retained = time_window_manager_numerical_final_selected_slice(window);
        const double final_time = window->slice_times[final_retained];
        time = fmin(fmax(time, window->slice_times[0]), final_time);
        const uint64_t nearest = time_window_manager_numerical_nearest_selected_slice_for_time(window, time);
        const double nearest_time = window->slice_times[nearest];
        uint64_t lower = nearest, upper = nearest;
        if (time < nearest_time) {
            if (nearest == 0) return result;
            lower -= window->time_slice_stride;
        } // END IF: earlier lookup time
        else if (time > nearest_time) {
            upper += window->time_slice_stride;
        } // END ELSE IF: later lookup time
        const bool interpolate = lower != upper;
        const double weight = interpolate
            ? (time - window->slice_times[lower]) / (window->slice_times[upper] - window->slice_times[lower])
            : 0.0;
        const unsigned char *lower_entry = horizons->bytes + AH_HEADER_BYTES + lower * AH_SLICE_BYTES;
        const unsigned char *upper_entry = horizons->bytes + AH_HEADER_BYTES + upper * AH_SLICE_BYTES;
        const bool common = time >= horizons->common_time;
        const int first = common ? 2 : 0;
        const int last = common ? 2 : 1;
        bool missing = false;
        double nearest_distance = INFINITY;
        double containing_distance = INFINITY;
        puncture_result_t containing = result;
        for (int h = first; h <= last; ++h) {
            uint64_t lower_offset = time_window_manager_numerical_load_u64(lower_entry + 16 + 8*h);
            uint64_t upper_offset = time_window_manager_numerical_load_u64(upper_entry + 16 + 8*h);
            double surface_time = time;
            if (time == final_time && !upper_offset && horizons->final_retained_surface_slice[h] != UINT64_MAX) {
                const uint64_t index = horizons->final_retained_surface_slice[h];
                const unsigned char *entry = horizons->bytes + AH_HEADER_BYTES + index * AH_SLICE_BYTES;
                lower_offset = upper_offset = time_window_manager_numerical_load_u64(entry + 16 + 8*h);
                surface_time = window->slice_times[index];
            } // END IF: use last saved surface for
            if (!lower_offset || !upper_offset || surface_time < horizons->first_time[h] || surface_time > horizons->last_time[h]) {
                missing = true;
                continue;
            } // END IF: required horizon surface unavailable
            const puncture_surface_t lower_surface = apparent_horizons_slice_surface(horizons->bytes + lower_offset);
            puncture_result_t check = {(uint8_t)(h + 1), HORIZON_NOT_CHECKED, surface_time, NAN};
            puncture_evaluate_surface(&lower_surface, point, &check, interpolate);
            if (interpolate) {
                const puncture_surface_t upper_surface = apparent_horizons_slice_surface(horizons->bytes + upper_offset);
                puncture_result_t upper_check = {check.puncture_id, HORIZON_NOT_CHECKED, time, NAN};
                puncture_evaluate_surface(&upper_surface, point, &upper_check, true);
                check.radial_gap += weight * (upper_check.radial_gap - check.radial_gap);
                const double roundoff = lower_surface.roundoff + weight * (upper_surface.roundoff - lower_surface.roundoff);
                check.horizon_status = check.radial_gap <= roundoff ? HORIZON_INSIDE : HORIZON_OUTSIDE;
            } // END IF: interpolate signed radial gap
            double centroid[3];
            const uint64_t nearest_offset = nearest == lower ? lower_offset : upper_offset;
            memcpy(centroid, horizons->bytes + nearest_offset + 16, sizeof(centroid));
            const double distance = hypot(hypot(point[0]-centroid[0], point[1]-centroid[1]), point[2]-centroid[2]);
            if (check.horizon_status == HORIZON_INSIDE) {
                if (distance < containing_distance) {
                    containing_distance = distance;
                    containing = check;
                } // END IF: nearer containing horizon
            } // END IF: photon inside horizon
            else if (distance < nearest_distance) {
                nearest_distance = distance;
                result = check;
            } // END ELSE IF: nearer exterior horizon
            else if (distance == nearest_distance) {
                result = (puncture_result_t){PUNCTURE_UNCLASSIFIED, HORIZON_OUTSIDE, NAN, NAN};
            } // END ELSE IF: both centroids equally distant
        } // END LOOP: check the required horizons
        if (containing.horizon_status == HORIZON_INSIDE) return containing;
        if (missing) {
            result.horizon_status = HORIZON_NOT_CHECKED;
            result.horizon_time = NAN;
            result.radial_gap = NAN;
        } // END IF: missing required horizon shape
        return result;
    } // END FUNCTION: classify a photon endpoint
""",
    )
