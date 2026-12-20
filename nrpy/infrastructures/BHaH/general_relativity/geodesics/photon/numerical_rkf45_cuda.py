"""
Generate CUDA RKF45 stages and the shared Hermite spacetime window.

Author: Dalton J. Moone
        daltonmoone **at** gmail **dot** com
"""

from typing import Dict

import nrpy.c_function as cfc
import nrpy.helpers.parallelization.utilities as parallel_utils


def register_numerical_cuda_stage(
    name: str,
    arguments: Dict[str, str],
    body: str,
    description: str,
    threads_per_block: int = 128,
    subdirectory: str = "",
) -> None:
    """
    Register a numerical photon CUDA launcher.

    :param name: Registered stage launcher name.
    :param arguments: Ordered scalar and array arguments to the CUDA stage.
    :param body: Per-photon stage calculation.
    :param description: Doxygen description and parameters for the device kernel.
    :param threads_per_block: Number of photons processed by each CUDA block.
    :param subdirectory: Generated project subdirectory.
    """
    params = ", ".join(f"{value} {key}" for key, value in arguments.items())
    launch_dict = {
        "threads_per_block": [str(threads_per_block), "1", "1"],
        "blocks_per_grid": [
            f"(chunk_size + {threads_per_block} - 1) / {threads_per_block}",
            "1",
            "1",
        ],
        "stream": "stream_idx",
    }
    prefunc, launch_code = parallel_utils.generate_kernel_and_launch_code(
        kernel_name=name,
        kernel_body=(
            "const long int i = (long int)blockIdx.x * blockDim.x + threadIdx.x;\n"
            "if (i >= chunk_size) return;\n" + body
        ),
        arg_dict_cuda=arguments,
        arg_dict_host={},
        parallelization="cuda",
        comments=description.replace(
            "@param", "@param streamid CUDA stream identifier.\n@param", 1
        ),
        launch_dict=launch_dict,
        thread_tiling_macro_suffix=(
            "NUMERICAL_HERMITE" if threads_per_block == 64 else "NUMERICAL_RKF45"
        ),
    )
    cfc.register_CFunction(
        subdirectory=subdirectory,
        includes=["BHaH_defines.h"],
        prefunc=prefunc,
        desc=description + "\n@param stream_idx CUDA stream index.",
        cfunc_type="void",
        name=name,
        params=f"{params}, const int stream_idx",
        body=launch_code,
    )


def numerical_rkf45_cuda_helpers(normalized_eom: bool) -> str:
    """
    Generate the CUDA slice transfer and two-stream RKF45 stage functions.

    :param normalized_eom: Whether stages advance using coordinate time.
    :return: CUDA workspace, transfer, and RKF45 stage code.
    """
    return (
        r"""
cudaStream_t streams[NUM_STREAMS];

typedef struct {
    double *anchor, *stage, *metric, *geometry, *derivatives, *step, *time, *gradient;
    termination_type_t *status;
    synthetic_slice_usage_t *usage, *host_usage;
} NumericalCudaChunk; // END STRUCT: per-stream RKF45 buffers

struct NumericalCudaWorkspace {
    NumericalCudaChunk chunks[2];
    long capacity;
    commondata_struct *commondata;
    params_struct *params;
    NumericalTimeWindowManager window;
    double **grids; // Host list of CUDA addresses, indexed by stored slice.
    const double **device_grids;
    double *slice_times;
    double *packed_plane; // Pinned host buffer reused for each entering slice.
    uint64_t uploaded_slices, reused_slices, window_changes, attempts[2];
}; // END STRUCT: NumericalCudaWorkspace

/**
 * Allocate device slices, streams, and RKF45 arrays for the image.
 *
 * @param[in,out] cuda CUDA photon workspace.
 * @param[in] window Retained numerical time slices.
 * @param[in] commondata Photon evolution and interpolation parameters.
 * @param[in] params Numerical grid parameters.
 * @param capacity Number of photons per stream.
 * @param track_gradient Whether to retain maximum metric derivatives.
 */
static void numerical_cuda_initialize(NumericalCudaWorkspace *cuda,
                                      const NumericalTimeWindowManager *window,
                                      const commondata_struct *commondata,
                                      const params_struct *params,
                                      const long capacity, const bool track_gradient) {
    cuda->capacity = capacity;
    const size_t plane_points = (size_t)params->Nxx_plus_2NGHOSTS0 * params->Nxx_plus_2NGHOSTS2;
    BHAH_MALLOC_PINNED(cuda->packed_plane, plane_points*HERMITE_PACKED_COMPONENTS*sizeof(double));
    const size_t count = (size_t)window->num_time_slices;
    cuda->grids = (double **)calloc(count, sizeof(*cuda->grids));
    if (cuda->grids == NULL) {
        fprintf(stderr, "ERROR: could not allocate CUDA slice addresses.\n");
        exit(EXIT_FAILURE);
    } // END IF: slice address allocation failed
    BHAH_MALLOC_DEVICE(cuda->device_grids, count * sizeof(*cuda->device_grids));
    BHAH_MALLOC_DEVICE(cuda->slice_times, count * sizeof(double));
    BHAH_MALLOC_DEVICE(cuda->commondata, sizeof(*commondata));
    BHAH_MALLOC_DEVICE(cuda->params, sizeof(*params));
    numerical_cuda_check(cudaMemcpy(cuda->commondata, commondata, sizeof(*commondata),
                                    cudaMemcpyHostToDevice), "copy common photon parameters");
    numerical_cuda_check(cudaMemcpy(cuda->params, params, sizeof(*params),
                                    cudaMemcpyHostToDevice), "copy numerical grid parameters");
    numerical_cuda_check(cudaMemcpy(cuda->slice_times, window->slice_times, count * sizeof(double),
                                    cudaMemcpyHostToDevice), "copy saved coordinate times");
    cuda->window.slice_times = cuda->slice_times;
    cuda->window.num_time_slices = window->num_time_slices;
    cuda->window.time_slice_stride = window->time_slice_stride;
    cuda->window.temporal_interp_num_points = window->temporal_interp_num_points;
    cuda->window.device_slice_grids = cuda->device_grids;
    numerical_cuda_check(cudaDeviceSynchronize(), "publish numerical grid and slice metadata");
    for (int s = 0; s < 2; ++s) {
        numerical_cuda_check(cudaStreamCreateWithFlags(&streams[s], cudaStreamNonBlocking),
                             "create numerical photon stream");
        NumericalCudaChunk *chunk = &cuda->chunks[s];
        const size_t size = (size_t)capacity * sizeof(double);
        BHAH_MALLOC_DEVICE(chunk->anchor, 9 * size);
        BHAH_MALLOC_DEVICE(chunk->stage, 9 * size);
        BHAH_MALLOC_DEVICE(chunk->metric, 10 * size);
        BHAH_MALLOC_DEVICE(chunk->geometry, 40 * size);
        BHAH_MALLOC_DEVICE(chunk->derivatives, 54 * size);
        BHAH_MALLOC_DEVICE(chunk->step, size);
#if @NORMALIZED@
        BHAH_MALLOC_DEVICE(chunk->time, size);
#endif
        BHAH_MALLOC_DEVICE(chunk->status, (size_t)capacity * sizeof(*chunk->status));
        if (track_gradient) {
            BHAH_MALLOC_DEVICE(chunk->gradient, size);
        } // END IF: track metric derivative maxima
        if (commondata->perform_synthetic_slice_check) {
            const size_t usage_size = (size_t)capacity * sizeof(*chunk->usage);
            BHAH_MALLOC_DEVICE(chunk->usage, usage_size);
            BHAH_MALLOC_PINNED(chunk->host_usage, usage_size);
        } // END IF: retain frozen-endpoint requests
    } // END LOOP: allocate per-stream RKF45 buffers
} // END FUNCTION: numerical_cuda_initialize

/**
 * Keep overlapping slices and upload entering slices to the device.
 *
 * @param[in,out] cuda CUDA workspace and cached slices.
 * @param[in] window Current mapped host window.
 * @param[in] params Stored grid dimensions and native radial spacing.
 */
static void numerical_cuda_map_window(NumericalCudaWorkspace *cuda,
                                      const NumericalTimeWindowManager *window, const params_struct *params) {
    const uint64_t first = window->mapped_first_slice;
    const uint64_t last = window->mapped_last_slice_exclusive;
    if (first == cuda->window.mapped_first_slice && last == cuda->window.mapped_last_slice_exclusive)
        return;
    // The host has collected both streams' results before changing slots.
    // Release only slices that leave the shared window.
    const uint64_t stride = window->time_slice_stride;
    for (uint64_t i = cuda->window.mapped_first_slice;
         i < cuda->window.mapped_last_slice_exclusive; ++i) {
        if (cuda->grids[i] != NULL && (i < first || i >= last)) {
            BHAH_FREE_DEVICE(cuda->grids[i]);
            cuda->grids[i] = NULL;
        } // END IF: slice leaves the window
    } // END LOOP: release preceding window slices

    // The device interpolates only the first interior azimuthal plane.
    // Reuse one host plane after each synchronous copy has completed.
    const size_t nr = params->Nxx_plus_2NGHOSTS0, nz = params->Nxx_plus_2NGHOSTS2;
    const size_t nphi = params->Nxx_plus_2NGHOSTS1;
    const int ghosts = params->numerical_spacetime_nghosts;
    const size_t bytes = nr*nz*HERMITE_PACKED_COMPONENTS*sizeof(double);
    double *packed = cuda->packed_plane;
    const cudaStream_t upload_stream = streams[0];
    for (uint64_t i = first; i < last; ++i) {
        if (i % stride != 0) continue;
        if (cuda->grids[i] != NULL) {
            ++cuda->reused_slices;
            continue;
        } // END IF: reuse resident slice
        const double *grid = time_window_manager_numerical_grid_ptr(window, i);
        if (grid == NULL) {
            fprintf(stderr, "ERROR: saved geometry for CUDA slice %llu is unavailable.\n",
                    (unsigned long long)i);
            exit(EXIT_FAILURE);
        } // END IF: mapped geometry unavailable
        for (size_t z = 0; z < nz; ++z) {
            const size_t row = nr*(ghosts + nphi*z);
            for (size_t r = 0; r < nr; ++r) {
                const double *record = grid + (row+r)*TIME_WINDOW_MANAGER_NUMERICAL_RT_POINT_RECORD_REAL_COUNT +
                    TIME_WINDOW_MANAGER_NUMERICAL_RT_COORDINATE_COMPONENT_COUNT;
                double *point = packed + (z*nr+r)*HERMITE_PACKED_COMPONENTS;
                const double u = params->xxmin0 + ((double)r-ghosts+0.5)*params->dxx0;
                // Invalid samples fail only when a stencil actually uses them.
                if (!hermite_encode_adm(record, u, point))
                    point[0] = NAN;
                memcpy(point+HERMITE_ADM_COMPONENTS, record+HERMITE_ADM_COMPONENTS,
                       HERMITE_EXTRA_COMPONENTS*sizeof(double));
            } // END LOOP: encode radial ADM samples
        } // END LOOP: pack reference plane rows
        BHAH_MALLOC_DEVICE(cuda->grids[i], bytes);
        numerical_cuda_check(cudaMemcpy(cuda->grids[i], packed, bytes, cudaMemcpyHostToDevice),
                             "upload Hermite reference plane");
        ++cuda->uploaded_slices;
    } // END LOOP: upload entering retained slices
    numerical_cuda_check(cudaMemcpyAsync(cuda->device_grids, cuda->grids,
                                         (size_t)window->num_time_slices * sizeof(*cuda->grids),
                                         cudaMemcpyHostToDevice, upload_stream), "publish shared slice addresses");
    numerical_cuda_check(cudaStreamSynchronize(upload_stream), "finish uploading shared spacetime window");
    ++cuda->window_changes;
    cuda->window.mapped_first_slice = first;
    cuda->window.mapped_last_slice_exclusive = last;
} // END FUNCTION: numerical_cuda_map_window

/**
 * Run the six RKF45 stages over up to two CUDA streams.
 *
 * @param[in,out] cuda Device slices and photon work arrays.
 * @param[in] spatial Stored azimuthal planes.
 * @param count Number of photons in the host chunk.
 * @param host_stride Distance between host state components.
 * @param[in] photon_indices Photon indices within the tile.
 * @param[in] anchor Initial state for each attempt.
 * @param[in] steps Per-photon step sizes.
 * @param[in] time Initial coordinate times for normalized evolution.
 * @param[in,out] status Interpolation status for each attempted ray.
 * @param[out] derivatives Device-computed RKF45 stage derivatives.
 * @param[out] gradient_max Largest metric derivative per attempt, if requested.
 * @param[in,out] usage First frozen-time queries indexed by photon, if requested.
 */
static void numerical_cuda_stage_attempts(
    NumericalCudaWorkspace *cuda, const NumericalSpatialContext *spatial,
    const long count, const long host_stride, const long *photon_indices, const double *anchor,
    const double *steps, const double *time, termination_type_t *status, double *derivatives,
    double *gradient_max, synthetic_slice_usage_t *usage) {
    const long capacity = cuda->capacity;
    const size_t host_pitch = (size_t)host_stride * sizeof(double);
    const size_t device_pitch = (size_t)capacity * sizeof(double);
    for (int s = 0; s < 2; ++s) {
        const long offset = s * capacity;
        const long rays = NRPYMIN(capacity, count - offset);
        if (rays <= 0) break;
        cuda->attempts[s] += (uint64_t)rays;
        const size_t width = (size_t)rays * sizeof(double);
        const size_t statuses = (size_t)rays * sizeof(*status);
        const cudaStream_t stream = streams[s];
        NumericalCudaChunk *chunk = &cuda->chunks[s];
        numerical_cuda_check(cudaMemcpy2DAsync(chunk->anchor, device_pitch,
                            anchor + offset, host_pitch, width, 9, cudaMemcpyHostToDevice, stream),
                            "copy photon start state");
        numerical_cuda_check(cudaMemcpy2DAsync(chunk->stage, device_pitch,
                            chunk->anchor, device_pitch, width, 9, cudaMemcpyDeviceToDevice, stream),
                            "copy first RKF45 stage");
        numerical_cuda_check(cudaMemcpyAsync(chunk->step, steps + offset, width,
                                             cudaMemcpyHostToDevice, stream), "copy photon step sizes");
#if @NORMALIZED@
        numerical_cuda_check(cudaMemcpyAsync(chunk->time, time + offset, width,
                                             cudaMemcpyHostToDevice, stream), "copy photon coordinate times");
#else
        (void)time;
#endif
        numerical_cuda_check(cudaMemcpyAsync(chunk->status, status + offset, statuses,
                                             cudaMemcpyHostToDevice, stream), "copy photon statuses");
        if (usage != NULL) {
            for (long i = 0; i < rays; ++i)
                chunk->host_usage[i] = usage[photon_indices[offset + i]];
            numerical_cuda_check(cudaMemcpyAsync(chunk->usage, chunk->host_usage,
                                 (size_t)rays * sizeof(*usage), cudaMemcpyHostToDevice, stream),
                                 "copy frozen-endpoint diagnostics");
        } // END IF: copy earlier endpoint requests

        for (int stage = 1; stage <= 6; ++stage) {
            numerical_hermite_stage_cuda(cuda->commondata, cuda->params, *spatial, cuda->window,
                chunk->stage, chunk->status, @TIME_ARGS@ chunk->usage, chunk->metric,
                chunk->geometry, chunk->gradient, stage, rays, capacity, s);
            calculate_ode_rhs_kernel_numerical_cuda(chunk->stage, chunk->metric, chunk->geometry,
                @RHS_TIME_ARGS@ chunk->derivatives, stage, rays, capacity, s);
            if (stage < 6)
                rkf45_stage_update_numerical_cuda(chunk->anchor, chunk->derivatives, chunk->step,
                    stage, (int)rays, chunk->stage, capacity, s);
        } // END LOOP: six RKF45 stages

        numerical_cuda_check(cudaMemcpy2DAsync(derivatives + offset, host_pitch,
                            chunk->derivatives, device_pitch, width, 54, cudaMemcpyDeviceToHost, stream),
                            "read RKF45 derivatives");
        numerical_cuda_check(cudaMemcpyAsync(status + offset, chunk->status, statuses,
                                             cudaMemcpyDeviceToHost, stream), "read trial statuses");
        if (gradient_max != NULL)
            numerical_cuda_check(cudaMemcpyAsync(gradient_max + offset, chunk->gradient, width,
                                                 cudaMemcpyDeviceToHost, stream), "read metric derivative maxima");
        if (usage != NULL)
            numerical_cuda_check(cudaMemcpyAsync(chunk->host_usage, chunk->usage,
                                 (size_t)rays * sizeof(*usage), cudaMemcpyDeviceToHost, stream),
                                 "read frozen-endpoint diagnostics");
    } // END LOOP: launch both streams

    for (int s = 0; s < 2; ++s) {
        const long offset = s * capacity;
        const long rays = NRPYMIN(capacity, count - offset);
        if (rays <= 0) break;
        numerical_cuda_check(cudaStreamSynchronize(streams[s]), "finish RKF45 stages");
        if (usage != NULL)
            for (long i = 0; i < rays; ++i)
                usage[photon_indices[offset + i]] = cuda->chunks[s].host_usage[i];
    } // END LOOP: collect both streams
} // END FUNCTION: numerical_cuda_stage_attempts

/**
 * Report CUDA work and release device state after the last tile.
 *
 * @param[in,out] cuda CUDA photon workspace, or NULL.
 */
void numerical_cuda_free(NumericalCudaWorkspace *cuda) {
    if (cuda == NULL) return;
    printf("CUDA photon attempts by stream: %llu, %llu. Spacetime windows: %llu. Slice uploads: %llu; slices reused: %llu.\n",
           (unsigned long long)cuda->attempts[0], (unsigned long long)cuda->attempts[1],
           (unsigned long long)cuda->window_changes, (unsigned long long)cuda->uploaded_slices,
           (unsigned long long)cuda->reused_slices);
    for (int s = 0; s < 2; ++s) {
        NumericalCudaChunk *chunk = &cuda->chunks[s];
        BHAH_FREE_DEVICE(chunk->anchor);
        BHAH_FREE_DEVICE(chunk->stage);
        BHAH_FREE_DEVICE(chunk->metric);
        BHAH_FREE_DEVICE(chunk->geometry);
        BHAH_FREE_DEVICE(chunk->derivatives);
        BHAH_FREE_DEVICE(chunk->step);
        BHAH_FREE_DEVICE(chunk->time);
        BHAH_FREE_DEVICE(chunk->status);
        BHAH_FREE_DEVICE(chunk->gradient);
        BHAH_FREE_DEVICE(chunk->usage);
        if (chunk->host_usage != NULL)
            BHAH_FREE_PINNED(chunk->host_usage);
        numerical_cuda_check(cudaStreamDestroy(streams[s]), "destroy numerical photon stream");
    } // END LOOP: release both workspaces
    for (uint64_t i = cuda->window.mapped_first_slice; i < cuda->window.mapped_last_slice_exclusive; ++i)
        BHAH_FREE_DEVICE(cuda->grids[i]);
    free(cuda->grids);
    BHAH_FREE_PINNED(cuda->packed_plane);
    BHAH_FREE_DEVICE(cuda->device_grids);
    BHAH_FREE_DEVICE(cuda->slice_times);
    BHAH_FREE_DEVICE(cuda->commondata);
    BHAH_FREE_DEVICE(cuda->params);
    free(cuda);
} // END FUNCTION: numerical_cuda_free
""".replace("@NORMALIZED@", str(int(normalized_eom)))
        .replace(
            "@TIME_ARGS@", "chunk->time, chunk->step, stage," if normalized_eom else ""
        )
        .replace(
            "@RHS_TIME_ARGS@", "chunk->time, chunk->step," if normalized_eom else ""
        )
    )
