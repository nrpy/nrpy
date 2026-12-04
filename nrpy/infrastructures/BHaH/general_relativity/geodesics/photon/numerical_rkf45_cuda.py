"""Generate CUDA RKF45 stages and the shared Hermite spacetime window."""

from typing import Dict

import nrpy.c_function as cfc


def register_numerical_cuda_stage(
    name: str, arguments: Dict[str, str], body: str
) -> None:
    """
    Register a numerical photon CUDA launcher using the scalar RKF45 calculation.

    :param name: Registered stage launcher name.
    :param arguments: Ordered scalar and array arguments to the CUDA stage.
    :param body: Per-photon stage calculation.
    """
    params = ", ".join(f"{value} {key}" for key, value in arguments.items())
    cfc.register_CFunction(
        includes=["BHaH_defines.h"],
        prefunc=rf"""
static __global__ void {name}_kernel({params}) {{
    const long int i = (long int)blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= chunk_size) return;
    {body}
}} // END FUNCTION: {name}_kernel
""",
        desc="Launch one numerical photon RKF45 calculation on the selected CUDA stream.",
        cfunc_type="void",
        name=name,
        params=f"{params}, const int stream_idx",
        body=rf"""
    {name}_kernel<<<(chunk_size + 127) / 128, 128, 0, streams[stream_idx]>>>(
        {", ".join(arguments)});
    numerical_cuda_check(cudaGetLastError(), "{name} launch");
""",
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

#define NUMERICAL_TRIAL_ALLOC(ptr, bytes) \
    numerical_cuda_check(cudaMallocHost((void **)&(ptr), (bytes)), "allocate pinned photon data")
#define NUMERICAL_TRIAL_FREE(ptr) \
    numerical_cuda_check(cudaFreeHost(ptr), "release pinned photon data")
#define NUMERICAL_DEVICE_ALLOC(ptr, bytes) \
    numerical_cuda_check(cudaMalloc((void **)&(ptr), (bytes)), "allocate photon or slice data")
#define NUMERICAL_DEVICE_FREE(ptr) \
    numerical_cuda_check(cudaFree(ptr), "release photon or slice data")

typedef struct {
    double *anchor, *stage, *metric, *geometry, *derivatives, *step, *time, *gradient;
    termination_type_t *status;
    synthetic_slice_usage_t *usage, *host_usage;
} NumericalCudaChunk; // END STRUCT: per-stream RKF45 buffers

typedef struct {
    NumericalCudaChunk chunks[2];
    long capacity;
    commondata_struct *commondata;
    params_struct *params;
    NumericalTimeWindowManager window;
    double **grids; // Host list of CUDA addresses, indexed by stored slice.
    const double **device_grids;
    double *slice_times;
    uint64_t uploaded_slices, reused_slices, window_changes, attempts[2];
} NumericalCudaWorkspace; // END STRUCT: device photon workspaces and shared slice cache

static void numerical_cuda_initialize(NumericalCudaWorkspace *cuda,
                                      const NumericalTimeWindowManager *window,
                                      const commondata_struct *commondata,
                                      const params_struct *params,
                                      const long capacity, const bool track_gradient) {
    cuda->capacity = capacity;
    const size_t count = (size_t)window->num_time_slices;
    cuda->grids = (double **)calloc(count, sizeof(*cuda->grids));
    if (cuda->grids == NULL) {
        fprintf(stderr, "ERROR: could not allocate CUDA slice addresses.\n");
        exit(EXIT_FAILURE);
    } // END IF: host slice address allocation failed
    NUMERICAL_DEVICE_ALLOC(cuda->device_grids, count * sizeof(*cuda->device_grids));
    NUMERICAL_DEVICE_ALLOC(cuda->slice_times, count * sizeof(double));
    NUMERICAL_DEVICE_ALLOC(cuda->commondata, sizeof(*commondata));
    NUMERICAL_DEVICE_ALLOC(cuda->params, sizeof(*params));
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
        NUMERICAL_DEVICE_ALLOC(chunk->anchor, 9 * size);
        NUMERICAL_DEVICE_ALLOC(chunk->stage, 9 * size);
        NUMERICAL_DEVICE_ALLOC(chunk->metric, 10 * size);
        NUMERICAL_DEVICE_ALLOC(chunk->geometry, 40 * size);
        NUMERICAL_DEVICE_ALLOC(chunk->derivatives, 54 * size);
        NUMERICAL_DEVICE_ALLOC(chunk->step, size);
#if @NORMALIZED@
        NUMERICAL_DEVICE_ALLOC(chunk->time, size);
#endif
        NUMERICAL_DEVICE_ALLOC(chunk->status, (size_t)capacity * sizeof(*chunk->status));
        if (track_gradient) {
            NUMERICAL_DEVICE_ALLOC(chunk->gradient, size);
        } // END IF: track metric derivative maxima
        if (commondata->perform_synthetic_slice_check) {
            const size_t usage_size = (size_t)capacity * sizeof(*chunk->usage);
            NUMERICAL_DEVICE_ALLOC(chunk->usage, usage_size);
            NUMERICAL_TRIAL_ALLOC(chunk->host_usage, usage_size);
        } // END IF: retain frozen-endpoint requests
    } // END LOOP: allocate per-stream numerical RKF45 data
} // END FUNCTION: allocate numerical CUDA workspaces

static void numerical_cuda_map_window(NumericalCudaWorkspace *cuda,
                                      const NumericalTimeWindowManager *window) {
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
            NUMERICAL_DEVICE_FREE(cuda->grids[i]);
            cuda->grids[i] = NULL;
        } // END IF: slice leaves the new time window
    } // END LOOP: release preceding window slices

    const cudaStream_t upload_stream = streams[0];
    for (uint64_t i = first; i < last; ++i) {
        if (i % stride != 0) continue;
        if (cuda->grids[i] != NULL) {
            ++cuda->reused_slices;
            continue;
        } // END IF: retained slice is already in device memory
        const double *grid = time_window_manager_numerical_grid_ptr(window, i);
        if (grid == NULL) {
            fprintf(stderr, "ERROR: saved geometry for CUDA slice %llu is unavailable.\n",
                    (unsigned long long)i);
            exit(EXIT_FAILURE);
        } // END IF: mapped geometry unavailable
        const size_t bytes = (size_t)window->slice_payload_bytes[i];
        NUMERICAL_DEVICE_ALLOC(cuda->grids[i], bytes);
        numerical_cuda_check(cudaMemcpyAsync(cuda->grids[i], grid, bytes,
                                             cudaMemcpyHostToDevice, upload_stream),
                             "upload entering spacetime slice");
        ++cuda->uploaded_slices;
    } // END LOOP: upload entering retained slices
    numerical_cuda_check(cudaMemcpyAsync(cuda->device_grids, cuda->grids,
                                         (size_t)window->num_time_slices * sizeof(*cuda->grids),
                                         cudaMemcpyHostToDevice, upload_stream), "publish shared slice addresses");
    numerical_cuda_check(cudaStreamSynchronize(upload_stream), "finish uploading shared spacetime window");
    ++cuda->window_changes;
    cuda->window.mapped_first_slice = first;
    cuda->window.mapped_last_slice_exclusive = last;
} // END FUNCTION: stage one shared CUDA spacetime window

static void numerical_cuda_stage_attempts(
    NumericalCudaWorkspace *cuda, const azimuthal_symmetry_spatial_lagrange_context_struct *spatial,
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
        } // END IF: carry previous endpoint requests into this attempt

        for (int stage = 1; stage <= 6; ++stage) {
            numerical_hermite_stage_cuda(cuda->commondata, cuda->params, *spatial, cuda->window,
                chunk->stage, chunk->status, @TIME_ARGS@ chunk->usage, chunk->metric,
                chunk->geometry, chunk->gradient, stage, rays, capacity, s);
            calculate_ode_rhs_kernel_numerical_cuda(chunk->stage, chunk->metric, chunk->geometry,
                @RHS_TIME_ARGS@ chunk->derivatives, stage, rays, capacity, s);
            if (stage < 6)
                rkf45_stage_update_numerical_cuda(chunk->anchor, chunk->derivatives, chunk->step,
                    stage, (int)rays, chunk->stage, capacity, s);
        } // END LOOP: six RKF45 interpolation and derivative stages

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
    } // END LOOP: launch both streams in the same time slot

    for (int s = 0; s < 2; ++s) {
        const long offset = s * capacity;
        const long rays = NRPYMIN(capacity, count - offset);
        if (rays <= 0) break;
        numerical_cuda_check(cudaStreamSynchronize(streams[s]), "finish RKF45 stages");
        if (usage != NULL)
            for (long i = 0; i < rays; ++i)
                usage[photon_indices[offset + i]] = cuda->chunks[s].host_usage[i];
    } // END LOOP: finish both streams before host error control
} // END FUNCTION: evaluate the stages for the shared time slot

static void numerical_cuda_free(NumericalCudaWorkspace *cuda) {
    printf("CUDA photon attempts by stream: %llu, %llu. Spacetime windows: %llu. Slice uploads: %llu; slices reused: %llu.\n",
           (unsigned long long)cuda->attempts[0], (unsigned long long)cuda->attempts[1],
           (unsigned long long)cuda->window_changes, (unsigned long long)cuda->uploaded_slices,
           (unsigned long long)cuda->reused_slices);
    for (int s = 0; s < 2; ++s) {
        NumericalCudaChunk *chunk = &cuda->chunks[s];
        NUMERICAL_DEVICE_FREE(chunk->anchor);
        NUMERICAL_DEVICE_FREE(chunk->stage);
        NUMERICAL_DEVICE_FREE(chunk->metric);
        NUMERICAL_DEVICE_FREE(chunk->geometry);
        NUMERICAL_DEVICE_FREE(chunk->derivatives);
        NUMERICAL_DEVICE_FREE(chunk->step);
        NUMERICAL_DEVICE_FREE(chunk->time);
        NUMERICAL_DEVICE_FREE(chunk->status);
        NUMERICAL_DEVICE_FREE(chunk->gradient);
        NUMERICAL_DEVICE_FREE(chunk->usage);
        if (chunk->host_usage != NULL)
            NUMERICAL_TRIAL_FREE(chunk->host_usage);
        numerical_cuda_check(cudaStreamDestroy(streams[s]), "destroy numerical photon stream");
    } // END LOOP: release both workspaces
    for (uint64_t i = cuda->window.mapped_first_slice; i < cuda->window.mapped_last_slice_exclusive; ++i)
        NUMERICAL_DEVICE_FREE(cuda->grids[i]);
    free(cuda->grids);
    NUMERICAL_DEVICE_FREE(cuda->device_grids);
    NUMERICAL_DEVICE_FREE(cuda->slice_times);
    NUMERICAL_DEVICE_FREE(cuda->commondata);
    NUMERICAL_DEVICE_FREE(cuda->params);
} // END FUNCTION: release the numerical CUDA workspaces
""".replace("@NORMALIZED@", str(int(normalized_eom)))
        .replace(
            "@TIME_ARGS@", "chunk->time, chunk->step, stage," if normalized_eom else ""
        )
        .replace(
            "@RHS_TIME_ARGS@", "chunk->time, chunk->step," if normalized_eom else ""
        )
    )
