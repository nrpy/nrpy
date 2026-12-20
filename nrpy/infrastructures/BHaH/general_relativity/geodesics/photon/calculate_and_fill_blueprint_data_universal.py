# nrpy/infrastructures/BHaH/general_relativity/geodesics/photon/calculate_and_fill_blueprint_data_universal.py
"""
Define blueprint-record output for completed photon trajectories.

This module copies final photon state and termination data from flattened
Structure-of-Arrays bundles into persistent blueprint records. Escaped rays
receive celestial-sphere angles; plane diagnostics and normalized image-sample
coordinates remain available for other outcomes. Fixed-size chunks bound the
working memory used by CPU and CUDA execution.

The implementation relies on out-of-bounds execution guards to prevent invalid memory
accesses for processing units that exceed the active chunk size. Final exit statuses
are synchronized directly into a persistent blueprint array, and existing results are
pre-loaded into staging buffers to prevent overwriting valid memory with uninitialized
data during asynchronous transfers.

Author: Dalton J. Moone
        daltonmoone **at** gmail **dot** com
"""

import nrpy.c_function as cfc
import nrpy.helpers.parallelization.utilities as parallel_utils
import nrpy.params as par
from nrpy.helpers.loop import loop


def calculate_and_fill_blueprint_data_universal(
    normalized_eom: bool = False,
) -> None:
    """
    Compute universal blueprint data for photon trajectories.

    :param normalized_eom: Whether coordinate time is stored in the
        integration-parameter tracker instead of state slot ``f[0]``.

    Doctests:
    >>> from unittest.mock import patch
    >>> with patch.dict(cfc.CFunction_dict, clear=True), patch.object(par.glb_params_dict["parallelization"], "value"):
    ...     for backend, suffix in (("openmp", ""), ("cuda", "_DEVICE")):
    ...         cfc.CFunction_dict.clear()
    ...         par.set_parval_from_str("parallelization", backend)
    ...         calculate_and_fill_blueprint_data_universal()
    ...         source = cfc.CFunction_dict["calculate_and_fill_blueprint_data_universal"].full_function
    ...         for field in ("f", "integration_param", "status", "result"):
    ...             assert f"BHAH_MALLOC{suffix}(d_{field}_bundle," in source
    ...             assert f"BHAH_FREE{suffix}(d_{field}_bundle)" in source
    ...         assert ("cudaMemcpyHostToDevice" in source) == (backend == "cuda")
    """
    kernel_name = "calculate_and_fill_blueprint_data_universal_kernel"
    parallelization = par.parval_from_str("parallelization")

    arg_dict_cuda = {
        "d_f_bundle": "const double *restrict",
        "d_integration_param_bundle": "const double *restrict",
        "d_status_bundle": "const termination_type_t *restrict",
        "d_result_bundle": "blueprint_data_t *restrict",
        "current_chunk_size": "const long int",
    }

    arg_dict_host = {
        "d_f_bundle": "const double *restrict",
        "d_integration_param_bundle": "const double *restrict",
        "d_status_bundle": "const termination_type_t *restrict",
        "d_result_bundle": "blueprint_data_t *restrict",
        "current_chunk_size": "const long int",
    }

    if parallelization == "cuda":
        loop_preamble = """
    //==========================================
    // CUDA THREAD IDENTIFICATION
    //==========================================
    // The identifier $c$ represents the global thread index mapped to a specific photon ray.
    const long int c = blockIdx.x * blockDim.x + threadIdx.x; // Thread index $c$ maps to photon ID.

    // Guard prevents out-of-bounds VRAM access for threads exceeding the active chunk.
    if (c >= current_chunk_size) return; // Fatal unrecoverable error: Out-of-bounds thread execution aborted.
    """
        loop_postamble = ""
    else:
        loop_preamble = """
    //==========================================
    // OPENMP LOOP ARCHITECTURE
    //==========================================
    // Distribute photon rays across available CPU threads for parallel evaluation.
    #pragma omp parallel for
    for(long int c = 0; c < current_chunk_size; c++) { // Thread index $c$ maps to photon ID.
    """
        loop_postamble = "    } // END LOOP: for c over current_chunk_size"

    terminal_state_assignment = (
        r"""
        d_result_bundle[c].t_f = d_integration_param_bundle[c];
        d_result_bundle[c].L_f = d_f_bundle[IDX_LOCAL(0, c, BUNDLE_CAPACITY)];
"""
        if normalized_eom
        else r"""
        d_result_bundle[c].t_f = d_f_bundle[IDX_LOCAL(0, c, BUNDLE_CAPACITY)];
        d_result_bundle[c].L_f = d_integration_param_bundle[c];
"""
    )

    core_math = r"""
    //==========================================
    // MACRO DEFINITIONS
    //==========================================
    // IDX_LOCAL maps a component to the flattened state bundle using SoA layout.
    // Layout: [Component][RayID]
    #ifndef IDX_LOCAL
    #define IDX_LOCAL(c, ray_id, N) ((c) * (N) + (ray_id))
    #endif

    //==========================================
    // STATUS SYNCHRONIZATION
    //==========================================
    // Synchronize final exit status directly into the persistent blueprint
    // array. main_batch writes the immutable normalized image-sample location
    // immediately before serialization.
    d_result_bundle[c].termination_type = d_status_bundle[c]; // Stores final termination state.

    //==========================================
    // TERMINATION STATE RECORD
    //==========================================
    // Preserve the reconstructed terminal-plane event already stored in the blueprint.
    // All other termination modes record the final evolved state.
    if (d_status_bundle[c] != STOP_CONDITION_TERMINAL_PLANE) {
{terminal_state_assignment}
    } // END IF: record final photon state

    //==========================================
    // EVENT DETECTION & TERMINATION CHECKS
    //==========================================
    // The numerical integrator has already written the containing horizon ID in y_t.
    if (d_status_bundle[c] == STOP_CONDITION_INSIDE_APPARENT_HORIZON)
        d_result_bundle[c].z_t = NAN;

    // === Termination Dispatch: Celestial Sphere (Escape) ===
    if (d_status_bundle[c] == STOP_CONDITION_COORD_RADIUS_EXCEEDED) {
        // Unpack final coordinates from the bundled state vector $f^mu$ in memory.
        const double x_final = d_f_bundle[IDX_LOCAL(1, c, BUNDLE_CAPACITY)]; // Photon $x$-coordinate.
        const double y_final = d_f_bundle[IDX_LOCAL(2, c, BUNDLE_CAPACITY)]; // Photon $y$-coordinate.
        const double z_final = d_f_bundle[IDX_LOCAL(3, c, BUNDLE_CAPACITY)]; // Photon $z$-coordinate.

        // Compute the final radial distance $r = \sqrt{x^2 + y^2 + z^2}$.
        const double r_final = sqrt(x_final*x_final + y_final*y_final + z_final*z_final); // Radial distance $r$.

        //==========================================
        // CELESTIAL PROJECTION
        //==========================================
        // Map the Cartesian escape coordinates to the celestial sphere.
        d_result_bundle[c].final_theta = acos(z_final / r_final); // Polar angle $\theta$ relative to the $z$-axis.
        d_result_bundle[c].final_phi = atan2(y_final, x_final);   // Azimuthal angle $\phi$ in the $x$-$y$ plane.
    } // END IF: d_status_bundle[c] == STOP_CONDITION_COORD_RADIUS_EXCEEDED
    """.replace("{terminal_state_assignment}", terminal_state_assignment)

    kernel_body = f"{loop_preamble}\n{core_math}\n{loop_postamble}"

    launch_dict = {
        "threads_per_block": [
            "BHAH_THREADS_IN_X_DIR_DEFAULT",
            "BHAH_THREADS_IN_Y_DIR_DEFAULT",
            "BHAH_THREADS_IN_Z_DIR_DEFAULT",
        ],
        "blocks_per_grid": [
            "(current_chunk_size + BHAH_THREADS_IN_X_DIR_DEFAULT - 1) / BHAH_THREADS_IN_X_DIR_DEFAULT",
            "1",
            "1",
        ],
        "stream": "stream_idx",
    }

    prefunc, launch_body = parallel_utils.generate_kernel_and_launch_code(
        kernel_name=kernel_name,
        kernel_body=kernel_body,
        arg_dict_cuda=arg_dict_cuda,
        arg_dict_host=arg_dict_host,
        parallelization=parallelization,
        launch_dict=launch_dict,
        thread_tiling_macro_suffix="DEFAULT",
        cfunc_decorators="__global__" if parallelization == "cuda" else "",
    )

    # Determine correct memory transfer semantics based on the target architecture.
    if parallelization == "cuda":
        allocate = "BHAH_MALLOC_DEVICE"
        release = "BHAH_FREE_DEVICE"
        memcpy_status = "cudaMemcpy(d_status_bundle, all_photons->status + start_idx, sizeof(termination_type_t) * current_chunk_size, cudaMemcpyHostToDevice);"
        memcpy_f = "cudaMemcpy(d_f_bundle + (m * BUNDLE_CAPACITY), all_photons->f + (m * num_rays) + start_idx, sizeof(double) * current_chunk_size, cudaMemcpyHostToDevice);"
        memcpy_integration_param = "cudaMemcpy(d_integration_param_bundle, all_photons->integration_param + start_idx, sizeof(double) * current_chunk_size, cudaMemcpyHostToDevice);"
        memcpy_result_in = "cudaMemcpy(d_result_bundle, result + start_idx, sizeof(blueprint_data_t) * current_chunk_size, cudaMemcpyHostToDevice);"
        memcpy_result_out = "cudaMemcpy(result + start_idx, d_result_bundle, sizeof(blueprint_data_t) * current_chunk_size, cudaMemcpyDeviceToHost);"
        transfer_comment_in = "//==========================================\n        // MEMORY TRANSFER (HOST TO DEVICE)\n        //=========================================="
        transfer_comment_out = "//==========================================\n        // MEMORY TRANSFER (DEVICE TO HOST)\n        //=========================================="
    else:
        allocate = "BHAH_MALLOC"
        release = "BHAH_FREE"
        memcpy_status = "memcpy(d_status_bundle, all_photons->status + start_idx, sizeof(termination_type_t) * current_chunk_size);"
        memcpy_f = "memcpy(d_f_bundle + (m * BUNDLE_CAPACITY), all_photons->f + (m * num_rays) + start_idx, sizeof(double) * current_chunk_size);"
        memcpy_integration_param = "memcpy(d_integration_param_bundle, all_photons->integration_param + start_idx, sizeof(double) * current_chunk_size);"
        memcpy_result_in = "memcpy(d_result_bundle, result + start_idx, sizeof(blueprint_data_t) * current_chunk_size);"
        memcpy_result_out = "memcpy(result + start_idx, d_result_bundle, sizeof(blueprint_data_t) * current_chunk_size);"
        transfer_comment_in = "//==========================================\n        // MEMORY TRANSFER (HOST TO STAGING BUFFER)\n        //=========================================="
        transfer_comment_out = "//==========================================\n        // MEMORY TRANSFER (STAGING BUFFER TO HOST)\n        //=========================================="

    loop_body = f"""
    // Variable current_chunk_size defines the active range for the current streaming bundle.
    const long int current_chunk_size = NRPYMIN(num_rays - start_idx, BUNDLE_CAPACITY); // Active chunk size.

    {transfer_comment_in}
    // Transfer the status array for the current bundle to supply the kernel with termination states.
    {memcpy_status} // Transfer of status.

    // Transfer the 9-component state vector $f^mu$ for the current bundle for coordinate unpacking.
    for(int m=0; m<9; m++) {{ // Iterate over the 9 components of the $f^mu$ state vector.
        {memcpy_f} // Transfer of $f^mu$.
    }} // END LOOP: for m over 9 components

    // Transfer the final integration parameters for the current bundle.
    {memcpy_integration_param}

    // Pre-load existing results to prevent overwriting valid memory with garbage during the subsequent transfer.
    {memcpy_result_in} // Transfer of previous results.

    //==========================================
    // KERNEL LAUNCH
    //==========================================
    {launch_body}

    {transfer_comment_out}
    // Retrieve the calculated blueprint results for the current bundle to persist the final data.
    {memcpy_result_out} // Transfer of final results.
    """

    host_loop = loop(
        idx_var="start_idx",
        lower_bound="0",
        upper_bound="num_rays",
        increment="BUNDLE_CAPACITY",
        pragma="",
        loop_body=loop_body,
    )

    # Step 7: Variable Definition
    includes = ["BHaH_defines.h", "BHaH_function_prototypes.h"]
    if parallelization == "cuda":
        includes.append("cuda_intrinsics.h")

    desc = r""" Evaluates the blueprint data for a batch of photon trajectories.
    Detailed algorithm:
    1. Allocates staging buffers for state vectors, status, and results.
    2. Iterates over the global dataset in chunks of BUNDLE_CAPACITY.
    3. Transfers state, computes projections, and transfers results back.
    4. Evaluates final 3D positions onto a celestial sphere \f$(\theta, \phi)\f$ for escaped rays.
    5. Optionally writes one raw double per photon to the final normalization
       sidecar and sparse photon-index/norm-error records for nonterminal
       plane-crossing diagnostics; normalization values are never embedded in
       blueprint records.

    @param[in] all_photons The master Structure of Arrays containing state and status inputs.
    @param num_rays The total number of photon trajectories.
    @param[in,out] result The array of blueprint data structures to be populated.
    @param[in] normalization_abs_by_ray Optional per-ray normalization magnitudes.
    @param[in] norm_abs_bin_path Optional separate normalization-sidecar filename.
    @param[in] normalization_abs_non_terminal_by_ray Optional sparse-event norm values.
    @param[in] non_terminal_norm_recorded Per-ray flags for measured plane norms.
    @param[in] norm_abs_non_terminal_bin_path Optional sparse sidecar filename.
    @param stream_idx The stream index identifier for asynchronous scheduling."""
    cfunc_type = "void"
    name = "calculate_and_fill_blueprint_data_universal"
    params = (
        "const PhotonStateSoA *restrict all_photons, "
        "const long int num_rays, "
        "blueprint_data_t *restrict result, "
        "const double *restrict normalization_abs_by_ray, "
        "const char *restrict norm_abs_bin_path, "
        "const double *restrict normalization_abs_non_terminal_by_ray, "
        "const bool *restrict non_terminal_norm_recorded, "
        "const char *restrict norm_abs_non_terminal_bin_path, "
        "const int stream_idx"
    )
    include_CodeParameters_h = False
    body = f"""
    //==========================================
    // STAGING ALLOCATION
    //==========================================
    // Pointers for the bundled data processing.
    double *d_f_bundle; // Buffer for state vector $f^mu$.
    double *d_integration_param_bundle; // Buffer for integration parameter.
    termination_type_t *d_status_bundle; // Buffer for photon termination status.
    blueprint_data_t *d_result_bundle; // Buffer for calculated blueprint data.

    {allocate}(d_f_bundle, sizeof(double) * 9 * BUNDLE_CAPACITY); // Allocate $f^mu$ buffer.
    {allocate}(d_integration_param_bundle, sizeof(double) * BUNDLE_CAPACITY); // Allocate integration-parameter buffer.
    {allocate}(d_status_bundle, sizeof(termination_type_t) * BUNDLE_CAPACITY); // Allocate status buffer.
    {allocate}(d_result_bundle, sizeof(blueprint_data_t) * BUNDLE_CAPACITY); // Allocate results buffer.

    //==========================================
    // HOST-SIDE PAGINATION LOOP
    //==========================================
    {host_loop}

    //==========================================
    // BUFFER CLEANUP
    //==========================================
    {release}(d_f_bundle); // Free $f^mu$ buffer.
    {release}(d_integration_param_bundle); // Free integration-parameter buffer.
    {release}(d_status_bundle); // Free status buffer.
    {release}(d_result_bundle); // Free results buffer.

    if (normalization_abs_by_ray != NULL && norm_abs_bin_path != NULL &&
        norm_abs_bin_path[0] != '\\0') {{
        FILE *restrict norm_abs_file = fopen(norm_abs_bin_path, "wb");
        if (norm_abs_file == NULL) {{
            fprintf(stderr,
                    "ERROR: Could not open normalization sidecar '%s' for writing.\\n",
                    norm_abs_bin_path);
            exit(1);
        }} // END IF: failed to open normalization sidecar

        const size_t num_written = fwrite(
            normalization_abs_by_ray, sizeof(double), (size_t)num_rays, norm_abs_file);
        if (num_written != (size_t)num_rays) {{
            fprintf(stderr,
                    "ERROR: Failed to write normalization sidecar '%s'; wrote %zu of %ld records.\\n",
                    norm_abs_bin_path,
                    num_written,
                    num_rays);
            fclose(norm_abs_file);
            exit(1);
        }} // END IF: normalization sidecar write count mismatched

        if (fclose(norm_abs_file) != 0) {{
            fprintf(stderr,
                    "ERROR: Could not close normalization sidecar '%s' after writing.\\n",
                    norm_abs_bin_path);
            exit(1);
        }} // END IF: normalization sidecar close failed
    }} // END IF: final norm sidecar inputs present

    if (normalization_abs_non_terminal_by_ray == NULL ||
        non_terminal_norm_recorded == NULL ||
        norm_abs_non_terminal_bin_path == NULL ||
        norm_abs_non_terminal_bin_path[0] == '\\0') {{
        return;
    }} // END IF: sparse sidecar inputs absent

    FILE *restrict non_terminal_norm_file =
        fopen(norm_abs_non_terminal_bin_path, "wb");
    if (non_terminal_norm_file == NULL) {{
        fprintf(stderr,
                "ERROR: Could not open nonterminal normalization sidecar '%s' for writing.\\n",
                norm_abs_non_terminal_bin_path);
        exit(1);
    }} // END IF: failed opening sparse sidecar

    uint64_t non_terminal_record_count = 0;
    for (long int photon_index = 0; photon_index < num_rays; ++photon_index) {{
        if (!non_terminal_norm_recorded[photon_index]) {{
            continue;
        }} // END IF: photon did not cross plane

        const uint64_t serialized_photon_index = (uint64_t)photon_index;
        const double norm_error =
            normalization_abs_non_terminal_by_ray[photon_index];
        if (!isfinite(norm_error) ||
            fwrite(&serialized_photon_index, sizeof(serialized_photon_index), 1,
                   non_terminal_norm_file) != 1 ||
            fwrite(&norm_error, sizeof(norm_error), 1, non_terminal_norm_file) != 1) {{
            fprintf(stderr,
                    "ERROR: Failed to write nonterminal normalization record %ld to '%s'.\\n",
                    photon_index,
                    norm_abs_non_terminal_bin_path);
            fclose(non_terminal_norm_file);
            exit(1);
        }} // END IF: sparse nonterminal record write failed
        non_terminal_record_count++;
    }} // END LOOP: write sparse nonterminal normalization records

    if (fclose(non_terminal_norm_file) != 0) {{
        fprintf(stderr,
                "ERROR: Could not close nonterminal normalization sidecar '%s' after writing.\\n",
                norm_abs_non_terminal_bin_path);
        exit(1);
    }} // END IF: sparse nonterminal sidecar close failed

    printf(
        "Wrote %llu nonterminal plane normalization records to %s\\n",
        (unsigned long long)non_terminal_record_count,
        norm_abs_non_terminal_bin_path);
    """

    # Step 8: Function Registration
    cfc.register_CFunction(
        prefunc=prefunc,
        includes=includes + ["<stdio.h>", "<stdlib.h>", "<stdint.h>"],
        desc=desc,
        cfunc_type=cfunc_type,
        name=name,
        params=params,
        include_CodeParameters_h=include_CodeParameters_h,
        body=body,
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
