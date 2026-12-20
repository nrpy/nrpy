# nrpy/infrastructures/BHaH/general_relativity/geodesics/photon/rkf45_stage_update.py
r"""
Provides the native kernel and host-side orchestrator for the RKF45 Stage Update.

This module provides the computational kernel responsible for evaluating the intermediate
stages of the Runge-Kutta-Fehlberg 4(5) algorithm for relativistic photon ray tracing.
The step size is loaded into local variables, minimizing repeated
memory accesses during the 9-component tensor loop. The implementation explicitly
branches based on the RKF45 stage index; stage 6 needs no intermediate state because
finalization follows immediately. It uses fused multiply-add intrinsics to calculate
the intermediate Runge-Kutta stages. The update operates on the
mode-independent nine-component photon state: direct geodesic and normalized
evolution choose their state interpretation when generating the RHS. Finally,
writing the calculated update directly to memory enforces the split-pipeline
communication constraint required for the architecture.

Author: Dalton J. Moone
        daltonmoone **at** gmail **dot** com
"""

import nrpy.c_function as cfc
import nrpy.helpers.parallelization.utilities as parallel_utils
import nrpy.params as par
from nrpy.infrastructures.BHaH.general_relativity.geodesics.photon.numerical_rkf45_cuda import (
    register_numerical_cuda_stage,
)

# Fehlberg stage abscissae, in the order used by the state update.
RKF45_STAGE_TIME_FRACTIONS = "{0.0, 1.0 / 4.0, 3.0 / 8.0, 12.0 / 13.0, 1.0, 1.0 / 2.0}"


def rkf45_stage_update(host_trial: bool = False, numerical_cuda: bool = False) -> None:
    r"""
    Orchestrates the global memory kernel for RKF45 intermediate stage updates.

    The kernel reads the base nine-component state and its computed derivative
    vectors from memory bundles, applies the Butcher Tableau coefficients, and
    writes the resulting temporary state for the next interpolation step.

    :param host_trial: Whether to register the host evaluator for a CUDA project.
    :param numerical_cuda: Whether to also register the numerical CUDA launcher.
    """
    parallelization = "openmp" if host_trial else par.parval_from_str("parallelization")
    name = "rkf45_stage_update_host_trial" if host_trial else "rkf45_stage_update"

    arg_dict_cuda = {
        "d_f_start": "const double *restrict",
        "d_k_bundle": "const double *restrict",
        "d_h": "const double *restrict",
        "stage": "const int",
        "chunk_size": "const int",
        "d_f_temp": "double *restrict",
    }

    arg_dict_host = {
        "d_f_start": "const double *restrict",
        "d_k_bundle": "const double *restrict",
        "d_h": "const double *restrict",
        "stage": "const int",
        "chunk_size": "const int",
        "d_f_temp": "double *restrict",
    }

    arg_dict_cuda["bundle_stride"] = "const long int"
    arg_dict_host["bundle_stride"] = "const long int"

    if parallelization == "cuda":
        loop_preamble = """
    //==========================================
    // CUDA THREAD IDENTIFICATION
    //==========================================
    // Thread index $i$ maps to a unique photon ray to ensure coalesced VRAM access.
    const long int i = blockIdx.x * blockDim.x + threadIdx.x; // Global thread index $i$.

    // Guard prevents out-of-bounds VRAM access for threads exceeding the active chunk.
    if (i >= chunk_size) return; // Exits if thread index $i$ exceeds $chunk_size$.
    """
        loop_postamble = ""
    else:
        loop_preamble = """
    //==========================================
    // OPENMP LOOP ARCHITECTURE
    //==========================================
    // Distribute photon rays across available CPU threads for parallel evaluation.
    #pragma omp parallel for if(chunk_size > 1)
    for(long int i = 0; i < chunk_size; i++) { // Thread index $i$ maps to a unique photon ray.
    """
        loop_postamble = "    } // END LOOP: for i over chunk_size rays"

    core_math = r"""
    //==========================================
    // MACRO DEFINITIONS FOR BUNDLE ACCESS
    //==========================================
    // Mapping function for the mode-independent nine-component state bundle.
    #define IDX_F(c, ray_id) ((c) * bundle_stride + (ray_id))

    // Mapping function for the RKF45 derivative bundle.
    #define IDX_K(s, c, ray_id) ((s) * 9 * bundle_stride + (c) * bundle_stride + (ray_id))

    //==========================================
    // STATE LOADING
    //==========================================
    // Loading step size $h$ into local registers minimizes repeated global memory accesses during the 9-component loop.
    const double h = ReadCUDA(&d_h[i]); // Local register for step size $h$.

    //==========================================
    // BUTCHER TABLEAU EVALUATION
    //==========================================
    // Fused multiply-add intrinsics evaluate the intermediate Runge-Kutta stages.

    // Stage 6 is followed immediately by finalization, so no intermediate state is needed.
    if (stage != 6) {
        int comp; // Loop index for iterating over the tensor components.
        for (comp = 0; comp < 9; ++comp) {

            // Load the base state component $f_{start}$ from memory.
            const double f_n = ReadCUDA(&d_f_start[IDX_F(comp, i)]); // Component of the base state $f_{start}$.

            // Accumulator for the intermediate state update.
            double update_val = 0.0; // Accumulates weighted stage derivatives.

            // Apply coefficients based on the current RKF45 stage.
            switch (stage) {
            case 1:
            // Compute intermediate state for $k_2$.
            update_val = MulCUDA(0.25, ReadCUDA(&d_k_bundle[IDX_K(0, comp, i)])); // Applies the $k_1$ coefficient.
            break;
            case 2:
            // Compute intermediate state for $k_3$.
            update_val = FusedMulAddCUDA(0.09375, ReadCUDA(&d_k_bundle[IDX_K(0, comp, i)]),
                                        MulCUDA(0.28125, ReadCUDA(&d_k_bundle[IDX_K(1, comp, i)]))); // Applies the $k_1$ and $k_2$ coefficients.
            break;
            case 3:
            // Compute intermediate state for $k_4$.
            update_val = FusedMulAddCUDA(1932.0 / 2197.0, ReadCUDA(&d_k_bundle[IDX_K(0, comp, i)]),
                                        FusedMulAddCUDA(-7200.0 / 2197.0, ReadCUDA(&d_k_bundle[IDX_K(1, comp, i)]),
                                                        MulCUDA(7296.0 / 2197.0, ReadCUDA(&d_k_bundle[IDX_K(2, comp, i)])))); // Applies the $k_1$, $k_2$, and $k_3$ coefficients.
            break;
            case 4:
            // Compute intermediate state for $k_5$.
            update_val = FusedMulAddCUDA(439.0 / 216.0, ReadCUDA(&d_k_bundle[IDX_K(0, comp, i)]),
                                        FusedMulAddCUDA(-8.0, ReadCUDA(&d_k_bundle[IDX_K(1, comp, i)]),
                                                        FusedMulAddCUDA(3680.0 / 513.0, ReadCUDA(&d_k_bundle[IDX_K(2, comp, i)]),
                                                                        MulCUDA(-845.0 / 4104.0, ReadCUDA(&d_k_bundle[IDX_K(3, comp, i)]))))); // Applies coefficients up to $k_4$.
            break;
            case 5:
            // Compute intermediate state for $k_6$.
            update_val = FusedMulAddCUDA(-8.0 / 27.0, ReadCUDA(&d_k_bundle[IDX_K(0, comp, i)]),
                                        FusedMulAddCUDA(2.0, ReadCUDA(&d_k_bundle[IDX_K(1, comp, i)]),
                                                        FusedMulAddCUDA(-3544.0 / 2565.0, ReadCUDA(&d_k_bundle[IDX_K(2, comp, i)]),
                                                                        FusedMulAddCUDA(1859.0 / 4104.0, ReadCUDA(&d_k_bundle[IDX_K(3, comp, i)]),
                                                                                        MulCUDA(-0.275, ReadCUDA(&d_k_bundle[IDX_K(4, comp, i)])))))); // Applies coefficients up to $k_5$.
            break;
            } // END SWITCH: apply RKF45 coefficients

            //==========================================
            // GLOBAL MEMORY WRITE
            //==========================================
            // Writing the computed update $f_{temp} = f_n + h \times update_val$ to global memory strictly enforces the split-pipeline communication constraint.
            const double f_result = FusedMulAddCUDA(h, update_val, f_n); // Computes the step update and stores it in $f_{result}$.

            // Write the intermediate state $f_{temp}$ to the destination bundle in memory.
            WriteCUDA(&d_f_temp[IDX_F(comp, i)], f_result); // Writes $f_{temp}$ to global memory.
        } // END LOOP: nine photon state components
    } // END IF: stage != 6

    //==========================================
    // MACRO CLEANUP
    //==========================================
    // Undefine macros to ensure hermetic compilation and prevent redefinition errors.
    #undef IDX_F
    #undef IDX_K
    """

    if host_trial:
        core_math = (
            "#define ReadCUDA(ptr) (*(ptr))\n"
            "#define WriteCUDA(ptr, value) (*(ptr) = (value))\n"
            "#define MulCUDA(a, b) ((a) * (b))\n"
            "#define FusedMulAddCUDA(a, b, c) fma((a), (b), (c))\n"
            + core_math
            + "\n#undef ReadCUDA\n#undef WriteCUDA\n#undef MulCUDA\n#undef FusedMulAddCUDA\n"
        )

    if numerical_cuda:
        register_numerical_cuda_stage(
            "rkf45_stage_update_numerical_cuda",
            arg_dict_cuda,
            core_math,
            """Update the intermediate RKF45 state.
@param[in] d_f_start State at the start of the attempt.
@param[in] d_k_bundle RKF45 stage derivatives.
@param[in] d_h Per-photon step sizes.
@param stage Current RKF45 stage.
@param chunk_size Number of photons.
@param[out] d_f_temp Intermediate state.
@param bundle_stride Distance between state components.
""",
        )

    kernel_body = f"{loop_preamble}\n{core_math}\n{loop_postamble}"

    launch_dict = {
        "threads_per_block": ["256", "1", "1"],
        "blocks_per_grid": ["(chunk_size + 256 - 1) / 256", "1", "1"],
        "stream": "stream_idx",
    }

    prefunc, launch_code = parallel_utils.generate_kernel_and_launch_code(
        kernel_name=f"{name}_kernel",
        kernel_body=kernel_body,
        arg_dict_cuda=arg_dict_cuda,
        arg_dict_host=arg_dict_host,
        parallelization=parallelization,
        launch_dict=launch_dict,
        cfunc_decorators="__global__" if parallelization == "cuda" else "",
    )

    includes = ["BHaH_defines.h", "BHaH_function_prototypes.h"]
    if parallelization == "cuda":
        includes.append("cuda_intrinsics.h")

    desc = r""" Orchestrates the memory kernel for RKF45 intermediate stage updates.

    @param[in] d_f_start Base nine-component photon state array.
    @param[in] d_k_bundle Array of RKF45 stage derivatives.
    @param[in] d_h Pointer to the step size array $h$ in memory.
    @param stage The current RKF45 stage index ($1-6$).
    @param chunk_size Number of active photons in the current chunk.
    @param[out] d_f_temp Output array for the RKF45 stage state.
    @param bundle_stride Stride between successive state components.
    @param stream_idx The active execution stream identifier.
    """

    cfunc_type = "void"

    params = (
        "const double *restrict d_f_start, "
        "const double *restrict d_k_bundle, "
        "const double *restrict d_h, "
        "const int stage, "
        "const int chunk_size, "
        "double *restrict d_f_temp, "
        "const long int bundle_stride, "
        "const int stream_idx"
    )

    include_CodeParameters_h = False

    body = f"""
    //==========================================
    // HOST-SIDE ORCHESTRATION
    //==========================================
    // Wraps the generated launch code to initiate the execution kernel.
    {launch_code}
    """

    cfc.register_CFunction(
        prefunc=prefunc,
        includes=includes,
        desc=desc,
        cfunc_type=cfunc_type,
        name=name,
        params=params,
        include_CodeParameters_h=include_CodeParameters_h,
        body=body,
    )
    if parallelization == "cuda":
        rkf45_stage_update(host_trial=True)


if __name__ == "__main__":
    import doctest
    import sys

    results = doctest.testmod()
    if results.failed > 0:
        print(f"Doctest failed: {results.failed} of {results.attempted} test(s)")
        sys.exit(1)
    else:
        print(f"Doctest passed: All {results.attempted} test(s) passed")
