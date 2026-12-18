# nrpy/infrastructures/BHaH/general_relativity/geodesics/normalization_constraint.py
r"""
Generate OpenMP or CUDA kernels that evaluate the trajectory constraint.

The direct kernel contracts the four-velocity or four-momentum with the
covariant metric. For photon diagnostics it can first divide the momentum by
$\alpha p^0$. The normalized photon kernel evaluates $\gamma^{ij}\Pi_i\Pi_j$.

Author: Dalton J. Moone
        daltonmoone **at** gmail **dot** com
"""

import sympy as sp

import nrpy.c_codegen as ccg
import nrpy.c_function as cfc
import nrpy.equations.general_relativity.geodesics.geodesics as geo
import nrpy.helpers.parallelization.utilities as parallel_utils
import nrpy.infrastructures.BHaH.BHaH_defines_h as Bdefines_h
import nrpy.params as par


def normalization_constraint(
    norm_expr: sp.Expr,
    PARTICLE: str,
    normalized_eom: bool = False,
    *,
    scale_photon_momentum: bool = False,
) -> None:
    r"""
    Register a C function and kernel for the trajectory constraint.

    :param norm_expr: SymPy expression for the trajectory normalization constraint.
    :param PARTICLE: The type of particle (e.g., photon or massive).
    :param normalized_eom: Use the normalized photon state $u, \Pi_i$.
    :param scale_photon_momentum: Evaluate the direct photon constraint with
                                 $p^\mu/(\alpha p^0)$.
    :raises ValueError: If the particle type, equation mode, or momentum scaling is unsupported.

    Doctests:
    >>> from unittest.mock import patch
    >>> with patch.dict(cfc.CFunction_dict), patch.dict(par.glb_extras_dict, {"BHaH_defines": {}}):
    ...     normalization_constraint(sp.Symbol("PiD1")**2, "photon", normalized_eom=True)
    ...     generated = cfc.CFunction_dict["normalization_constraint_photon_normalized"].full_function
    >>> "const double PiD1 = d_f_bundle[IDX_LOCAL(6, c, bundle_stride)]" in generated
    True
    >>> with patch.dict(cfc.CFunction_dict, clear=True), patch.dict(par.glb_extras_dict, {"BHaH_defines": {}}):
    ...     direct_constraint = geo.GeodesicEquations.normalization_constraint()
    ...     normalization_constraint(direct_constraint, "photon")
    ...     normalization_constraint(direct_constraint, "photon", scale_photon_momentum=True)
    ...     direct_functions = sorted(cfc.CFunction_dict)
    ...     definitions = par.glb_extras_dict["BHaH_defines"]["normalization_constraint"]
    >>> direct_functions
    ['normalization_constraint_photon', 'photon_null_residual_direct']
    >>> definitions.count("} normalization_constraint_t;")
    1
    """
    if PARTICLE == "massive":
        vec_desc = r"4-velocity \f$u^\mu\f$"
        expected_val = "-1.0"
    elif PARTICLE == "photon":
        vec_desc = r"4-momentum \f$p^\mu\f$"
        expected_val = "0.0"
    else:
        raise ValueError(f"Unsupported PARTICLE: {PARTICLE}")

    # Step 1: Select CUDA or OpenMP.
    parallelization = par.parval_from_str("parallelization")
    name = f"normalization_constraint_{PARTICLE}"
    vector_names = [f"vU{i}" for i in range(4)]
    if scale_photon_momentum:
        if PARTICLE != "photon" or normalized_eom:
            raise ValueError("Scaling by alpha*p^0 requires direct photon momentum.")
        name = "photon_null_residual_direct"
        vec_desc = r"photon momentum scaled by \f$\alpha p^0\f$"
    if normalized_eom:
        if PARTICLE != "photon" or parallelization != "openmp":
            raise ValueError(
                "Normalized constraint evaluation requires OpenMP photons."
            )
        if not isinstance(norm_expr, sp.Expr):
            raise ValueError("norm_expr must be a valid SymPy expression.")
        name += "_normalized"
        vector_names = ["u", "PiD0", "PiD1", "PiD2"]
        expected_val = "1.0"
        vec_desc = r"normalized photon momentum \f$\Pi_i\f$"

    norm_struct_def = r"""
    //==========================================
    // NORMALIZATION CONSTRAINT STRUCTURE
    //==========================================
    // Defines the physical normalization constraint evaluated along a trajectory.
    typedef struct {
        double C;   // Trajectory normalization scalar.
    } normalization_constraint_t; // END STRUCT: normalization_constraint_t
    """

    # Launch validation and trajectory diagnostics share this definition.
    if "normalization_constraint" not in par.glb_extras_dict.get("BHaH_defines", {}):
        Bdefines_h.register_BHaH_defines("normalization_constraint", norm_struct_def)

    # Define the highly optimized math evaluation block.
    math_kernel = ccg.c_codegen(
        [norm_expr],
        ["d_norm_bundle[c].C"],
        enable_cse=True,
        verbose=False,
        include_braces=False,
    )
    if parallelization == "cuda":
        math_kernel = math_kernel.replace("SIMD", "CUDA")

    # Define the C-kernel name string.
    kernel_name = f"{name}_kernel"

    arg_dict = {
        "d_f_bundle": "const double *restrict",
        "d_metric_bundle": "const double *restrict",
        "d_norm_bundle": "normalization_constraint_t *restrict",
        "current_chunk_size": "const long int",
        "bundle_stride": "const long int",
    }

    # Dynamically generate the unpacking logic based on the specific vector coordinates.
    preamble_lines = [
        "    //==========================================",
        "    // LOAD STATE-VECTOR COMPONENTS",
        "    //==========================================",
    ]

    for i, component in enumerate(vector_names, start=4):
        input_name = f"pU{i - 4}" if scale_photon_momentum else component
        preamble_lines.append(
            f"    const double {input_name} = d_f_bundle[IDX_LOCAL({i}, c, bundle_stride)];"
        )
        preamble_lines.append(f"    (void){input_name};")

    # Map the metric tensor components.
    k = 0
    for i in range(4):
        for j in range(i, 4):
            preamble_lines.append(
                f"    const double metric_g4DD{i}{j} = d_metric_bundle[IDX_LOCAL({k}, c, bundle_stride)]; // Metric tensor component $g_{{{i}{j}}}$ evaluated from memory."
            )
            preamble_lines.append(
                f"    (void)metric_g4DD{i}{j}; // Suppress unused variable warning for $g_{{{i}{j}}}$."
            )
            k += 1

    preamble = "\n".join(preamble_lines)

    if scale_photon_momentum:
        inverse_lapse_code = ccg.c_codegen(
            [1 / geo.GeodesicEquations.photon_normal_observer_lapse()],
            ["const double inverse_lapse"],
            enable_cse=True,
            verbose=False,
            include_braces=False,
            cse_varprefix="lapse",
        )
        invalid_state_action = "return;" if parallelization == "cuda" else "continue;"
        preamble += f"""
    {inverse_lapse_code}
    if (!(inverse_lapse > 0.0) || !isfinite(inverse_lapse) ||
        pU0 == 0.0 || !isfinite(pU0)) {{
        d_norm_bundle[c].C = NAN;
        {invalid_state_action}
    }}
    const double vU0 = inverse_lapse;
    const double vU1 = (pU1 / pU0) * inverse_lapse;
    const double vU2 = (pU2 / pU0) * inverse_lapse;
    const double vU3 = (pU3 / pU0) * inverse_lapse;
"""

    # Step 2: The kernel
    if parallelization == "cuda":
        loop_preamble = """
    //==========================================
    // CUDA THREAD IDENTIFICATION
    //==========================================
    // The identifier $c$ maps directly to a unique particle index in the global VRAM batch.
    const long int c = blockIdx.x * blockDim.x + threadIdx.x; // Global thread evaluation index $c$.

    // Guard prevents out-of-bounds VRAM access for threads exceeding the active chunk.
    if (c >= current_chunk_size) return;
    """
        loop_postamble = ""
    else:
        loop_preamble = """
    //==========================================
    // OPENMP PARALLEL LOOP
    //==========================================
    // Distribute particle trajectories across available CPU threads for parallel evaluation.
    #pragma omp parallel for if(current_chunk_size > 1)
    for(long int c = 0; c < current_chunk_size; c++) {
    """
        loop_postamble = "    } // END LOOP: for c over current chunk"

    core_math = f"""
    //==========================================
    // MACRO DEFINITIONS
    //==========================================
    // IDX_LOCAL maps a component to the flattened state array using SoA layout.
    // Layout: [Component][RayID]
    #ifndef IDX_LOCAL
    #define IDX_LOCAL(comp, ray_id, N) ((comp) * (N) + (ray_id))
    #endif

    {preamble}

    //==========================================
    // CONSTRAINT EVALUATION
    //==========================================
    // Evaluates the analytic SymPy expression for the normalization constraint.
    {math_kernel}
    """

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

    # Generate the kernel definition and the internal launch string.
    prefunc, launch_body = parallel_utils.generate_kernel_and_launch_code(
        kernel_name=kernel_name,
        kernel_body=kernel_body,
        arg_dict_cuda=arg_dict,
        arg_dict_host=arg_dict,
        parallelization=parallelization,
        launch_dict=launch_dict,
        thread_tiling_macro_suffix="DEFAULT",
        cfunc_decorators="__global__" if parallelization == "cuda" else "",
    )

    # Variables strictly ordered immediately prior to registration
    includes = ["BHaH_defines.h", "BHaH_function_prototypes.h", "math.h"]

    stream_description = (
        "CUDA stream index." if parallelization == "cuda" else "Unused on OpenMP."
    )
    desc = rf"""Computes the normalization constraint for a batch of trajectories.
    @param[in] d_f_bundle Input photon or particle state array.
    @param[in] d_metric_bundle Input array of symmetric covariant metric components \f$g_{{\mu\nu}}\f$.
    @param[out] d_norm_bundle Output normalization residuals.
    @param current_chunk_size Number of active trajectories in this ray chunk.
    @param bundle_stride Distance between successive array components.
    @param stream_idx {stream_description}

    Expected Value: {expected_val} for {vec_desc}."""

    cfunc_type = "void"

    params = (
        "const double *restrict d_f_bundle, "
        "const double *restrict d_metric_bundle, "
        "normalization_constraint_t *restrict d_norm_bundle, "
        "const long int current_chunk_size, "
        "const long int bundle_stride, const int stream_idx"
    )

    include_CodeParameters_h = False

    body = launch_body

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


if __name__ == "__main__":
    import doctest
    import sys

    results = doctest.testmod()
    if results.failed > 0:
        print(f"Doctest failed: {results.failed} of {results.attempted} test(s)")
        sys.exit(1)
    else:
        print(f"Doctest passed: All {results.attempted} test(s) passed")
