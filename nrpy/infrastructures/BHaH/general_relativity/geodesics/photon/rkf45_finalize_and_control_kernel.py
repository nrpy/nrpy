# nrpy/infrastructures/BHaH/general_relativity/geodesics/photon/rkf45_finalize_and_control_kernel.py
r"""
Defines the native kernel and host-side orchestrator for the RKF45 Finalize step.

This module provides the computational kernel responsible for calculating the final
5th-order solution, estimating the local truncation error, and executing the adaptive
step-size controller logic. The kernel bounds local memory usage by calculating the
5th-order candidate and error component-by-component for all 9 tensor components. The
L1 momentum floor is calculated using the initial state to prevent redundant reads
during the main loop, while scalar loads map directly to local memory. It calculates
physical state updates using exact double-precision coefficients, explicitly checking
for numerical singularities to reject corrupted trajectory steps. Additionally,
truncation errors are calculated directly via coefficient deltas to avoid catastrophic
floating-point cancellation against the anchor state. Upon step acceptance, the kernel
commits the updated state, advances the integration-parameter tracker, resets
the retry counter, and sets the ray status to active; otherwise, it increments
the retries and sets a rejected or failure status. Geodesic evolution
tracks affine parameter, while normalized evolution tracks coordinate time and
uses its log-energy tolerance in the embedded error norm.

An independent counter records consecutive attempted minimum-size steps,
including accepted steps and retryable interpolation failures. Host integrators
apply its limit after the accepted-state physical stopping checks. A larger
attempted step resets the count; a zero limit disables counting.

When requested by `enable_numerical_time_window_step_cap`, the generated kernel
also applies an accepted-state, slot-relative next-step cap using
`rkf45_max_delta_t` as backward lookahead so numerical-spacetime ray tracing
uses the mapped numerical time window. A shared helper also bounds the initial
step, accepted next-step proposals, and retries using the runtime temporal
stencil limit independently of `rkf45_h_max`. Normalized evolution bounds
coordinate-time travel directly; direct evolution predicts that travel using
the accepted `p^0` and a factor of 0.9. Neither cap increases a step above a
safe limit to satisfy `rkf45_h_min`; incompatible limits report `FAILURE_GENERIC`.
This time window is distinct from the geometric `non_terminal_plane` event surface
handled by the photon event-detection kernels.
The numerical photon example registers the companion time-window manager before
registering this kernel, so that the shared `rkf45_max_delta_t` parameter exists
when the accepted-step cap is emitted.

Together, the time-window manager and this kernel enforce the mapped-time-window
requirement for RKF45:
the manager maps enough lower-time numerical data for one photon slot assuming
the next accepted RKF45 step will not move farther backward in coordinate time
than the promised lookahead, and this kernel makes that assumption true by
limiting the next accepted integration-parameter step when necessary.

For the full mapped-window reasoning, including why the lower side of the
window carries extra backward-time lookahead while the upper side only needs
the centered interpolation halo, see
`time_window_manager_numerical_required_grid_range()` and
`time_window_manager_numerical_stencil_for_center()` in the companion
`time_window_manager_numerical` helper.

Author: Dalton J. Moone
        daltonmoone **at** gmail **dot** com
"""

from typing import List, Union

import nrpy.c_function as cfc
import nrpy.helpers.parallelization.utilities as parallel_utils
import nrpy.params as par
from nrpy.infrastructures.BHaH import BHaH_defines_h


def rkf45_finalize_and_control_kernel(
    enable_numerical_time_window_step_cap: bool = False,
    normalized_eom: bool = False,
    enable_rkf45_trial_debug: bool = False,
    retry_interpolation_failures: bool = False,
    enable_metric_gradient_tolerances: bool = False,
) -> None:
    r"""
    Global kernel for RKF45 finalization and error control.

    The kernel computes the 4th and 5th order solutions, calculates the error
    norm, and updates the photon's status (ACTIVE/REJECTED) and step size $h$
    in global memory.

    :param enable_numerical_time_window_step_cap: Whether to cap accepted RKF45
        step sizes so numerical-spacetime interpolation remains inside the
        currently mapped time window. The caller must register the numerical
        time-window manager separately before enabling this option.
    :param normalized_eom: Whether the nine-component state uses normalized
        photon variables with coordinate time as its integration parameter.
    :param enable_rkf45_trial_debug: Whether to emit per-trial RKF45 diagnostics
        through an additional output pointer. Disabled by default so existing
        callers keep the current generated interface.
    :param retry_interpolation_failures: Whether spatial and temporal
        interpolation failures count as rejected RKF45 trials. Enabled by the
        numerical single- and batch-photon integrators; disabled by default.
    :param enable_metric_gradient_tolerances: Whether to accept each photon's
        maximum metric derivative over the trial stages and scale its absolute
        and relative tolerances. The caller validates finite ``L_sense >= 0``
        and ``0 < tol_scale_min <= 1`` before integration. A minimum scale of
        one or zero sensing length leaves the base tolerances unchanged.

    With both metric-gradient scaling and trial debugging enabled, diagnostics
    report the gradient maximum, dimensionless ``q``, tolerance multiplier,
    and effective absolute and relative tolerances used by the error norm.
    Disabled scaling reports a multiplier of one and uncomputed gradients as
    NaN. Interpolation failures report these unused quantities as NaN.

    Doctests:
    >>> import nrpy.c_function as cfc
    >>> import os
    >>> import tempfile
    >>> cfc.CFunction_dict.clear()
    >>> with tempfile.TemporaryDirectory(dir=os.getcwd()) as temp_dir:
    ...     old_cache_home = os.environ.get("XDG_CACHE_HOME")
    ...     _ = os.environ.__setitem__("XDG_CACHE_HOME", temp_dir)
    ...     rkf45_finalize_and_control_kernel(enable_numerical_time_window_step_cap=True)
    ...     generated = cfc.CFunction_dict["rkf45_finalize_and_control"].full_function
    ...     if old_cache_home is None:
    ...         _ = os.environ.pop("XDG_CACHE_HOME", None)
    ...     else:
    ...         _ = os.environ.__setitem__("XDG_CACHE_HOME", old_cache_home)
    >>> "double slot_idx = 0.0;" in generated and "*out = floor(value);" in generated
    True
    >>> "rkf45_slot_floor(slot_position, &slot_idx)" in generated
    True
    >>> "const bool error_is_zero = (err_norm == 0.0);" in generated
    True
    >>> "pow(err_norm, -0.2)" in generated
    True
    >>> "double h_new = error_is_zero ? commondata->rkf45_h_max" in generated
    True
    >>> cfc.CFunction_dict.clear()
    >>> with tempfile.TemporaryDirectory(dir=os.getcwd()) as temp_dir:
    ...     old_cache_home = os.environ.get("XDG_CACHE_HOME")
    ...     _ = os.environ.__setitem__("XDG_CACHE_HOME", temp_dir)
    ...     rkf45_finalize_and_control_kernel()
    ...     generated = cfc.CFunction_dict["rkf45_finalize_and_control"].full_function
    ...     if old_cache_home is None:
    ...         _ = os.environ.pop("XDG_CACHE_HOME", None)
    ...     else:
    ...         _ = os.environ.__setitem__("XDG_CACHE_HOME", old_cache_home)
    >>> "rkf45_slot_floor" not in generated
    True
    >>> "FAILURE_SPATIAL_INTERPOLATION" in generated
    True
    >>> "FAILURE_TEMPORAL_INTERPOLATION" in generated
    True
    >>> cfc.CFunction_dict.clear()
    >>> with tempfile.TemporaryDirectory(dir=os.getcwd()) as temp_dir:
    ...     old_cache_home = os.environ.get("XDG_CACHE_HOME")
    ...     _ = os.environ.__setitem__("XDG_CACHE_HOME", temp_dir)
    ...     rkf45_finalize_and_control_kernel(
    ...         enable_numerical_time_window_step_cap=True, normalized_eom=True
    ...     )
    ...     generated = cfc.CFunction_dict["rkf45_finalize_and_control"].full_function
    ...     if old_cache_home is None:
    ...         _ = os.environ.pop("XDG_CACHE_HOME", None)
    ...     else:
    ...         _ = os.environ.__setitem__("XDG_CACHE_HOME", old_cache_home)
    >>> "rkf45_log_energy_tolerance" in generated and "p_L1" not in generated
    True
    >>> "rkf45_constraint_tolerance" not in generated
    True
    >>> "const bool error_is_zero = (err_norm == 0.0);" in generated
    True
    >>> "pow(err_norm, -0.2)" in generated
    True
    >>> "double h_new_abs = error_is_zero ? commondata->rkf45_h_max" in generated
    True
    >>> "1e-15" not in generated
    True
    >>> "h_new_abs > commondata->rkf45_max_delta_t" not in generated
    True
    >>> "const double allowed_delta_t" in generated
    True
    >>> accepted_step = generated.split("ACCEPTED STEP MEMORY COMMIT", 1)[1].split("REJECTED STEP HANDLING", 1)[0]
    >>> emitted = "".join(accepted_step.split())
    >>> "WriteCUDA(&d_status[i],ACTIVE);" in emitted
    True
    >>> "commondata,h_new,f_5th_cache[4],&next_step_status" in emitted
    True
    >>> "if(next_step_status!=ACTIVE)h_new=0.0;" in emitted
    True
    >>> cfc.CFunction_dict.clear()
    >>> with tempfile.TemporaryDirectory(dir=os.getcwd()) as temp_dir:
    ...     old_cache_home = os.environ.get("XDG_CACHE_HOME")
    ...     _ = os.environ.__setitem__("XDG_CACHE_HOME", temp_dir)
    ...     rkf45_finalize_and_control_kernel(enable_rkf45_trial_debug=True)
    ...     generated = cfc.CFunction_dict["rkf45_finalize_and_control"].full_function
    ...     if old_cache_home is None:
    ...         _ = os.environ.pop("XDG_CACHE_HOME", None)
    ...     else:
    ...         _ = os.environ.__setitem__("XDG_CACHE_HOME", old_cache_home)
    >>> "rkf45_trial_diagnostic_t *restrict d_trial_debug" in generated
    True
    >>> "d_trial_debug[i].err_norm" in generated
    True
    >>> counter_update = (
    ...     "const int min_step_limit = commondata->rkf45_max_consecutive_min_steps; "
    ...     "int min_steps = 0; "
    ...     "if (min_step_limit > 0 && fabs(ReadCUDA(&d_h[i])) <= commondata->rkf45_h_min) { "
    ...     "min_steps = ReadCUDA(&d_consecutive_min_steps[i]); "
    ...     "if (min_steps < min_step_limit) { ++min_steps; } "
    ...     "} "
    ...     "WriteCUDA(&d_consecutive_min_steps[i], min_steps);"
    ... )
    >>> code_without_comments = "\n".join(
    ...     line.split("//", 1)[0] for line in generated.splitlines()
    ... )
    >>> assert "".join(counter_update.split()) in "".join(code_without_comments.split())
    >>> assert generated.index("WriteCUDA(&d_consecutive_min_steps[i], min_steps)") < generated.index("const termination_type_t incoming_status")
    >>> limit = par.glb_code_params_dict["rkf45_max_consecutive_min_steps"]
    >>> (limit.cparam_type, limit.defaultvalue, limit.commondata, limit.add_to_parfile)
    ('int', 100, True, True)
    >>> from unittest.mock import patch
    >>> saved_parallelization = par.parval_from_str("parallelization")
    >>> with tempfile.TemporaryDirectory() as cache_dir, patch.dict(os.environ, {"XDG_CACHE_HOME": cache_dir}):
    ...     for mode in ("openmp", "cuda"):
    ...         par.set_parval_from_str("parallelization", mode)
    ...         for normalized in (False, True):
    ...             cfc.CFunction_dict.clear()
    ...             rkf45_finalize_and_control_kernel(
    ...                 normalized_eom=normalized, retry_interpolation_failures=True
    ...             )
    ...             code = cfc.CFunction_dict["rkf45_finalize_and_control"].full_function
    ...             code = "\n".join(
    ...                 line.split("//", 1)[0] for line in code.splitlines()
    ...             ).replace("d_commondata.", "commondata->")
    ...             assert "".join(counter_update.split()) in "".join(code.split())
    ...             assert code.index("WriteCUDA(&d_consecutive_min_steps[i], min_steps)") < code.index("const termination_type_t incoming_status")
    >>> par.set_parval_from_str("parallelization", saved_parallelization)
    >>> cfc.CFunction_dict.clear()
    >>> with tempfile.TemporaryDirectory() as cache_dir, patch.dict(os.environ, {"XDG_CACHE_HOME": cache_dir}):
    ...     rkf45_finalize_and_control_kernel(enable_metric_gradient_tolerances=True)
    ...     scaled = cfc.CFunction_dict["rkf45_finalize_and_control"]
    >>> "const double *restrict d_trial_gradient_max" in scaled.params
    True
    >>> [(par.glb_code_params_dict[name].cparam_type,
    ...   par.glb_code_params_dict[name].defaultvalue,
    ...   par.glb_code_params_dict[name].commondata,
    ...   par.glb_code_params_dict[name].add_to_parfile)
    ...  for name in ("L_sense", "tol_scale_min")]
    [('REAL', 1.0, True, True), ('REAL', 1.0, True, True)]
    >>> cfc.CFunction_dict.clear()
    >>> with tempfile.TemporaryDirectory() as cache_dir, patch.dict(os.environ, {"XDG_CACHE_HOME": cache_dir}):
    ...     rkf45_finalize_and_control_kernel()
    ...     unscaled = cfc.CFunction_dict["rkf45_finalize_and_control"]
    >>> "d_trial_gradient_max" not in unscaled.full_function
    True
    >>> _ = par.glb_extras_dict.get("BHaH_defines", {}).pop("rkf45_trial_debug", None)
    >>> cfc.CFunction_dict.clear()
    >>> with tempfile.TemporaryDirectory() as cache_dir, patch.dict(os.environ, {"XDG_CACHE_HOME": cache_dir}):
    ...     rkf45_finalize_and_control_kernel(
    ...         enable_metric_gradient_tolerances=True, enable_rkf45_trial_debug=True
    ...     )
    >>> diagnostic_fields = {
    ...     tokens[1][:-1]
    ...     for line in par.glb_extras_dict["BHaH_defines"]["rkf45_trial_debug"].splitlines()
    ...     for tokens in [line.split("//", 1)[0].split()]
    ...     if len(tokens) == 2 and tokens[0] == "double" and tokens[1].endswith(";")
    ... }
    >>> {"trial_gradient_max", "q", "tol_scale", "atol_effective", "rtol_effective"} <= diagnostic_fields
    True
    """
    real_param_names: List[str] = [
        "rkf45_error_tolerance",
        "rkf45_absolute_error_tolerance",
        "rkf45_h_min",
        "rkf45_h_max",
        "evolution_measure_max",
    ]
    real_param_defaults: List[Union[str, int, float]] = [
        1e-8,
        1e-8,
        1e-10,
        10.0,
        1.0e3,
    ]
    if enable_rkf45_trial_debug:
        trial_debug_initialization = r"""
    int limiting_component = -1;
    double limiting_delta_5_minus_4 = 0.0;
    double limiting_error_absolute = 0.0;
    double limiting_scale = 0.0;
    double limiting_error_normalized = 0.0;
"""
        trial_debug_candidate_check = r"""
        const bool candidate_nonfinite =
            isnan(f_5th_val) || isinf(f_5th_val);
        if (candidate_nonfinite) {
            err_norm = 1e30;
        } // END IF: nonfinite fifth-order candidate
"""
        trial_debug_error_update = r"""
            if (candidate_nonfinite) {
                limiting_component = comp;
                limiting_delta_5_minus_4 = delta_5_minus_4;
                limiting_error_absolute = err_abs;
                limiting_scale = scale;
                limiting_error_normalized = 1e30;
            } // END IF: nonfinite candidate controls error

            if (isnan(current_err) || isinf(current_err)) {
                err_norm = 1e30;
                limiting_component = comp;
                limiting_delta_5_minus_4 = delta_5_minus_4;
                limiting_error_absolute = err_abs;
                limiting_scale = scale;
                limiting_error_normalized = current_err;
            } else if (current_err > err_norm) {
                err_norm = current_err;
                limiting_component = comp;
                limiting_delta_5_minus_4 = delta_5_minus_4;
                limiting_error_absolute = err_abs;
                limiting_scale = scale;
                limiting_error_normalized = current_err;
            } // END ELSE: finite component error comparison
"""
        trial_debug_error_delta = r"""
        const double delta_5_minus_4 =
            MulCUDA(h_local, err_val);
        const double err_abs = AbsCUDA(delta_5_minus_4);
"""
        excluded_nonfinite_condition = (
            "comp == 0 || comp == 8" if normalized_eom else "comp == 8"
        )
        trial_debug_excluded_nonfinite_update = rf"""
        if (candidate_nonfinite && ({excluded_nonfinite_condition})) {{
            limiting_component = comp;
            limiting_delta_5_minus_4 = delta_5_minus_4;
            limiting_error_absolute = err_abs;
            limiting_scale = 0.0;
            limiting_error_normalized = 1e30;
        }} // END IF: excluded nonfinite component controls error
"""
        trial_debug_h_capture = "    const double h_error_controller = h_new;\n"
        trial_debug_output = r"""
    WriteCUDA(&d_trial_debug[i].err_norm, err_norm);
    WriteCUDA(
        &d_trial_debug[i].h_error_controller, h_error_controller);
    WriteCUDA(
        &d_trial_debug[i].limiting_component, limiting_component);
    WriteCUDA(
        &d_trial_debug[i].limiting_delta_5_minus_4,
        limiting_delta_5_minus_4);
    WriteCUDA(
        &d_trial_debug[i].limiting_error_absolute,
        limiting_error_absolute);
    WriteCUDA(&d_trial_debug[i].limiting_scale, limiting_scale);
    WriteCUDA(
        &d_trial_debug[i].limiting_error_normalized,
        limiting_error_normalized);
"""
        interpolation_failure_debug_output = r"""
        WriteCUDA(&d_trial_debug[i].err_norm, NAN);
        WriteCUDA(&d_trial_debug[i].h_error_controller, NAN);
        WriteCUDA(&d_trial_debug[i].limiting_component, -1);
        WriteCUDA(&d_trial_debug[i].limiting_delta_5_minus_4, NAN);
        WriteCUDA(&d_trial_debug[i].limiting_error_absolute, NAN);
        WriteCUDA(&d_trial_debug[i].limiting_scale, NAN);
        WriteCUDA(&d_trial_debug[i].limiting_error_normalized, NAN);
"""
    else:
        trial_debug_initialization = ""
        trial_debug_candidate_check = r"""
        if (isnan(f_5th_val) || isinf(f_5th_val)) {
            err_norm = 1e30;
        } // END IF: numerical singularities check
"""
        trial_debug_error_delta = r"""
        const double err_abs = AbsCUDA(MulCUDA(h_local, err_val));
"""
        trial_debug_excluded_nonfinite_update = ""
        trial_debug_error_update = r"""
            if (isnan(current_err) || isinf(current_err)) {
                err_norm = 1e30;
            } else {
                err_norm = fmax(err_norm, current_err);
            } // END ELSE: normalized-error accumulation
"""
        trial_debug_h_capture = ""
        trial_debug_output = ""
        interpolation_failure_debug_output = ""

    gradient_debug_unavailable = ""
    if enable_metric_gradient_tolerances and enable_rkf45_trial_debug:
        gradient_debug_unavailable = (
            "\n".join(
                f"        WriteCUDA(&d_trial_debug[i].{field}, NAN);"
                for field in (
                    "trial_gradient_max",
                    "q",
                    "tol_scale",
                    "atol_effective",
                    "rtol_effective",
                )
            )
            + "\n"
        )
        interpolation_failure_debug_output += gradient_debug_unavailable
        trial_debug_output += r"""
    WriteCUDA(&d_trial_debug[i].trial_gradient_max, trial_gradient_max);
    WriteCUDA(&d_trial_debug[i].q, q);
    WriteCUDA(&d_trial_debug[i].tol_scale, tol_scale);
    WriteCUDA(&d_trial_debug[i].atol_effective, atol);
    WriteCUDA(&d_trial_debug[i].rtol_effective, rtol);
"""

    if normalized_eom:
        real_param_names.append("rkf45_log_energy_tolerance")
        real_param_defaults.append(1e-8)
    par.register_CodeParameters(
        "REAL",
        __name__,
        real_param_names,
        real_param_defaults,
        commondata=True,
        add_to_parfile=True,
    )
    if enable_metric_gradient_tolerances:
        par.register_CodeParameters(
            "REAL",
            __name__,
            ["L_sense", "tol_scale_min"],
            [1.0, 1.0],
            commondata=True,
            add_to_parfile=True,
            descriptions=[
                "Length multiplying the maximum Cartesian metric derivative; zero disables tolerance scaling.",
                "Minimum multiplier for absolute and relative RKF45 tolerances; one disables scaling.",
            ],
        )
    par.register_CodeParameter(
        "int", __name__, "rkf45_max_retries", 10, commondata=True, add_to_parfile=True
    )
    par.register_CodeParameter(
        "int",
        __name__,
        "rkf45_max_consecutive_min_steps",
        100,
        commondata=True,
        add_to_parfile=True,
    )

    parallelization = par.parval_from_str("parallelization")
    cd_access = parallel_utils.get_commondata_access(parallelization)
    pragma_unroll = "#pragma unroll" if parallelization == "cuda" else ""

    if enable_rkf45_trial_debug:
        trial_debug_struct = r"""
    typedef struct {
      double err_norm;
      double h_error_controller;
      int limiting_component;
      double limiting_delta_5_minus_4;
      double limiting_error_absolute;
      double limiting_scale;
      double limiting_error_normalized;
    } rkf45_trial_diagnostic_t; // END STRUCT: RKF45 trial diagnostics
    """
        if enable_metric_gradient_tolerances:
            trial_debug_struct = trial_debug_struct.replace(
                "      double err_norm;",
                "      double trial_gradient_max;\n"
                "      double q;\n"
                "      double tol_scale;\n"
                "      double atol_effective;\n"
                "      double rtol_effective;\n"
                "      double err_norm;",
            )
        if enable_numerical_time_window_step_cap:
            trial_debug_struct = trial_debug_struct.replace(
                "      double h_error_controller;",
                "      double h_error_controller;\n      double h_before_temporal_cap;",
            )
        if "rkf45_trial_debug" not in par.glb_extras_dict.get("BHaH_defines", {}):
            BHaH_defines_h.register_BHaH_defines(
                "rkf45_trial_debug", trial_debug_struct
            )

    arg_dict_cuda = {
        "d_f_persistent": "double *restrict",
        "d_f_start": "const double *restrict",
        "d_k_bundle": "const double *restrict",
        "d_h": "double *restrict",
        "d_status": "termination_type_t *restrict",
        "d_integration_param": "double *restrict",
        "d_retries": "int *restrict",
        "d_consecutive_min_steps": "int *restrict",
    }

    arg_dict_host = {
        "d_f_persistent": "double *restrict",
        "d_f_start": "const double *restrict",
        "d_k_bundle": "const double *restrict",
        "d_h": "double *restrict",
        "d_status": "termination_type_t *restrict",
        "d_integration_param": "double *restrict",
        "d_retries": "int *restrict",
        "d_consecutive_min_steps": "int *restrict",
    }
    if enable_rkf45_trial_debug:
        arg_dict_cuda["d_trial_debug"] = "rkf45_trial_diagnostic_t *restrict"
        arg_dict_host["d_trial_debug"] = "rkf45_trial_diagnostic_t *restrict"
    if enable_metric_gradient_tolerances:
        arg_dict_cuda["d_trial_gradient_max"] = "const double *restrict"
        arg_dict_host["d_trial_gradient_max"] = "const double *restrict"
    arg_dict_cuda["chunk_size"] = "const long int"
    arg_dict_host["chunk_size"] = "const long int"
    arg_dict_cuda["bundle_stride"] = "const long int"
    arg_dict_host["bundle_stride"] = "const long int"
    # Pass commondata explicitly when not using CUDA's global memory
    if parallelization != "cuda":
        arg_dict_cuda["commondata"] = "const commondata_struct *restrict"
        arg_dict_host["commondata"] = "const commondata_struct *restrict"

    if parallelization == "cuda":
        loop_preamble = """
    //==========================================
    // CUDA THREAD IDENTIFICATION
    //==========================================
    // The identifier $i$ represents the global thread index mapped to a specific photon ray.
    const long int i = blockIdx.x * blockDim.x + threadIdx.x;

    // Guard prevents out-of-bounds VRAM access for threads exceeding the active chunk.
    if (i >= chunk_size) return;
    """
        loop_postamble = ""
    else:
        loop_preamble = """
    //==========================================
    // OPENMP LOOP ARCHITECTURE
    //==========================================
    // Distribute photon rays across available CPU threads for parallel evaluation.
    #pragma omp parallel for if(chunk_size > 1)
    for(long int i = 0; i < chunk_size; i++) {
        """
        loop_postamble = "    } // END LOOP: for i over chunk_size rays"

    escape_statement = "return;" if parallelization == "cuda" else "continue;"

    if retry_interpolation_failures:
        interpolation_failure_debug_retry_output = (
            r"""
        WriteCUDA(&d_trial_debug[i].err_norm, NAN);
        WriteCUDA(
            &d_trial_debug[i].h_error_controller, h_retry);
        WriteCUDA(&d_trial_debug[i].limiting_component, -1);
        WriteCUDA(&d_trial_debug[i].limiting_delta_5_minus_4, NAN);
        WriteCUDA(&d_trial_debug[i].limiting_error_absolute, NAN);
        WriteCUDA(&d_trial_debug[i].limiting_scale, NAN);
        WriteCUDA(&d_trial_debug[i].limiting_error_normalized, NAN);
"""
            if enable_rkf45_trial_debug
            else ""
        )
        interpolation_failure_debug_retry_output += gradient_debug_unavailable
        interpolation_failure_handling = rf"""
    // Interpolation failures reject this trial without evaluating its NaN
    // stage derivatives or changing the last accepted state.
    const termination_type_t incoming_status = d_status[i];
    if (incoming_status == FAILURE_SPATIAL_INTERPOLATION ||
        incoming_status == FAILURE_TEMPORAL_INTERPOLATION) {{
        const double h_local = ReadCUDA(&d_h[i]);
        const int new_retries = ReadCUDA(&d_retries[i]) + 1;
        WriteCUDA(&d_retries[i], new_retries);

        const double h_sign = (h_local < 0.0) ? -1.0 : 1.0;
        const double h_retry_abs =
            fmax(0.5 * fabs(h_local), {cd_access}rkf45_h_min);
        double h_retry = h_sign * h_retry_abs;
        if (new_retries <= {cd_access}rkf45_max_retries) {{
            WriteCUDA(&d_status[i], REJECTED);
        }} // END IF: interpolation failure remains retryable
        // On the retry-limit trial, retain the spatial or temporal
        // interpolation-failure status as the terminal cause.
{interpolation_failure_debug_retry_output}
        @TEMPORAL_CAP_DIAGNOSTIC@@INTERPOLATION_TEMPORAL_CAP@
        WriteCUDA(&d_h[i], h_retry);
        {escape_statement}
    }} // END IF: interpolation failure
"""
    else:
        interpolation_failure_handling = rf"""
    // Stop the affected photon at its last accepted state and record which interpolation failed.
    const termination_type_t incoming_status = d_status[i];
    if (incoming_status == FAILURE_SPATIAL_INTERPOLATION ||
        incoming_status == FAILURE_TEMPORAL_INTERPOLATION) {{
{interpolation_failure_debug_output}
        {escape_statement}
    }} // END IF: interpolation failure already established
"""

    if enable_numerical_time_window_step_cap:
        numerical_step_cap = r"""
    /**
     * Bound a numerical-photon step using its runtime temporal stencil.
     *
     * @param[in] commondata Runtime step limits.
     * @param proposed_h Proposed signed integration-parameter step.
     * @param p0 Current accepted direct p^0; unused for normalized EOM.
     * @param[in,out] status Photon status, set on incompatible step limits.
     * @return Signed bounded step.
     */
    static inline double rkf45_cap_numerical_step(
        const commondata_struct *commondata,
        const double proposed_h,
        const double p0,
        termination_type_t *status) {
      double limit = commondata->rkf45_h_max;
      const double temporal_limit =
          commondata->numerical_spacetime_temporal_max_delta_t;
      if (!isfinite(proposed_h) || proposed_h == 0.0 ||
          !isfinite(limit) || limit <= 0.0 ||
          !isfinite(temporal_limit) || temporal_limit < 0.0) {
        *status = FAILURE_GENERIC;
        return proposed_h;
      } // END IF: numerical step parameters invalid
      @P0_UNUSED@
      if (temporal_limit > 0.0) {
        @TEMPORAL_LIMIT@
      } // END IF: finite temporal-stencil span enabled
      const double bounded_h = copysign(fmin(fabs(proposed_h), limit), proposed_h);
      if (fabs(bounded_h) < commondata->rkf45_h_min) {
        *status = FAILURE_GENERIC;
        return bounded_h;
      } // END IF: cap below minimum step
      return bounded_h;
    } // END FUNCTION: numerical step cap
"""
        numerical_step_cap = numerical_step_cap.replace(
            "@P0_UNUSED@", "(void)p0;" if normalized_eom else ""
        ).replace(
            "@TEMPORAL_LIMIT@",
            (
                "limit = fmin(limit, temporal_limit);"
                if normalized_eom
                else """if (!isfinite(p0) || p0 == 0.0) {
          *status = FAILURE_GENERIC;
          return proposed_h;
        } // END IF: invalid direct photon momentum
        limit = fmin(limit, 0.9 * temporal_limit / fabs(p0));"""
            ),
        )
        BHaH_defines_h.register_BHaH_defines(
            "rkf45_numerical_step_cap", numerical_step_cap
        )

    interpolation_failure_handling = interpolation_failure_handling.replace(
        "@TEMPORAL_CAP_DIAGNOSTIC@",
        (
            "WriteCUDA(&d_trial_debug[i].h_before_temporal_cap, h_retry);\n        "
            if enable_numerical_time_window_step_cap and enable_rkf45_trial_debug
            else ""
        ),
    ).replace(
        "@INTERPOLATION_TEMPORAL_CAP@",
        (
            """h_retry = rkf45_cap_numerical_step(
            commondata, h_retry, ReadCUDA(&d_f_start[4 * bundle_stride + i]),
            &d_status[i]);"""
            if enable_numerical_time_window_step_cap
            else ""
        ),
    )

    prefunc = (
        r"""
static inline int rkf45_slot_floor(
    const double value,
    double *out) {
  if (out == NULL || !isfinite(value) ||
      value < (double)LONG_MIN || value > (double)LONG_MAX) {
    return 1;
  } // END IF: floor() source invalid
  // Only the floating-point slot boundary is needed. LONG_MAX can round up in binary64.
  *out = floor(value);
  return 0;
} // END FUNCTION: rkf45_slot_floor
"""
        if enable_numerical_time_window_step_cap
        else ""
    )

    accepted_time_window_step_cap = ""
    if enable_numerical_time_window_step_cap and normalized_eom:
        accepted_time_window_step_cap = rf"""
        //==========================================
        // NUMERICAL TIME-WINDOW ACCEPTED-STEP CAP
        //==========================================
        {{
            const double t_accepted = ReadCUDA(&d_integration_param[i]);
            const double slot_position =
                (t_accepted - {cd_access}slot_manager_t_min) /
                {cd_access}slot_manager_delta_t;
            double slot_idx = 0.0;

            if (rkf45_slot_floor(slot_position, &slot_idx) != 0) {{
                h_new_abs = {cd_access}rkf45_h_min;
                h_new = h_sign * h_new_abs;
                next_step_status = FAILURE_GENERIC;
            }} else {{
                const double slot_lower =
                    {cd_access}slot_manager_t_min +
                    slot_idx * {cd_access}slot_manager_delta_t;
                const double delta_to_lower_slot_edge =
                    fmax(0.0, t_accepted - slot_lower);
                const double allowed_delta_t =
                    delta_to_lower_slot_edge + {cd_access}rkf45_max_delta_t;

                if (allowed_delta_t > 0.0 && h_new_abs > allowed_delta_t) {{
                    h_new_abs = allowed_delta_t;
                    h_new = h_sign * h_new_abs;
                }} // END IF: step exceeds mapped time window
            }} // END ELSE: slot position representable
        }} // END BLOCK: normalized accepted-step time-window cap
"""
    elif enable_numerical_time_window_step_cap:
        accepted_time_window_step_cap = rf"""
        //==========================================
        // NUMERICAL TIME-WINDOW ACCEPTED-STEP CAP
        //==========================================
        // Reverse ray tracing moves toward lower coordinate time. The numerical
        // time-window manager mapped enough lower-time data under the
        // assumption that the next accepted RKF45 step will stay within the
        // current slot plus rkf45_max_delta_t of extra lookahead. Convert that
        // allowed coordinate-time motion into an affine-parameter cap using
        // the accepted fifth-order estimate of p^0 = dt/dlambda.
        // For the mapped-time-window requirement, see
        // time_window_manager_numerical_required_grid_range() and
        // time_window_manager_numerical_stencil_for_center() in the companion
        // time_window_manager_numerical helper.
        {{
            const double t_accepted = f_5th_cache[0];
            // f_5th_cache[4] is used instead of the old p^0 because it is the
            // accepted fifth-order value after the just-completed step, hence
            // the best local estimate for converting the next affine step into
            // coordinate-time motion.
            const double p0_accepted_abs = fabs(f_5th_cache[4]);
            const double slot_position =
                (t_accepted - {cd_access}slot_manager_t_min) /
                {cd_access}slot_manager_delta_t;
            double slot_idx = 0.0;

            if (rkf45_slot_floor(slot_position, &slot_idx) != 0) {{
                h_new = {cd_access}rkf45_h_min;
                next_step_status = FAILURE_GENERIC;
            }} else {{
                const double slot_lower =
                    {cd_access}slot_manager_t_min +
                    slot_idx * {cd_access}slot_manager_delta_t;
                const double delta_to_lower_slot_edge =
                    fmax(0.0, t_accepted - slot_lower);
                const double allowed_delta_t =
                    delta_to_lower_slot_edge + {cd_access}rkf45_max_delta_t;

                if (p0_accepted_abs > 0.0 && allowed_delta_t > 0.0) {{
                    // Local estimate:
                    //   |Delta t| approx |p^0| Delta lambda
                    // so require:
                    //   Delta lambda <= 0.9 * allowed_delta_t / |p^0|
                    // Use a fixed 0.9 geometric safety margin here, independent
                    // of the RKF45 adaptive error-control safety factor, so the
                    // step stays away from the mmap boundary even if p^0 changes
                    // during the next trial step.
                    const double time_window_h_cap =
                        0.9 * allowed_delta_t / p0_accepted_abs;
                    if (time_window_h_cap < {cd_access}rkf45_h_min) {{
                        // This configuration should be unreachable in practice.
                        // Fail the ray rather than stepping outside the mapped
                        // numerical time window that the companion manager
                        // promised to keep available.
                        h_new = time_window_h_cap;
                        next_step_status = FAILURE_GENERIC;
                    }} else {{
                        h_new = fmin(h_new, time_window_h_cap);
                        h_new = fmax(h_new, {cd_access}rkf45_h_min);
                    }} // END ELSE: time-window cap compatible
                }} // END IF: positive derivative and cap
            }} // END ELSE: slot position representable
        }} // END BLOCK: numerical time-window accepted-step cap
"""

    momentum_floor = (
        ""
        if normalized_eom
        else """
    // Use the initial spatial momentum norm as the RKF45 error scale floor.
    const double px = ReadCUDA(&d_f_start[IDX_F(5, i)]);
    const double py = ReadCUDA(&d_f_start[IDX_F(6, i)]);
    const double pz = ReadCUDA(&d_f_start[IDX_F(7, i)]);
    const double p_L1 = AddCUDA(AbsCUDA(px), AddCUDA(AbsCUDA(py), AbsCUDA(pz)));
"""
    )
    if normalized_eom:
        tolerance_load = rf"""
    const double log_energy_tol =
        {cd_access}rkf45_log_energy_tolerance;
"""
        error_normalization = r"""
        if (comp > 0 && comp < 8) {
            const double state_mag = fmax(AbsCUDA(f_n), AbsCUDA(f_5th_val));
            double scale = 0.0;

            if (comp <= 3) {
                scale = AddCUDA(atol, MulCUDA(rtol, state_mag));
            } else if (comp == 4) {
                scale = log_energy_tol;
            } else {
                scale = AddCUDA(atol, MulCUDA(rtol, fmax(1.0, state_mag)));
            } // END ELSE: normalized-state tolerance selection

            const double current_err = DivCUDA(err_abs, scale);
{trial_debug_error_update}
        } // END IF: exclude integration and normal-observer slots
"""
        adaptive_step_control = rf"""
    const double h_sign = (h_local < 0.0) ? -1.0 : 1.0;
    double h_new_abs =
        error_is_zero
            ? {cd_access}rkf45_h_max
            : MulCUDA(safety, MulCUDA(AbsCUDA(h_local), factor));
    h_new_abs = fmax(h_new_abs, {cd_access}rkf45_h_min);
    h_new_abs = fmin(h_new_abs, {cd_access}rkf45_h_max);
    double h_new = h_sign * h_new_abs;
"""
        integration_parameter_update = r"""
        // Normalized evolution advances coordinate time by the accepted step.
        const double old_integration_param = ReadCUDA(&d_integration_param[i]);
        WriteCUDA(
            &d_integration_param[i], AddCUDA(old_integration_param, h_local));
"""
    else:
        tolerance_load = ""
        error_normalization = r"""
        if (comp < 8) {
            double scale = 0.0;

            if (comp == 0) {
                scale = atol;
            } else if (comp <= 3) {
                scale = AddCUDA(atol, MulCUDA(rtol, AbsCUDA(f_n)));
            } else if (comp == 4) {
                scale = AddCUDA(atol, MulCUDA(rtol, AbsCUDA(f_n)));
            } else {
                scale = AddCUDA(atol, MulCUDA(rtol, p_L1));
            } // END ELSE: geodesic tolerance selection

            const double current_err = DivCUDA(err_abs, scale);
{trial_debug_error_update}
        } // END IF: exclude path-length component
"""
        adaptive_step_control = rf"""
    double h_new =
        error_is_zero
            ? {cd_access}rkf45_h_max
            : MulCUDA(safety, MulCUDA(h_local, factor));
    h_new = fmax(h_new, {cd_access}rkf45_h_min);
    h_new = fmin(h_new, {cd_access}rkf45_h_max);
"""
        integration_parameter_update = r"""
        // Geodesic evolution advances affine parameter by the accepted step.
        const double old_integration_param = ReadCUDA(&d_integration_param[i]);
        WriteCUDA(
            &d_integration_param[i], AddCUDA(old_integration_param, h_local));
"""

    error_normalization = error_normalization.replace(
        "{trial_debug_error_update}", trial_debug_error_update
    )

    tolerance_parameters = rf"""
    const double rtol = {cd_access}rkf45_error_tolerance; // Relative tolerance bounds.
    const double atol = {cd_access}rkf45_absolute_error_tolerance; // Absolute tolerance bounds.
"""
    if enable_metric_gradient_tolerances:
        tolerance_parameters = rf"""
    double rtol = {cd_access}rkf45_error_tolerance;
    double atol = {cd_access}rkf45_absolute_error_tolerance;
    double trial_gradient_max = NAN;
    double q = NAN;
    double tol_scale = 1.0;
    if ({cd_access}tol_scale_min < 1.0 && {cd_access}L_sense > 0.0) {{
        trial_gradient_max = ReadCUDA(&d_trial_gradient_max[i]);
        q = MulCUDA({cd_access}L_sense, trial_gradient_max);
        tol_scale = fmax({cd_access}tol_scale_min, 1.0 / (1.0 + q));
        rtol = MulCUDA(rtol, tol_scale);
        atol = MulCUDA(atol, tol_scale);
    }} // END IF: metric-gradient tolerance scaling enabled
"""

    tolerance_parameters = tolerance_parameters.lstrip("\n")

    core_math = rf"""
    // Count the attempted magnitude before any retry or next-step update.
    const int min_step_limit = {cd_access}rkf45_max_consecutive_min_steps;
    int min_steps = 0;
    if (min_step_limit > 0 && fabs(ReadCUDA(&d_h[i])) <= {cd_access}rkf45_h_min) {{
        min_steps = ReadCUDA(&d_consecutive_min_steps[i]);
        if (min_steps < min_step_limit) {{
            ++min_steps;
        }} // END IF: count below minimum-step limit
    }} // END IF: attempted minimum step
    WriteCUDA(&d_consecutive_min_steps[i], min_steps);

{interpolation_failure_handling}

    //==========================================
    // MACRO DEFINITIONS FOR BUNDLE ACCESS
    //==========================================
    // IDX_F maps a component to the flattened state bundle using SoA layout.
    #define IDX_F(c, ray_id) ((c) * bundle_stride + (ray_id))
    // IDX_K maps a component to the flattened derivative bundle.
    #define IDX_K(s, c, ray_id) ((s) * 9 * bundle_stride + (c) * bundle_stride + (ray_id))

    //==========================================
    // PARAMETER LOAD
    //==========================================
    // Load tolerances and state variables from global memory and constant memory structs.
{tolerance_parameters}
{tolerance_load}
    double h_local = ReadCUDA(&d_h[i]); // Local step size $h$.
    const int retries = ReadCUDA(&d_retries[i]); // Current count of failed adaptation attempts.

    //==========================================
    // COMPUTE & CACHE LOOP
    //==========================================
    // We compute the 5th order candidate and error component-by-component to bound register usage.
    double f_5th_cache[9]; // Thread-local register cache for the evaluated 5th-order state $f^{{\mu}}$.
    double err_norm = 0.0; // Accumulator for the maximum normalized truncation error norm $L_\infty$.
{trial_debug_initialization}

{momentum_floor}
    for (int comp = 0; comp < 9; ++comp) {{
        //==========================================
        // BASE STATE AND DERIVATIVE COMPONENT LOAD
        //==========================================
        // Scalar loads mapped directly to registers for the current tensor component.
        const double f_n = ReadCUDA(&d_f_start[IDX_F(comp, i)]);     // Base state tensor component $f_n$.
        const double k0  = ReadCUDA(&d_k_bundle[IDX_K(0, comp, i)]); // Stage 0 derivative vector $k_0$.
        // Stage 1 (k1) is mathematically zeroed out in RKF45, so it is skipped.
        const double k2  = ReadCUDA(&d_k_bundle[IDX_K(2, comp, i)]); // Stage 2 derivative vector $k_2$.
        const double k3  = ReadCUDA(&d_k_bundle[IDX_K(3, comp, i)]); // Stage 3 derivative vector $k_3$.
        const double k4  = ReadCUDA(&d_k_bundle[IDX_K(4, comp, i)]); // Stage 4 derivative vector $k_4$.
        const double k5  = ReadCUDA(&d_k_bundle[IDX_K(5, comp, i)]); // Stage 5 derivative vector $k_5$.

        //==========================================
        // 5TH ORDER CANDIDATE EVALUATION & STATE CORRUPTION SAFEGUARD
        //==========================================
        // Evaluates the physical state update $f^\mu_{{n+1}}$ utilizing exact double-precision Runge-Kutta coefficients to catch non-linear tensor interactions near event horizons before memory persistence.
        double update = MulCUDA(16.0 / 135.0, k0); // Intermediate accumulator for the 5th order step update.
        update = FusedMulAddCUDA(6656.0 / 12825.0, k2, update); // Accumulates the stage 2 derivative vector $k_2$.
        update = FusedMulAddCUDA(28561.0 / 56430.0, k3, update); // Accumulates the stage 3 derivative vector $k_3$.
        update = FusedMulAddCUDA(-9.0 / 50.0, k4, update); // Accumulates the stage 4 derivative vector $k_4$.
        update = FusedMulAddCUDA(2.0 / 55.0, k5, update); // Accumulates the stage 5 derivative vector $k_5$.

        const double f_5th_val = FusedMulAddCUDA(h_local, update, f_n); // The 5th order candidate state $f^\mu_{{n+1}}$.
        f_5th_cache[comp] = f_5th_val; // Caches the evaluated component to thread-local registers.

        // Evaluates the physical state for numerical singularities to guarantee the rejection of corrupted trajectory steps.
{trial_debug_candidate_check}

        //==========================================
        // TRUNCATION ERROR EVALUATION
        //==========================================
        // Evaluates the truncation error directly via coefficient deltas ($C_5 - C_4$) to prevent catastrophic floating-point cancellation against the anchor state $f_n$.
        double err_val = MulCUDA(1.0 / 360.0, k0); // Intermediate accumulator for the truncation error.
        err_val = FusedMulAddCUDA(-128.0 / 4275.0, k2, err_val); // Accumulates the stage 2 error coefficient delta.
        err_val = FusedMulAddCUDA(-2197.0 / 75240.0, k3, err_val); // Accumulates the stage 3 error coefficient delta.
        err_val = FusedMulAddCUDA(1.0 / 50.0, k4, err_val); // Accumulates the stage 4 error coefficient delta.
        err_val = FusedMulAddCUDA(2.0 / 55.0, k5, err_val); // Accumulates the stage 5 error coefficient delta.

{trial_debug_error_delta}
{trial_debug_excluded_nonfinite_update}

        //==========================================
        // ERROR NORMALIZATION & L-INFINITY NORM
        //==========================================
{error_normalization}
    }} // END LOOP: nine photon state components

    //==========================================
    // UNIFIED ADAPTIVE CONTROL LOGIC
    //==========================================
    // Evaluates the mathematically optimal adaptive step size $h$ for subsequent integration.
    const double safety = 0.9; // Fixed RKF45 damping factor for next-step scaling.
    const bool error_is_zero = (err_norm == 0.0);
    const double factor = error_is_zero ? 1.0 : pow(err_norm, -0.2); // Growth or shrink factor for the adaptive step $h$.

{adaptive_step_control}
{trial_debug_h_capture}

    if (err_norm <= 1.0) {{
        //==========================================
        // ACCEPTED STEP MEMORY COMMIT
        //==========================================
        // Commits the local register cache to persistent global memory.
        {pragma_unroll}
        for (int comp = 0; comp < 9; ++comp) {{
            WriteCUDA(&d_f_persistent[IDX_F(comp, i)], f_5th_cache[comp]); // Commits the cached state component to persistent memory.
        }} // END LOOP: nine photon state components

        // Advance the affine-parameter or coordinate-time tracker.
{integration_parameter_update}

        // Reset Retries & Set Status.
        WriteCUDA(&d_retries[i], 0); // Resets the retry counter to zero for the active ray.
        WriteCUDA(&d_status[i], ACTIVE); // Preserve the accepted step for event detection.

@NEXT_STEP_STATUS@{accepted_time_window_step_cap}
@TEMPORAL_CAP_DIAGNOSTIC@@ACCEPTED_TEMPORAL_CAP@
        // Commit the newly adapted step size $h$ to memory.
        WriteCUDA(&d_h[i], h_new); // Commits the newly adapted step size $h$ to memory.
    }} // END IF: err_norm <= 1.0
    else {{
        //==========================================
        // REJECTED STEP HANDLING
        //==========================================
        // Increment Retry Counter.
        const int new_retries = retries + 1; // Updated retry count for the current step.
        WriteCUDA(&d_retries[i], new_retries); // Commits the incremented retry count to memory.

        // Update Status for fatal unrecoverable errors vs recoverable rejections.
        if (new_retries > {cd_access}rkf45_max_retries) {{
            WriteCUDA(&d_status[i], FAILURE_RKF45_REJECTION_LIMIT); // Updates the ray status flag to a fatal rejection failure.
        }} else {{
            WriteCUDA(&d_status[i], REJECTED); // Updates the ray status flag to a recoverable rejection.
        }} // END ELSE: recoverable rejection status

@TEMPORAL_CAP_DIAGNOSTIC@@REJECTED_TEMPORAL_CAP@
        // Commit the scaled retry step size $h$ to memory without overwriting persistent state vectors.
        WriteCUDA(&d_h[i], h_new); // Commits the scaled retry step size $h$ to memory.
    }} // END ELSE: rejected step handling
{trial_debug_output}

    //==========================================
    // MACRO CLEANUP
    //==========================================
    // Undefine macros to ensure hermetic compilation and prevent redefinition errors.
    #undef IDX_F
    #undef IDX_K
    """

    core_math = (
        core_math.replace(
            "@NEXT_STEP_STATUS@",
            (
                "        termination_type_t next_step_status = ACTIVE;\n"
                if enable_numerical_time_window_step_cap
                else ""
            ),
        )
        .replace(
            "@ACCEPTED_TEMPORAL_CAP@",
            (
                """        h_new = rkf45_cap_numerical_step(
            commondata, h_new, f_5th_cache[4], &next_step_status);
        // Zero marks an accepted step with no permissible next step.
        if (next_step_status != ACTIVE)
            h_new = 0.0;"""
                if enable_numerical_time_window_step_cap
                else ""
            ),
        )
        .replace(
            "@REJECTED_TEMPORAL_CAP@",
            (
                """        if (d_status[i] == REJECTED) {
            h_new = rkf45_cap_numerical_step(
                commondata, h_new, ReadCUDA(&d_f_start[IDX_F(4, i)]),
                &d_status[i]);
        } // END IF: cap retry step"""
                if enable_numerical_time_window_step_cap
                else ""
            ),
        )
    )

    temporal_cap_diagnostic = (
        "WriteCUDA(&d_trial_debug[i].h_before_temporal_cap, @STEP@);\n        "
        if enable_numerical_time_window_step_cap and enable_rkf45_trial_debug
        else ""
    )
    core_math = core_math.replace(
        "@TEMPORAL_CAP_DIAGNOSTIC@", temporal_cap_diagnostic.replace("@STEP@", "h_new")
    )
    kernel_body = f"{loop_preamble}\n{core_math}\n{loop_postamble}"

    launch_dict = {
        "threads_per_block": ["256", "1", "1"],
        "blocks_per_grid": ["(chunk_size + 256 - 1) / 256", "1", "1"],
        "stream": "stream_idx",
    }

    generated_prefunc, launch_code = parallel_utils.generate_kernel_and_launch_code(
        kernel_name="rkf45_finalize_and_control_kernel",
        kernel_body=kernel_body,
        arg_dict_cuda=arg_dict_cuda,
        arg_dict_host=arg_dict_host,
        parallelization=parallelization,
        launch_dict=launch_dict,
        cfunc_decorators="__global__" if parallelization == "cuda" else "",
    )
    prefunc += generated_prefunc

    includes = ["<limits.h>", "BHaH_defines.h", "BHaH_function_prototypes.h"]
    if parallelization == "cuda":
        includes.append("cuda_intrinsics.h")

    trial_debug_desc = (
        "    @param[out] d_trial_debug Optional per-ray trial diagnostic output.\n"
        if enable_rkf45_trial_debug
        else ""
    )
    gradient_desc = (
        "    @param[in] d_trial_gradient_max Maximum absolute metric derivative over all trial stages.\n"
        if enable_metric_gradient_tolerances
        else ""
    )
    desc = rf""" Finalizes the RKF45 step, checks errors, and updates state/stepsize.

    @param[in] commondata Global integration and numerical-spacetime parameters.
    @param[in,out] d_f_persistent Persistent nine-component state, updated on acceptance.
    @param[in] d_f_start Base nine-component state, read-only.
    @param[in] d_k_bundle Six derivative vectors $k_n$.
    @param[in,out] d_h Step size $h$, updated after acceptance or rejection.
    @param[in,out] d_status Ray status flag, updated on terminal failure.
    @param[in,out] d_integration_param Affine-parameter or coordinate-time tracker.
    @param[in,out] d_retries Retry counter, updated on rejected steps.
    @param[in,out] d_consecutive_min_steps Consecutive minimum-size attempts; zero when disabled.
{trial_debug_desc}{gradient_desc}
    @param chunk_size The number of rays in the current bundle.
    @param bundle_stride Distance between successive bundle components.
    @param stream_idx CUDA stream identifier when CUDA is enabled.

    @note When numerical-spacetime support requests the optional accepted-step
    cap, this routine becomes the runtime enforcement layer for the
    slot-based numerical time window mapped by the companion manager.
    """

    cfunc_type = "void"

    name = "rkf45_finalize_and_control"

    trial_debug_param = (
        "rkf45_trial_diagnostic_t *restrict d_trial_debug, "
        if enable_rkf45_trial_debug
        else ""
    )
    gradient_param = (
        "const double *restrict d_trial_gradient_max, "
        if enable_metric_gradient_tolerances
        else ""
    )
    params = (
        "const commondata_struct *restrict commondata, "
        "double *restrict d_f_persistent, "
        "const double *restrict d_f_start, "
        "const double *restrict d_k_bundle, "
        "double *restrict d_h, "
        "termination_type_t *restrict d_status, "
        "double *restrict d_integration_param, "
        "int *restrict d_retries, "
        "int *restrict d_consecutive_min_steps, "
        + trial_debug_param
        + gradient_param
        + "const long int chunk_size, const long int bundle_stride, "
        + "const int stream_idx"
    )

    include_CodeParameters_h = False

    body = launch_code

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
