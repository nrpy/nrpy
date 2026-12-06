# Generated Project CI

> GitHub Actions workflows, local build scripts, waveform regression checks, and proof limits for generated NRPy projects. · Status: confirmed
> Up: [Validation](index.md)

## Summary

GitHub workflows configure generated-project builds and scoped numerical
checks. The tables and commands below define their inputs, assertions, and
limits; they record no execution outcomes.

## Detail

### Configured Workflow Matrix

| Workflow step | Runner environment | Generation and build scope | Execution and numerical check scope |
| --- | --- | --- | --- |
| `static-analysis` | Linux / Python matrix | No generated `project/` builds | Module execution + static linters ([Static Analysis](static-analysis.md)) |
| `codegen-ubuntu` | Ubuntu/Python matrix | Installs NRPy; generates in `tmp/`, `make`/`make clean` default C/library examples, all SEOBNRv5 approximants x `{production, -calibration_no_spin, -calibration_spin, -nrpy_calibrated}`; MANGA excluded | No C execution; JAX install/call below |
| `codegen-mac` | macOS, Homebrew GSL | Same C/library and JAX builds; no Dendro | No C execution; JAX install/call below |
| `einsteintoolkit-validation` | Ubuntu/Apptainer | Builds generated ETLegacy wave/GR thorns and symlinked tests; no CarpetX | Cactus `Baikal`, `BaikalVacuum`, `WaveToyNRPy` testsuites (`RELTOL 1e-11`); nonzero failures fail the job |
| `dendro-validation` | Ubuntu/MPI, BSSN/fCCZ4 | Double-generates/builds W/chi against Dendrolib `master`, `CPU_ARCH=x86-64-v3` | [Dendro checks](../infrastructures/dendro/production-validation-and-deferred-checks.md): short MPI evolutions, restart/rank comparisons, FD ordering, stored reference, negative inputs |
| `dendro-validation-dendrolib-master` | Weekly/manual Ubuntu job | Explicit `--dendrolib-ref master` shallow clone; prints resolved revision | Same Dendro helper suite |
| `charmpp-validation` | Ubuntu/Apptainer | Builds superB elliptic, spectroscopy, collision | Collision via `charmrun +p2`; exit status only |
| `sebob-consistency-test` | Ubuntu matrix | Trusted/current SEOBNRv5 builds | Ten-input amplitude/phase median error versus perturbation baseline |
| `sebobv2-consistency-test` | Ubuntu matrix | Trusted/current SEBOBv2 builds | Same criterion via `sebobv2_consistency_check.py` |
| `projected-reference-and-matching` | Linux | Python analysis; current/prepared-reference SEBOBv2, frame/sampling tests, adapter | Attachment/NQC/IMR, bytes, strict inputs, PN tripwire, frames, sampling, adapter (Ev: `sebobv2-projected-attachment.yml`) |
| `generated-bhah-roundtrip` | Linux, float/double | Analysis; BHaH N1/N8 converters | Unequal xy/z maps, near-origin/difficult inversions, and N8 Cartesian shell in double (Ev: `spheroidal_fisheye_roundtrip_check.py`) |

Evidence (CI behavior): `main.yml`; `dendrolib-canary.yml`; `sebobv2-projected-attachment.yml`; `spheroidal_fisheye_roundtrip.yml`; `sebob_consistency_check.py`; `sebobv2_consistency_check.py`; `sebobv2_projected_attachment_check.py`; `spheroidal_fisheye_roundtrip_check.py`.

### Projected-Attachment References And Strict-Input Checks

The dedicated workflow analyzes Hamiltonians, PN equations, generators, and
checkers with Pylint `--fail-under=10` and the single-file static-analysis
script. Target execution runs doctests/trusted-expression comparisons; see
[Aligned-Spin Hamiltonian](../equations/seobnr/aligned-spin-hamiltonian.md) and
[Precessing Dynamics](../equations/seobnr/precessing-dynamics.md) for their meaning.

Evidence (CI behavior): `sebobv2-projected-attachment.yml::projected-reference-and-matching`; `single_file_static_analysis.sh::run_test_step`.

Scalar and projected reference checkouts use the same pinned upstream source,
independently of the candidate. Before generation the workflow removes exactly
the extra `/ self.nu` from aligned noncircular `dHreal_dr_dr` and
`dHreal_dr_dpphi`, whose first derivative already differentiates `Hreal/nu`.
Preparation requires each expected old expression exactly once and changes
only those divisions, retaining the upstream revised fit and generators.
Waveform byte comparisons therefore use prepared upstream references; the
reference, NQC, and IMR-phase bounds remain required.

Evidence (CI behavior): `sebobv2-projected-attachment.yml` reference checkouts, canonical Hessian preparation, and projected-reference comparison step.

`sebobv2_projected_attachment_check.py` takes `--project` for a built current
project generated with `--waveform-configuration projected-attachment
--projected-attachment-diagnostics`, plus required `--aligned-project`.
Optional `--baseline` and `--projected-baseline` supply scalar and projected
comparison executables. The workflow supplies both prepared upstream builds;
the projected reference retains its scalar fields and runtime
`use_projected_attachment` interface, while current input lists are defined
by the [SEBOBv2 generator](../examples/waveform-jax-pn-generators.md#sebobv2-generation-and-runtime-inputs).

For `CASE_DATA`, the checker compares the `10M` orbital/spin reference with
separately stepped RKF45 integration of the shared generated equations,
including starts inside `10M`. `check_handoff` requires attachment-time and
QNM equality; `check_matching` tests NQC residuals; `check_phase_overlap`
tests IMR phase agreement. Waveform rows must be finite with increasing times.
Each supplied baseline requires byte-identical waveform stdout for its cases.

Evidence (descriptive behavior): `sebobv2_projected_attachment_check.py::main`, `CASE_DATA`, `REFERENCE_SOURCE`, `read_waveform`, `check_handoff`, `check_matching`, `check_phase_overlap`.

The aligned PN-call tripwire must preserve stdout. Its prepared scalar
reference positive control must call PN dynamics and fail with the named
diagnostic and empty stdout. Selected invalid positional arguments and strict
parfile inputs likewise require exact diagnostics, failure status, and empty
stdout. `run_checked` bounds subprocess time and output-file size and checks
return status; temporary comparison files are removed on exit.

Evidence (descriptive behavior): `sebobv2_projected_attachment_check.py::compile_pn_tripwire`, `run_checked`, `main`.

These attachment checks do not independently test PN coefficients or
numerical-relativity agreement. The [generated orbital/PN selections](../equations/seobnr/precessing-dynamics.md#frequency-indexed-mean-model-and-its-limits)
bound which equations they exercise.

### PN Spin-Sampling Checker

`seobnr_spin_sampling_check.py` generates the public RHS, angular-momentum
evaluator, integrator, sampler, cleanup, and registered spin-state type through
central dynamics registration in fresh processes. A GNU linker wrapper observes
accepted production RK8PD steps without changing them. The numerical reference
independently integrates the same generated time RHS in orbital frequency with
RKF45, dividing axis/spin rates by `omega_dot` and refining its own tolerance.
It tests integration/interpolation without duplicating Hermite interpolation
or independently deriving PN coefficients.

Evidence (descriptive behavior): `seobnr_spin_sampling_check.py::generate`, `DRIVER`, `PROFILES`.

| Comparison | Required quantities |
| --- | --- |
| Compiled RHS | Input immutability; mean local normalization/tangency; spin torque tangency; body exchange and proper rotation; nonzero raw Eq. (72) longitudinal control. |
| Stored state | Common increasing knots matched to accepted steps; PN slopes in axis/chi1/chi2 order; raw samples identical to separate natural-cubic GSL evaluations. |
| Mean geometry | Unit returned axis; Eq. (65) `L` and both projection families reconstructed from the same vectors; spin components/magnitudes including zero/single-spin inputs. |
| Frequency points | Knots, midpoints, quarter points, both sides of stencil changes, first-interval interior, shared frequencies in `INITIAL_OMEGA..WINDOW_END`, and exact support endpoints. |
| Refinement | Separate ODE-tolerance and requested-initial-step changes, independently refined RKF45 references, first-interval/knot/midpoint/shared-frequency errors. |
| Query order | Repeated/reverse queries reproduce earlier values exactly; C arrays and parsed measurements are finite before maxima. |
| Domain and cleanup | Named rejection just outside support, NaN, and both infinities; cleared spline/accelerator/slope pointers, repeated cleanup, and rejection cleanup at exit. |

Evidence (descriptive behavior): `seobnr_spin_sampling_check.py::point_metrics`, `measure_output`, `bounds`, `refinement_metrics`, `check_rejection`, `DRIVER`.

`bounds` requires `COMPONENT_BOUND = 1e-7` absolute error for every returned
mean-state component and spin magnitude, including default integration settings,
along with reference-refinement and geometric/RHS bounds. Raw sampling has its
own literal-spline controls. `refinement_metrics` reports trends and possible
roundoff plateaus, not monotonic improvement of every error. GSL can reject the
requested initial step. Finite-point bounds are not a global frequency-interval
supremum or proof of dissipative closure, instantaneous-trajectory equivalence,
strong-field accuracy, or numerical-relativity waveform agreement.

Evidence (descriptive behavior): `seobnr_spin_sampling_check.py::COMPONENT_BOUND`, `bounds`, `refinement_metrics`.

Without arguments this checker runs only metric/parser doctests. From an
isolated repository root on Linux with Python dependencies, GCC/GSL, GNU linker
wrapping, `clang-format`, `env`, and `prlimit`, explicitly run

```bash
PYTHONPATH=. python -B nrpy/examples/tests/seobnr_spin_sampling_check.py --run --sanitizers
```

`--run` enables generation/build/numerical checks; `--sanitizers` adds
representative raw/mean ASan/UBSan builds with leak checking. `--default-only`
selects default mean `single`, `q3`, `T2` cases. `--output-dir DIR` retains
generated files, numerical output, and `results.json` in an absent or empty
caller-supplied directory; otherwise temporary output is removed on exit.
These options require `--run`. Caches stay inside the checker's output;
`run_checked` bounds subprocesses.

Evidence (descriptive behavior): `seobnr_spin_sampling_check.py::main`, `__main__`; `sebobv2_projected_attachment_check.py::run_checked`.

The dedicated workflow includes this checker and generators in its path
filters/analysis and invokes `--run --sanitizers` under `timeout 600s` in
`Check the generated PN mean-axis sampler and raw control`.

Evidence (CI behavior): `sebobv2-projected-attachment.yml` path filters, analysis, and PN mean-axis sampler step.

### Prescribed-Frame Checker

`seobnr_precessing_frame_check.py` generates each mode selection in a fresh
process through public registrars and `CFunction` output. The C driver calls
the frame constructor, quaternion mode rotation, observer projection, and
shared J basis. `MODE_SELECTIONS` includes default modes through l=5,
`(2,2)` alone, and reordered `[(3,3),(2,0),(2,1)]` with complex `m=0`.
Every selected degree is checked in complete signed-m order.

Evidence (descriptive behavior): `seobnr_precessing_frame_check.py::MODE_SELECTIONS`, `generate`, `DRIVER_BODY`.

| Comparison | Inputs and required quantities |
| --- | --- |
| Full frames | Fixed axis, precessing cone, pole crossings, uniform/nonuniform times, short histories, C3-joined path through `e_z`, `e_x`, `-e_y`; full matrices/quaternions, axial phase, norm, continuous signs, refinement reduction. |
| Independent modes/strain | Cartesian complex STF quadrupoles for histories and 70-digit angular-momentum matrix exponentials for pointwise rotations; neither evaluates production Wigner expressions. |
| Conventions | `BQ=I`, noncommuting rotations, z phases, real/imaginary inputs, complex `m=0` once, J-chart switches, `q -> -q`, compensated axial gauge, observer poles, inverse rotation, mode power, rigid source-observer covariance. |
| Frequency independence | Vary auxiliary frequency labels at fixed times/axes and require byte-identical output; labels never enter the constructor. |
| Storage | Empty/singleton histories, allocation-size overflow, every observed constructor allocation failure for singleton/spline histories, unchanged output on failure, freed workspace, malformed/oversized driver input. |

Evidence (descriptive behavior): `seobnr_precessing_frame_check.py::lie_rotation`, `stf_reference`, `Product.compare`, `check_points`, `check_histories`, `check_seed_history`, `check_storage`.

The histories assume resolved, nonantipodal neighbors. These tests establish
prescribed-frame numerical behavior, not PN evolution or waveform accuracy.
Without arguments only inexpensive metric doctests run. In an isolated Linux
repository with Python dependencies, a GCC-compatible compiler, GNU linker
allocation wrapping, `clang-format`, `env`, and `prlimit`, run

```bash
PYTHONPATH=. python -B nrpy/examples/tests/seobnr_precessing_frame_check.py --run --sanitizers
```

`--sanitizers` requires `--run` and adds ASan/UBSan storage and representative
numerical checks. `--run --seed-history-only` selects the C3-joined `(2,2)`
history. Bounded subprocesses and generated sources, inputs, executables,
outputs, and caches use an automatically removed `TemporaryDirectory`
respecting `TMPDIR`. The dedicated workflow explicitly invokes
`--run --sanitizers` in `Check generated prescribed frames, signed modes, and polarizations`.

Evidence (descriptive behavior): `seobnr_precessing_frame_check.py::main`, `__main__`; corroboration: `sebobv2-projected-attachment.yml` prescribed-frame step.

### PN-To-Frame Adapter And Same-Build IMR Comparison

`Check the PN-to-frame adapter and unchanged IMR output` generates projected
SEBOBv2 with both development sandbox flags. For the default projected input
it requires finite common-time `validation_waveform.txt` rows, increasing
times, sampled orbital axes matching quaternion images of `e_z`, quaternion
norm, and mode-power conservation. Stdout must match ordinary projected
generation byte for byte in the same build environment.

Evidence (CI behavior): `sebobv2-projected-attachment.yml` PN-to-frame adapter step; corroboration: `sebobv2.py::generate_project`, `register_CFunction_main_c`.

Diagnostics cover inspiral before NQC. This verifies adapter calls and output,
without independently validating PN physics, full vector-spin/orbital coupling,
or ringdown continuation. Prepared-reference waveform bytes and attachment/NQC/
phase numerical bounds remain separate requirements. Workflow configuration
and these prospective bounds record no execution result.

### `sebobv1_jax` install-and-call step

Both `codegen-ubuntu` and `codegen-mac` generate `sebobv1_jax`, run `pip install .` inside the generated package, import `SEOBNRv5_aligned_spin_coefficients`, and evaluate it eagerly (without `jax.jit`) on Python scalars `(1.5, 0.3, -0.2, 0.02, 2.4627455127717882e-05, 50.0)`, printing the returned `Commondata`. The step fails only on generation, install, import, or call exceptions; it asserts no numerical field values and runs no `pytest`, `float32`, traced, or GPU/TPU execution.

Evidence (CI behavior): `.github/workflows/main.yml` (`codegen-ubuntu`, `codegen-mac`).

### Proof Limits, Local CI Script, And Unverified Paths

Compilation establishes compile/link compatibility; exit status alone gives no
numerical assertion ([Code Test Policy](code-test-policy.md), [Examples Exception](examples-product-exception.md)).
Cactus testsuites and waveform RMSE scripts test regression tolerances, not
global convergence. Charm++ invocation is documented in its Quickstart; CI
does not test superB restart, `Psi4`, elliptic residual stopping, load balancing,
TRAM, sections, or zero-copy paths.

The manual `.github/full_nrpy_local_ci.sh` analyzes Python, generates superB
and Carpet/CarpetX without host builds, and compiles selected standalone
projects. Its `--cuda` list covers wave, elliptic, black-hole, hydro, and TOV
examples, but TOVola ignores the token and builds plain C. The script installs
no `nvcc` and runs no binary.

[Dendro Production Validation](../infrastructures/dendro/production-validation-and-deferred-checks.md)
defines CLI options, reference rounding, and untested Dendro modes. Other
unverified GitHub paths are CarpetX build/runtime, CUDA execution, geodesics,
GRoovy, MANGA, and Kasner. Generated `project/` output follows
[Generated Output Boundaries](../architecture/generated-output-boundaries.md).

Evidence (CI behavior): `.github/workflows/main.yml`; `.github/full_nrpy_local_ci.sh`; `nrpy/examples/et_WaveToyfiles/test/test.ccl`; `dendro_application_check.py`.

## Sources

- [main.yml](../../.github/workflows/main.yml) - main workflow jobs
- [dendrolib-canary.yml](../../.github/workflows/dendrolib-canary.yml) - `dendro-validation-dendrolib-master`
- [sebobv2-projected-attachment.yml](../../.github/workflows/sebobv2-projected-attachment.yml) - scoped SEBOBv2/PN/frame checks
- [single_file_static_analysis.sh](../../.github/single_file_static_analysis.sh) - `run_test_step`, target execution
- [spheroidal_fisheye_roundtrip.yml](../../.github/workflows/spheroidal_fisheye_roundtrip.yml) - `generated-bhah-roundtrip`
- [full_nrpy_local_ci.sh](../../.github/full_nrpy_local_ci.sh) - `example_scripts`, `cuda_example_scripts`
- [sebob_consistency_check.py](../../nrpy/examples/tests/sebob_consistency_check.py) - `calculate_rmse`, `process_input_set`, `__main__`
- [sebobv2_consistency_check.py](../../nrpy/examples/tests/sebobv2_consistency_check.py) - `calculate_rmse`, `process_input_set`, `__main__`
- [Projected checker](../../nrpy/examples/tests/sebobv2_projected_attachment_check.py) - cases, RKF45, matching, bytes, tripwire, bounded execution
- [PN sampler checker](../../nrpy/examples/tests/seobnr_spin_sampling_check.py) - generation, RHS/storage/geometry, bounds, refinement, rejection, CLI
- [Frame checker](../../nrpy/examples/tests/seobnr_precessing_frame_check.py) - mode selections, generation, independent references, point/history/storage checks, CLI
- [sebobv2.py](../../nrpy/examples/sebobv2.py) - `generate_project`, `register_CFunction_main_c`, adapter sandbox
- [spheroidal_fisheye_roundtrip_check.py](../../nrpy/examples/tests/spheroidal_fisheye_roundtrip_check.py) - `main`, generated BHaH N1/N8 coordinate checks
- [dendro_application_check.py](../../nrpy/examples/tests/dendro_application_check.py) - `Leg.run`, `PROFILE_P`, `PROFILE_O`, `Leg.run_negatives`
- [dendro_application_check_reference.py](../../nrpy/examples/tests/dendro_application_check_reference.py) - `trusted_dict`
- [CMakeLists.py](../../nrpy/infrastructures/Dendro/CMakeLists.py) - `FetchContent_Declare` for Dendrolib `master`
- [test.ccl](../../nrpy/examples/et_WaveToyfiles/test/test.ccl) - `TEST WaveToyNRPy_test`, `RELTOL 1e-11`
- [README.md](../../README.md) - `## Project Families and Example Generators`, `## What Gets Generated?`
- [Adding a test case](https://docs.einsteintoolkit.org/et-docs/Adding_a_test_case) - `A test case is...`
- [Charm++ Quickstart](https://charm.readthedocs.io/en/v8.0.0/quickstart.html) - `Compiling the Example`, `Running the Example`

## See Also

- Depends on: [Code Test Policy](code-test-policy.md)
- Contrasts with: [Static Analysis](static-analysis.md)
- See also: [Test Oracles And Safe Updates](test-oracles-and-safe-updates.md)
