# Generated Project CI

> CI coverage for generated projects, external backend validation, and waveform consistency checks. · Status: confirmed
> Up: [Validation](index.md)

## Summary

Workflow YAML separates static analysis, Ubuntu/macOS code generation, ETLegacy
regression, Dendro application validation plus a weekly run of the same checks
against the head of Dendrolib's master branch, Charm++/superB, and
trusted/current waveform consistency routes. These are configured routes, not
execution-result snapshots.

## Detail

Configured GitHub job map:

| Job | Configured context | Generate/build scope | Run/result-check scope |
| --- | --- | --- | --- |
| `static-analysis` | Configured Linux/Python matrix | No generated project coverage | Python file execution plus version-dependent static checks; see [Static Analysis](static-analysis.md) |
| `codegen-ubuntu` | Configured Ubuntu/Python matrix | Installs NRPy, generates in `tmp/`, and builds the selected default C/library projects with `make`, spanning elliptic, wave, black-hole, PN, SEOBNR, TOV, hydro, BHaHAHA, and `sebobv2` routes. It generates and installs `sebobv1_jax`, then calls `SEOBNRv5_aligned_spin_coefficients` once with Python-scalar inputs and prints the result. | The `make` builds run no generated executable, and `make clean` follows each; the JAX call checks no returned value; MANGA commands are commented out. |
| `codegen-mac` | Configured macOS/Python matrix | Same selected default C/library builds and JAX generation, install, and call as Ubuntu; no Dendro generation or build; GSL installed with Homebrew | No generated C executable or test is run; the JAX call checks no returned value. |
| `einsteintoolkit-validation` | Configured Ubuntu/Apptainer Einstein Toolkit image | Generates `carpet_wavetoy_thorns.py` and `carpet_baikal_thorns.py`, links ETLegacy thorns/fixtures into ET, then builds ET | Runs the configured Baikal, BaikalVacuum, and WaveToyNRPy Cactus testsuites and fails on reported failures. No `carpetx_*` generation/build/run. |
| `dendro-validation` | Ubuntu 24.04 runner with apt-installed Open MPI, GSL, BLAS/LAPACK, and gfortran; matrix `formulation: [bssn, fccz4]`; 75-minute job timeout | Each leg runs `nrpy/examples/tests/dendro_application_check.py`, which generates the W and chi projects twice, configures and builds them against Dendrolib master, solves TwoPunctures once per variant, and runs short MPI evolutions with a scheduled remesh test, horizon finds, wave extraction, checkpoint and restore, 1/3/4-rank repeats, FD4/6/8 initialization, a stored-reference comparison of the evolved diagnostics, and process-boundary rejections. | Proves only the named layers for the helper's CI profiles: generation determinism, compile/link compatibility, closed-form TwoPunctures ADM and horizon-mass agreement, symmetry properties, restart identity, rank-count agreement, agreement with the stored reference for the evolved diagnostics (a regression check, not a correctness proof), ordering of the initial Hamiltonian-constraint norm with FD order (not a convergence test), and the listed rejections. It is not long-time, merger, or production-resolution evidence. |
| `dendro-validation-dendrolib-master` (`dendrolib-canary.yml`) | Weekly schedule and manual dispatch only; same runner, packages, matrix, and timeout as `dendro-validation`. | Runs the same helper with `--dendrolib-ref master`: Dendrolib is cloned at the head of its master branch through an explicit shallow clone, and the resolved commit is printed. | Same checks as `dendro-validation`; a pass or failure is evidence only for the printed Dendrolib commit, and pull requests also use master through the generated CMake project. |
| `charmpp-validation` | Configured Ubuntu/Apptainer Charm++ context | Generates and builds the configured superB elliptic, spectroscopy, and collision projects | Runs the configured collision executable through `charmrun`; no explicit scientific-output assertion beyond process success. |
| `sebob-consistency-test` | Configured Ubuntu matrix | Checks out the workflow-selected trusted revision; generates/builds trusted and current SEOBNRv5 variants | Each helper invocation rebuilds both executables, uses exactly ten deterministic inputs, and requires median current/trusted amplitude-plus-phase error not exceed the perturbation-derived baseline. |
| `sebobv2-consistency-test` | Same Ubuntu matrix shape | Generates/builds trusted and current `sebobv2` at the workflow-selected trusted revision | Uses the same ten-input and median-error criterion. |
| `projected-reference-and-matching` (`sebobv2-projected-attachment.yml`) | Path-filtered pull requests and pushes to `main`, plus manual dispatch | Analyzes the listed Python modules, including Hamiltonians, PN equations, dynamics/sampler registrars, and the spin-sampling checker; builds current `aligned` and diagnostic `projected-attachment` SEBOBv2 projects and independently corrected pinned scalar/projected references; generates prescribed-frame and PN-sampling C tests with ordinary and ASan/UBSan builds, plus a PN-adapter diagnostic sandbox | Runs projected reference/matching checks, corrected-reference waveform byte comparisons, strict-input rejections, and the aligned PN-call tripwire; explicitly invokes prescribed-frame and spin-sampling checkers and checks PN-adapter finite output, quaternion norm, mode power, and unchanged IMR stdout. |

Claim evidence:
- Claim: `sebobv2-projected-attachment.yml` configures `projected-reference-and-matching` to analyze the listed modules, build current aligned and diagnostic projected executables and independently corrected pinned scalar/projected references, invoke the projected checker with all comparison paths, run both `seobnr_precessing_frame_check.py --run --sanitizers` and `seobnr_spin_sampling_check.py --run --sanitizers`, and execute a PN-adapter diagnostic comparison. The workflow establishes configured checks, not a hosted pass.
- Role: CI behavior
- Deciding authority: [sebobv2-projected-attachment.yml](../../.github/workflows/sebobv2-projected-attachment.yml), `on`, `projected-reference-and-matching`, `Analyze the modified Python modules`, `Apply the canonical Hessian normalization to comparison sources`, `Check generated prescribed frames, signed modes, and polarizations`, `Check the generated PN mean-axis sampler and raw control`, `Check projected references through NQC and merger-ringdown`, and `Check the PN-to-frame adapter and unchanged IMR output`
- Corroboration: [sebobv2_projected_attachment_check.py](../../nrpy/examples/tests/sebobv2_projected_attachment_check.py), [seobnr_precessing_frame_check.py](../../nrpy/examples/tests/seobnr_precessing_frame_check.py), and [seobnr_spin_sampling_check.py](../../nrpy/examples/tests/seobnr_spin_sampling_check.py), `__main__` and `main`, define the invoked options and checks.

The dedicated analysis step explicitly includes
`SEOBNRv5_aligned_spin_Hamiltonian.py`,
`SEOBNRv5_quasi_precessing_spin_Hamiltonian.py`, and
`SEOBNRv5_spin_evolution_equations.py`. For each listed module it runs direct
Pylint with `--fail-under=10` and the single-file static-analysis script,
whose target execution invokes the module's doctests and trusted-expression
comparison. The equation checks cover the singly normalized canonical
Hessians, the isolated Eq. (49a) in-plane coefficient, exact PN spin-norm,
raw longitudinal-rate, and mean-rate tangency identities, body exchange, and
a proper-rotation comparison.
Their meanings and limits are documented in [Aligned-Spin
Hamiltonian](../equations/seobnr/aligned-spin-hamiltonian.md) and [Precessing
Dynamics](../equations/seobnr/precessing-dynamics.md).

The scalar and projected reference sources are pinned independently of the
candidate. Before generating their executables, the workflow removes only the
extra `/ self.nu` from the aligned Hamiltonian definitions of
`dHreal_dr_dr` and `dHreal_dr_dpphi`; their first derivative already
differentiates `Hreal/nu`. The preparation requires each expected old expression
to occur exactly once and retains the other historical equations and callers.
Thus byte equality is required against independently corrected pinned
references, not unmodified historical output. The reference, NQC, and IMR-phase
numerical bounds are unchanged by this preparation.

Claim evidence:
- Claim: The dedicated workflow analyzes the aligned/quasi-precessing Hamiltonian and PN modules, and prepares its independently pinned comparison sources solely by removing the extra `nu` division from the aligned noncircular `rr` and `r,pphi` Hessians before generation. Byte comparisons use those corrected references; the numerical matching bounds remain required.
- Role: CI behavior
- Deciding authority: [sebobv2-projected-attachment.yml](../../.github/workflows/sebobv2-projected-attachment.yml), `Analyze the modified Python modules`, `Apply the canonical Hessian normalization to comparison sources`, and `Check projected references through NQC and merger-ringdown`
- Corroboration: [single_file_static_analysis.sh](../../.github/single_file_static_analysis.sh), target execution; the Hamiltonian constructors' circular-restriction and finite-difference doctests; [SEOBNRv5_spin_evolution_equations.py](../../nrpy/equations/seobnr/SEOBNRv5_spin_evolution_equations.py), constructor doctests; [sebobv2_projected_attachment_check.py](../../nrpy/examples/tests/sebobv2_projected_attachment_check.py), `main`, `check_handoff`, `check_matching`, and `check_phase_overlap`.

The projected checker takes `--project` for a built current project generated
with `--waveform-configuration projected-attachment
--projected-attachment-diagnostics` and requires `--aligned-project` with it.
`--baseline` optionally supplies the historical scalar comparison executable,
while `--projected-baseline` supplies the historical projected comparison
executable that accepts scalar spin fields and `use_projected_attachment`.
The dedicated workflow supplies both after the Hessian preparation above.
For `CASE_DATA`, the checker compares the `10M` orbital and spin reference with
RKF45 integration of the shared generated equations, checks attachment-time and
QNM equality, NQC matching residuals, IMR phase overlap, and finite output with
increasing times. It requires byte-identical current/baseline waveform stdout
for each supplied baseline. Its aligned PN-call tripwire must preserve stdout;
the historical scalar positive control must call PN dynamics and fail with the
named diagnostic and empty stdout. Selected invalid CLI and strict-parfile inputs
must likewise fail with exact diagnostics and empty stdout. `run_checked`
bounds subprocess execution time and output-file size and checks return status;
temporary comparison files are removed on exit. These assertions test the
selected model calculations and inputs, not agreement with numerical relativity.

Claim evidence:
- Claim: With the project arguments above, the projected checker asserts reference and attachment numerics, waveform byte equality for supplied baselines, strict-input failure diagnostics with empty stdout, and absence of aligned PN calls using a tripwire and optional historical scalar positive control. The dedicated workflow supplies independently corrected pinned baselines; bounded subprocesses and temporary-file cleanup apply, and these checks do not establish numerical-relativity accuracy.
- Role: descriptive behavior
- Deciding authority: [sebobv2_projected_attachment_check.py](../../nrpy/examples/tests/sebobv2_projected_attachment_check.py), `__main__`, `main`, `CASE_DATA`, `REFERENCE_SOURCE`, `read_waveform`, `check_handoff`, `check_matching`, `check_phase_overlap`, `compile_pn_tripwire`, and `run_checked`
- Corroboration: [sebobv2-projected-attachment.yml](../../.github/workflows/sebobv2-projected-attachment.yml), `Check projected references through NQC and merger-ringdown` supplies the current and baseline projects; configuration does not establish execution outcomes.

Both current SEBOBv2 configurations generate aligned-spin orbital kernels.
The quasi-precessing Hamiltonian's `AinplaneSS_avg` correction is therefore
covered as an expression, not as a term in a full vector-spin-coupled orbital
calculation. Projected generation keeps the raw PN default. The mean-axis
model and its consistent sampler are exercised separately by the PN checker
below; their mathematical basis is in [Precessing
Dynamics](../equations/seobnr/precessing-dynamics.md#unit-mean-axis-construction).
P5 orbital coupling remains unimplemented.

Claim evidence:
- Claim: Generated SEBOBv2 orbital comparisons exercise aligned-spin kernels in both configurations and raw PN sampling for projected attachment. The separate mean-axis PN checker exercises the implemented mean sampler; neither comparison exercises P5 quasi-precessing orbital coupling.
- Role: CI behavior
- Deciding authority: [sebobv2.py](../../nrpy/examples/sebobv2.py), `generate_project`, aligned-spin initial-condition and dynamics registrations; [sebobv2-projected-attachment.yml](../../.github/workflows/sebobv2-projected-attachment.yml), generation and comparison steps
- Corroboration: [SEOBNRv5_quasi_precessing_spin_Hamiltonian.py](../../nrpy/equations/seobnr/SEOBNRv5_quasi_precessing_spin_Hamiltonian.py), `AinplaneSS_avg` doctest; [seobnr_spin_sampling_check.py](../../nrpy/examples/tests/seobnr_spin_sampling_check.py), `PROFILES` and `generate`, register the separate raw and mean PN calculations.

The PN spin-sampling checker generates the actual public RHS, angular-momentum
evaluator, integrator, sampler, cleanup, and registered `SEOBNRv5_spin_state`
type through central dynamics registration in fresh processes. A GNU linker
wrapper observes accepted production RK8PD steps without changing them.
The reference independently steps the same generated time RHS in orbital
frequency using RKF45, dividing the axis and spin rates by `omega_dot`, and
refines its own integration tolerance. This provides numerical integration
and interpolation validation, not independent PN-coefficient proof.

| PN comparison | Checked behavior and scope |
| --- | --- |
| Compiled point RHS | Input immutability, mean-axis local normalization and tangency, physical-spin torque tangency, body exchange, and proper rotation; a raw-control input must retain the nonzero longitudinal Eq. (72) component. |
| Stored state and raw control | Shared increasing knot arrays matched to observed accepted steps; stored PN slopes in axis/chi1/chi2 order; raw sampler values equal separate natural-cubic GSL evaluations. |
| Mean sampled geometry | Unit returned axis, reduced Eq. (65) from the same sampled vectors, both spin-projection families, physical spin components and magnitudes, including zero-spin and single-spin cases. |
| Frequency comparisons | Retained knots, interval midpoints and quarter points, points on both sides of Hermite-stencil switches, interior points of the first interval, and fixed shared frequencies within `INITIAL_OMEGA..WINDOW_END`; exact first and last support endpoints are additionally compared with observed production knot states. |
| Numerical refinement | `PROFILES` separately varies ODE tolerances and the requested initial-step divisor; compares against independently refined RKF45 references and reports first-interval, knot, midpoint, and shared-frequency trends. Accepted first steps can differ when GSL rejects a requested step. |
| Query order and finite values | Repeated and reverse-order queries must reproduce the earlier values exactly; compiled arrays and parsed measurements must be finite before maxima are computed. |
| Domain and cleanup | Mean sampling rejects immediately below/above support, NaN, and both infinities with the exact named diagnostic. Generated cleanup clears spline, accelerator, and slope pointers and tolerates a repeated call; the rejection driver registers cleanup at exit. Representative raw and mean cases also use ASan/UBSan and leak checking. |

`bounds` applies the prospective `COMPONENT_BOUND = 1e-7` absolute limit to
all returned mean-state components against the fine reference and to spin
magnitude errors, including the unchanged default integration settings.
It separately requires the reference-refinement bound and geometric/RHS
identities. Raw sampling has its own literal-spline control requirements.
`refinement_metrics` reports error trends and possible roundoff plateaus;
it does not require every refinement to decrease every error. A bound on the
sampled points is not a global supremum over the frequency interval. None of
these checks establishes full dissipative closure, arbitrary instantaneous
trajectory equivalence, strong-field accuracy, or agreement with numerical
relativity.

Claim evidence:
- Claim: The PN checker calls the compiled public functions, observes actual production steps, compares raw spline values and mean sampled geometry, and uses independently refined RKF45 stepping in frequency as a numerical reference for knots and off-knot queries. It checks finite values, query order, domain rejection, and generated cleanup with optional sanitizers. Its finite-point bounds and refinement reports do not prove PN coefficients, a global error supremum, or waveform accuracy.
- Role: descriptive behavior
- Deciding authority: [seobnr_spin_sampling_check.py](../../nrpy/examples/tests/seobnr_spin_sampling_check.py), `CASES`, `PROFILES`, `generate`, `HEADER`, `DRIVER`, `point_metrics`, `measure_output`, `bounds`, `refinement_metrics`, `check_rejection`, and `main`
- Corroboration: [SEOBNRv5_quasi_precessing_spin_dynamics.py](../../nrpy/infrastructures/BHaH/seobnr/dynamics/SEOBNRv5_quasi_precessing_spin_dynamics.py), `register_CFunction_SEOBNRv5_quasi_precessing_spin_dynamics`, and [SEOBNRv5_quasi_precessing_spin_sample.py](../../nrpy/infrastructures/BHaH/seobnr/dynamics/SEOBNRv5_quasi_precessing_spin_sample.py), `register_CFunction_SEOBNRv5_quasi_precessing_spin_sample`, define the actual generated functions under test. The Hermite interpolation is not duplicated as a reference.

Without arguments, `seobnr_spin_sampling_check.py` runs only metric and
output-parser doctests. In an isolated repository copy on Linux with the
Python dependencies, GCC/GSL, GNU linker wrapping, `clang-format`, `env`, and
`prlimit` available, run from the repository root:

```bash
PYTHONPATH=. python -B nrpy/examples/tests/seobnr_spin_sampling_check.py --run --sanitizers
```

`--run` enables generation, compilation, and numerical checks;
`--sanitizers` adds representative ASan/UBSan builds. `--default-only`
restricts execution to default mean-axis `single`, `q3`, and `T2` inputs.
`--output-dir DIR` retains generated sources, numerical output, and
`results.json` in an absent or empty caller-owned directory; otherwise the
owned temporary directory is removed on exit. These options require `--run`.
The checker reuses `run_checked` for bounded subprocesses and creates caches
inside its owned output. Measurements and resolved tool versions belong in
command output or CI, not the KB.

The dedicated workflow includes the checker in pull-request and push path
filters, analyzes it with the RHS, dynamics, and sampler modules, and invokes
`--run --sanitizers` under `timeout 600s` in
`Check the generated PN mean-axis sampler and raw control`.

Claim evidence:
- Claim: The dedicated workflow path filters and analysis include the PN sampling checker and generating modules, and its named PN step explicitly invokes `seobnr_spin_sampling_check.py --run --sanitizers` with an overall timeout. Local C execution is opt-in; default execution is metric/parser doctests, with temporary cleanup unless output retention is requested.
- Role: CI behavior
- Deciding authority: [sebobv2-projected-attachment.yml](../../.github/workflows/sebobv2-projected-attachment.yml), `on`, `Analyze the modified Python modules`, and `Check the generated PN mean-axis sampler and raw control`; [seobnr_spin_sampling_check.py](../../nrpy/examples/tests/seobnr_spin_sampling_check.py), `main` and `__main__`
- Corroboration: [sebobv2_projected_attachment_check.py](../../nrpy/examples/tests/sebobv2_projected_attachment_check.py), `run_checked`, supplies subprocess limits. Workflow configuration does not establish any execution outcome.

The prescribed-frame checker generates each mode selection in a fresh Python
process through the public registrars and `CFunction` output. Its C driver
calls `SEOBNRv5_coprecessing_frame`, `SEOBNRv5_coprecessing_rotations`, and
`SEOBNRv5_observer_strain` in sequence, with the shared `SEOBNRv5_J_frame`.
It tests the actual generated numerical functions, rather than copied numerical
bodies. `MODE_SELECTIONS` includes the default positive-m inputs through l=5,
`(2,2)` alone, and reordered `[(3,3),(2,0),(2,1)]` with complex `m=0`.
Every selected degree is compared in full signed-m order.

| Comparison | Prescribed inputs and checked quantities |
| --- | --- |
| Full frame histories | Fixed axes, a precessing cone, north/south pole crossings, uniform and nonuniform time grids, short histories, and a smooth C3-joined history visiting `e_z`, `e_x`, and `-e_y`; compares quaternions up to sign, full rotation matrices, axial phase, unit norm, consecutive signs, and the required refinement-error reduction. Neighboring axes remain resolved and nonantipodal. |
| Independent modes and strain | Cartesian complex symmetric trace-free (STF) quadrupoles provide history comparisons; 70-digit exponentials of angular-momentum matrices provide independent pointwise rotations for every selected degree. Neither reference evaluates the production Wigner expressions. |
| Conventions and covariance | `BQ=I`, noncommuting rotations, source z phases, isolated real/imaginary mode inputs, complex `m=0` included once, J-chart switches, `q -> -q`, constant axial-gauge changes with compensating mode phases, observer poles, inverse rotation, mode power, and rigid source-observer rotation with the polarization-basis phase. |
| Frequency independence | Changes auxiliary frequency labels while holding times and axes fixed and requires byte-identical output; those labels are never passed to the constructor. |
| Storage and driver failures | Empty and singleton histories, allocation-size overflow, injected failure at every constructor allocation observed for singleton and spline histories, unchanged output on failure, released workspace, and malformed or oversized driver inputs. |

Claim evidence:
- Claim: The checker exercises the public generated constructor-to-modes-to-observer calculation for default, `(2,2)`-only, and reordered complex-`m=0` inputs, comparing full prescribed frames and axial phase, signed modes, strain, covariance, and storage behavior. Analytic histories, Cartesian STF tensors, and 70-digit angular-momentum exponentials provide references independent of production Wigner expressions; these checks do not validate PN physics.
- Role: descriptive behavior
- Deciding authority: [seobnr_precessing_frame_check.py](../../nrpy/examples/tests/seobnr_precessing_frame_check.py), `MODE_SELECTIONS`, `generate`, `DRIVER_BODY`, `DRIVER_HELPERS`, `lie_rotation`, `stf_reference`, `Product.compare`, `check_points`, `check_histories`, `check_seed_history`, and `check_storage`
- Corroboration: [SEOBNRv5_coprecessing_angles.py](../../nrpy/infrastructures/BHaH/seobnr/SEOBNRv5_coprecessing_angles.py), `register_CFunction_SEOBNRv5_coprecessing_frame`, and [SEOBNRv5_coprecessing_rotations.py](../../nrpy/infrastructures/BHaH/seobnr/SEOBNRv5_coprecessing_rotations.py), the J-frame and mode/observer registrars, define the public functions called by the driver.

Without arguments, `seobnr_precessing_frame_check.py` runs only inexpensive
metric doctests. In an isolated repository copy on Linux with the Python
dependencies, a GCC-compatible compiler, GNU linker allocation wrappers,
`clang-format`, `env`, and `prlimit` available, run from the repository root:

```bash
PYTHONPATH=. python -B nrpy/examples/tests/seobnr_precessing_frame_check.py --run --sanitizers
```

`--run` enables generation, compilation, and numerical comparisons;
`--sanitizers` adds AddressSanitizer and UndefinedBehaviorSanitizer builds with
storage checks and representative prescribed inputs. `--run --seed-history-only`
restricts the calculation to the C3-joined history using the `(2,2)` selection.
The checker reuses `run_checked` for bounded subprocesses, keeps generated C,
inputs, outputs, executables, and caches in an owned `TemporaryDirectory`
respecting `TMPDIR`, and removes it on exit. Its fixed numerical bounds are
acceptance criteria, not recorded results. Printed numerical measurements and
tool versions belong in command output or CI, outside the KB.

Claim evidence:
- Claim: Prescribed-frame C execution requires explicit `--run`; `--sanitizers` adds ASan/UBSan builds and requires `--run`, while no arguments run only metric doctests. The helper uses bounded subprocesses and automatically removed temporary output, and the dedicated workflow explicitly invokes `--run --sanitizers`.
- Role: descriptive behavior
- Deciding authority: [seobnr_precessing_frame_check.py](../../nrpy/examples/tests/seobnr_precessing_frame_check.py), `main` and `__main__`; [sebobv2_projected_attachment_check.py](../../nrpy/examples/tests/sebobv2_projected_attachment_check.py), `run_checked`
- Corroboration: [sebobv2-projected-attachment.yml](../../.github/workflows/sebobv2-projected-attachment.yml), `Check generated prescribed frames, signed modes, and polarizations`, supplies the explicit invocation in scoped CI.

The dedicated workflow also generates a projected SEBOBv2 executable with
`validate_sandbox_flag` and `enable_sandbox_diagnostics_flag` enabled. Its
`Check the PN-to-frame adapter and unchanged IMR output` step runs the default
projected input, requires finite `validation_waveform.txt` rows with increasing
times, checks sampled orbital axes against quaternion images of the z axis,
checks quaternion norm and total mode-power conservation, and compares
stdout byte for byte with ordinary projected generation. The frame and mode
diagnostics cover the existing inspiral before NQC. This configured check
exercises the PN adapter's call sequence and output; it does not independently
validate PN evolution, full vector-spin/orbital coupling, ringdown-frame
continuation, or waveform accuracy against numerical relativity. The existing
scalar/projected byte comparisons and reference, NQC, and IMR-phase bounds remain
separate requirements.

Claim evidence:
- Claim: The dedicated workflow executes the default projected PN-adapter sandbox and requires finite common-time frame/mode/strain output, increasing times, agreement between the sampled orbital axis and the quaternion's image of the z axis, quaternion norm, mode-power conservation, and unchanged ordinary IMR stdout. This is configured inspiral-adapter coverage, not a hosted result or independent PN-physics validation; scalar/projected byte controls and scientific matching bounds remain required.
- Role: CI behavior
- Deciding authority: [sebobv2-projected-attachment.yml](../../.github/workflows/sebobv2-projected-attachment.yml), `Check the PN-to-frame adapter and unchanged IMR output` and `Check projected references through NQC and merger-ringdown`
- Corroboration: [sebobv2.py](../../nrpy/examples/sebobv2.py), `generate_project` and `register_CFunction_main_c`, define the sandbox registration, pre-NQC call sequence, diagnostic columns, and ordinary IMR output; [sebobv2_projected_attachment_check.py](../../nrpy/examples/tests/sebobv2_projected_attachment_check.py), `main`, retains the scalar/projected comparisons and matching assertions.

Claim evidence:
- Claim: Both `codegen-ubuntu` and `codegen-mac` generate `sebobv1_jax`, run `pip install .` in the generated project, import `SEOBNRv5_aligned_spin_coefficients`, call it once without a JAX transformation such as `jax.jit`, with the Python-scalar inputs `(1.5, 0.3, -0.2, 0.02, 2.4627455127717882e-05, 50.0)`, and print the returned `Commondata`. The step fails only if generation, installation, import, or the call raises; it asserts no returned field or value and does not run the generated pytest, a float32 input, a traced function, or an accelerator.
- Role: CI behavior
- Deciding authority: [main.yml](../../.github/workflows/main.yml), jobs `codegen-ubuntu` and `codegen-mac`
- Corroboration: `none available`; no other configured file restates these job commands

Claim evidence:
- Claim: Each `sebob-consistency-test` helper invocation uses exactly ten deterministic input sets.
- Role: CI behavior
- Deciding authority: [`sebob_consistency_check.py`](../../nrpy/examples/tests/sebob_consistency_check.py), module `__main__` entry point, `num_sets`
- Corroboration: `none available`; the workflow invokes the helper but does not independently restate its input count

Claim evidence:
- Claim: The `sebobv2-consistency-test` helper invocation uses exactly ten deterministic input sets.
- Role: CI behavior
- Deciding authority: [`sebobv2_consistency_check.py`](../../nrpy/examples/tests/sebobv2_consistency_check.py), module `__main__` entry point, `num_sets`
- Corroboration: `none available`; the workflow invokes the helper but does not independently restate its input count

The `codegen-ubuntu` and `codegen-mac` rows' generate/build-scope cells state
that both jobs build all SEOBNRv5 approximant/calibration variants (each
approximant × {production, `-calibration_no_spin`, `-calibration_spin`,
`-nrpy_calibrated`}) alongside the other named default projects.

Claim evidence:
- Claim: `codegen-ubuntu` and `codegen-mac` each generate and build the default C/library projects, including all SEOBNRv5 approximant/calibration variants (each approximant × {production, `-calibration_no_spin`, `-calibration_spin`, `-nrpy_calibrated`}), with no generated executable, test, or numerical result run for any of them.
- Role: CI behavior
- Deciding authority: [main.yml](../../.github/workflows/main.yml), jobs `codegen-ubuntu`, `codegen-mac`

A successful named build can establish only named generation plus toolchain
compile/link compatibility. Generation completion or file existence is not a
semantic result; build does not prove runtime, and process completion does not
prove semantics. [Code Test Policy](code-test-policy.md) owns validation-layer
names, proof limits, the status-only gate, and the narrow examples exception.

Einstein Toolkit documents Cactus testsuites as regression comparisons, not
convergence or physics-correctness tests; see official
[Adding a test case](https://docs.einsteintoolkit.org/et-docs/Adding_a_test_case),
heading `A test case is...`. Therefore the ET job establishes configured
ETLegacy regression checks under its image, not broad numerical validation.

Official Charm++ [Quickstart](https://charm.readthedocs.io/en/v8.0.0/quickstart.html),
headings `Compiling the Example` and `Running the Example`, supports the
external `charmc`/`charmrun +pN` toolchain shape. NRPy's workflow alone decides
its pinned Charm++ path and exact tested projects. It does not runtime-test
restart, Psi4 output, elliptic residual-stop behavior, active load balancing,
TRAM, sections, priority, immediate, expedited, or zero-copy paths.

Waveform comparison helpers directly parse generated executable stdout and
compute their own amplitude-plus-phase regression metric. The Cactus testsuite
route instead delegates numerical comparison to its fixture and tolerance
configuration; the checked-in `WaveToyNRPy` test sets `RELTOL 1e-11`. NRPy's
workflow parses the testsuite summary and fails on a nonzero failure count.
Neither regression route proves physical accuracy beyond its stated fixtures or
inputs, and workflow configuration does not establish execution outcomes.
The Charm++ process-success cell is retained descriptive legacy, not precedent
for adding another generic status-only build or runtime cell.

The local `.github/full_nrpy_local_ci.sh` helper is separate from GitHub job
coverage. It installs dependencies, performs broad static analysis, invokes
its configured generators, and builds selected non-Carpet/non-superB C/library
projects. It generates superB and Carpet/CarpetX families without their
external-host builds; it omits other example families documented in the
helper's source. It then configures selected builds with `--cuda`, including
curvilinear and multicoordinate wave, standalone elliptic, black-hole,
hydro-without-hydro, and TOVola routes. TOVola has no
argument parser or CUDA branch, so its extra `--cuda` token is ignored and that
cell is an ordinary C build. The helper installs no CUDA toolkit, declares no
GPU runner, runs no generated executable, and checks no GPU result. Treat it as
a local command recipe requiring a prepared environment, not CI pass evidence.

Dendro's job runs one helper per formulation. The helper generates the W and chi
applications twice with separate caches and requires byte-identical
trees, then configures and builds each with `CPU_ARCH=x86-64-v3` against the
Dendrolib master and the toml11 release selected by the generated `CMakeLists.txt`. One
TwoPunctures solve is shared by all runs of each conformal-factor variant, and
each check made for both variants is reported as one W-and-chi result. Profile P
(maximum depth 13, FD6, eight steps, remesh, horizon, wave, and checkpoint
cadence 4) checks the solved ADM energy and angular momentum against the closed
forms for the conformal-factor rescaling, horizon irreducible masses against the
puncture ADM masses, equal-mass reflection symmetry of the horizons, vanishing
ADM momentum and in-plane angular momentum, vanishing odd-m wave modes and the
reflection relation C(l,-m) = (-1)^l conj C(l,m) over all 21 modes with l = 2-4
at two radii, point reflection of the checkpointed puncture centers at step 4
and their motion along the puncture momenta, byte-identical diagnostic outputs
in `dat/`, `bah/`, and `vtu/` after a stop at step 4 and restore, and agreement
of a 3-rank run, which writes a horizon checkpoint, with the diagnostics of the main runs
within a fixed relative and absolute tolerance, with equal unexcised node counts (horizon observables through the irreducible mass;
the finder's convergence residuals are not compared). The restore comparison
normalizes the GridInfo wall-time column and excludes the per-launch
`dgr__PARAM_DUMP__*.toml` files; it compares every other file under `dat/`, `bah/`, and `vtu/`.
Run A's constraint and ADM
rows and horizon observables at steps 0, 4, and 8 must also match a stored
reference, `nrpy/examples/tests/dendro_application_check_reference.py`, within a
fixed relative and absolute tolerance; because it covers the evolved state after
the remesh tests that `BSSN_REMESH_TEST_FREQ = 4` schedules at steps 4 and 8, including node counts (the only evidence that a remesh occurred), it is the job's regression check on
the evolution equations, gauge, and grid transfer. Profile O (maximum depth 10,
four steps) checks that the initial Hamiltonian-constraint norm falls by at
least half per order increase from FD4 to FD8 on one shared mesh, an ordering
check rather than a convergence test, plus a 1-rank repeat. The W and chi
variants must agree at step 0 in node count, `E`, `J_z`, and the Psi4 modes. Every evolution run the
helper checks (runs A, B, B restored, C, and the profile-O runs) must pass
one sanity check: finite output, constraint rows at the configured cadence, a
node ceiling, and no unread-parameter warning. Negative cases require exit
status 1-123 and a named diagnostic for a W/chi cross-restore, `--tpid` on more
than one rank, a TwoPunctures parameter mismatch, a missing TwoPunctures file,
an unsupported element order, an unsupported refinement mode, an excessive CFL
factor that blows up the evolution, a nonfinite `BSSN_CFL_FACTOR`,
`BSSN_SSL_SIGMA`, or `ETA_CONST`, an unwritable ADM file (a directory in its
place), `TPID_REPLACE_LAPSE_WITH_SQRT_CHI = false`, an integer given for a
real-valued parameter, and a lapse blow-up with constraint output off; a run
given an unread key must warn about it and still succeed, and a run with
`BSSN_RESTORE_SOLVER = 1` and no checkpoint metadata must warn that no
metadata was found, start from the initial data, and write its first
constraint row at step 0.

To run the helper, execute `python nrpy/examples/tests/dendro_application_check.py
--formulation bssn --work-dir DIR` from the repository root; `--formulation fccz4`
selects the other formulation. Both options
are required, and `DIR` must not exist; the helper removes it on exit.
`--launcher` defaults to `mpiexec --oversubscribe --bind-to none`, `--ranks` to 4
(at least 4, above the 3-rank comparison run), and `--build-jobs` to 4; the
1-, 3-, and 4-rank description above holds at the default `--ranks`. Run without
arguments, the helper runs only its doctests, which is the job's first Dendro
step. Configuring each generated project downloads Dendrolib and toml11, so the
run needs network access. `--update-reference` imports `black` and merges the
candidate into the stored reference file, so run the two formulations' update legs
one after the other. The helper always configures with `-DCPU_ARCH=x86-64-v3`, so
CI never configures the `native` default, and it creates `dat/`, `vtu/`, `cp/`,
and `bah/` in each run directory, so the solver's own directory creation is not
exercised. Both Dendro workflows set `OMP_NUM_THREADS: 1`. `main.yml` runs the
job on pushes and pull requests to `main` and on its twice-monthly schedule, and
the helper prints the resolved Dendrolib commit for each variant. The job installs
`liblapack-dev`, which is not among the packages whose versions the helper prints.

Claim evidence:
- Claim: The Dendro helper requires `--formulation` and a nonexistent `--work-dir`, defaults to `mpiexec --oversubscribe --bind-to none`, 4 ranks (at least 4), and 4 build jobs, runs only its doctests without arguments, needs network access, always configures with `-DCPU_ARCH=x86-64-v3`, pre-creates `dat/`, `vtu/`, `cp/`, and `bah/` in each run directory, merges `--update-reference` candidates through `black`, and prints the resolved Dendrolib commit per variant; both Dendro workflows set `OMP_NUM_THREADS: 1`, and `main.yml` runs on pushes and pull requests to `main` and on a twice-monthly schedule.
- Role: CI behavior
- Deciding authority: [dendro_application_check.py](../../nrpy/examples/tests/dendro_application_check.py), `main`, `Leg.run`, `Leg.generate_and_build`, `Leg.prepare`, `Leg.record_versions`; [main.yml](../../.github/workflows/main.yml), `on` and `dendro-validation`; [dendrolib-canary.yml](../../.github/workflows/dendrolib-canary.yml), `env`
- Corroboration: none available; the configuration shows the job shape, not any run outcome

The stored reference is a generated `trusted_dict` keyed by formulation and
conformal factor. It changes only through the helper's `--update-reference`
mode, which writes run A's values as a candidate instead of comparing; the
candidate is reviewed as a diff and then compared in a second run without the
flag. An intentional change to the evolution, gauge, remesh, or Dendrolib
that changes these numerical values requires regenerating the reference in
the same change, and the weekly run against Dendrolib master fails when an upstream
change alters these values beyond the tolerance. The constraint and ADM rows are
printed with up to ten significant digits; the horizon radii and circumferences
with ten, area and irreducible mass with sixteen, and time and centroid in fixed
point. The last printed digits can vary between math-library paths and rank
counts; a one-unit difference in the tenth digit lies within the tolerance for the
ten-digit columns, but the time and centroid columns, printed with three and six
decimals, have no such margin, so a rounding-boundary change in their last printed
digit exceeds it. The ADM linear-momentum components and the angular-momentum components J_x and J_y
vanish for this configuration, so their printed digits are round-off and the
absolute tolerance, not the stored value, bounds them. The check reports the
worst entry.

Claim evidence:
- Claim: the Dendro helper compares run A's constraint and ADM rows and horizon observables at steps 0, 4, and 8 with the stored `trusted_dict` reference within a fixed relative and absolute tolerance, so the weekly Dendrolib-master run fails when an upstream change alters those values beyond the tolerance; the reference changes only through `--update-reference`, which writes a candidate instead of comparing and refuses to write when any check failed or when `--dendrolib-ref` selects an explicit branch or tag.
- Role: CI behavior
- Deciding authority: [dendro_application_check.py](../../nrpy/examples/tests/dendro_application_check.py), `REFERENCE_STEPS`, `REFERENCE_RTOL`, `REFERENCE_ATOL`, `read_reference`, `Leg.check_reference`, `Leg.run`, `main`; [dendrolib-canary.yml](../../.github/workflows/dendrolib-canary.yml), `dendro-validation-dendrolib-master`
- Corroboration: [dendro_application_check_reference.py](../../nrpy/examples/tests/dendro_application_check_reference.py), `trusted_dict`; [Test Oracles And Safe Updates](test-oracles-and-safe-updates.md), `Two-Process Oracle Update`

A separate workflow, `dendrolib-canary.yml`, runs the same helper legs
weekly and on manual dispatch with `--dendrolib-ref master`. The helper then
shallow-clones that Dendrolib branch from the repository declared in the
generated `CMakeLists.txt`, configures both variants with
`FETCHCONTENT_SOURCE_DIR_DENDROLIB` pointing at the clone, and prints the
resolved commit. Pull requests and pushes also build against master through
the generated CMake project. The weekly run checks upstream changes even when
no NRPy change triggers the main workflow. An upstream change that breaks the
applications or moves their stored-reference values beyond tolerance can fail
either workflow. Results are evidence only for the resolved revision; reference
changes require the same review and independent comparison as before.

Claim evidence:
- Claim: `dendrolib-canary.yml` runs the Dendro helper legs weekly and on manual dispatch against the head of Dendrolib's master branch, printing the resolved commit, while `dendro-validation` in `main.yml` also uses master through the generated CMake project; a pass or failure is evidence only for the printed Dendrolib commit, and the configuration does not establish any run outcome.
- Role: CI behavior
- Deciding authority: [dendrolib-canary.yml](../../.github/workflows/dendrolib-canary.yml), `on`, `dendro-validation-dendrolib-master`; [dendro_application_check.py](../../nrpy/examples/tests/dendro_application_check.py), `Leg.generate_and_build`, `--dendrolib-ref`
- Corroboration: [main.yml](../../.github/workflows/main.yml), `dendro-validation`; [CMakeLists.py](../../nrpy/infrastructures/Dendro/CMakeLists.py), the emitted Dendrolib `FetchContent_Declare`

The helper's profile limits, among them Kreiss-Oliger dissipation enabled,
`--fd-order 6`, no Yo et al. option, and the packaged q1 file never read, are
stated in [Production Validation And Deferred
Checks](../infrastructures/dendro/production-validation-and-deferred-checks.md).
The apt packages, compilers, and `requirements.txt` packages are not pinned; the helper
prints their resolved versions, and a pass is evidence only for those versions.
Every subprocess has an argument vector, a timeout, and a bounded log tail on
failure, and the work directory is removed unconditionally.

Claim evidence:
- Claim: the `dendro-validation` job generates, builds, runs, and checks both complete, standalone Dendro applications in W and chi variants through `dendro_application_check.py`, with the checks and rejections listed in this section.
- Role: CI behavior
- Deciding authority: [main.yml](../../.github/workflows/main.yml), `dendro-validation`; [dendro_application_check.py](../../nrpy/examples/tests/dendro_application_check.py), `Leg.run`, `Leg.run_variant`, `Leg.check_run_a`, `Leg.check_reference`, `Leg.compare_runs`, `Leg.run_negatives`
- Corroboration: [dendro_bssn.py](../../nrpy/examples/dendro_bssn.py) and [dendro_fccz4.py](../../nrpy/examples/dendro_fccz4.py), current command-line interface; [CMakeLists.py](../../nrpy/infrastructures/Dendro/CMakeLists.py), Dendrolib master and the selected toml11 release

Claim evidence:
- Claim: the helper's pass results cover only its CI profiles, eight-step or shorter evolutions, and Kreiss-Oliger-enabled generation; they are not evidence for long-time, merger, production-resolution, or Dendro generation with `enable_KreissOliger_dissipation = False`, with `--fd-order` 4 or 8, or with `--ybs-gamma` or `--ybs-momentum`, or for the packaged q1 parameter file and the printed run commands.
- Role: CI behavior
- Deciding authority: [dendro_application_check.py](../../nrpy/examples/tests/dendro_application_check.py), `PROFILE_P`, `PROFILE_O`, `COMMON_OVERRIDES`, `Leg.generate_and_build`
- Corroboration: [Production Validation And Deferred Checks](../infrastructures/dendro/production-validation-and-deferred-checks.md), `Detail`

Explicitly unsupported or unverified by these configurations: CarpetX build or
runtime; JAX generated basic test, returned-value checks, float32 inputs, or accelerator runtime;
any CUDA executable/GPU result; Dendro general boundaries, local time stepping,
GPU execution, threaded kernels, three-rank horizon-checkpoint contents and
restore, generation and build with `enable_KreissOliger_dissipation = False`,
`--fd-order` 4 or 8, or either Yo et al. option, or the packaged q1 parameter file
and the printed run commands;
Dendro builds under AddressSanitizer or UndefinedBehaviorSanitizer, generated
C++ self-tests under CTest, faults injected into the generated C++ at run time
(invalid block offsets, halos, element orders, nonfinite values, and null or
out-of-range block, field, and projection arguments), or builds against a
pinned Dendro-GR commit; long-time, merger, or
production-resolution Dendro evolution; geodesic/raytracing projects; GRoovy;
active MANGA build; Kasner; and scientific correctness beyond the stated
regression, property, and waveform assertions.

Claim evidence:
- Claim: the `dendro-validation` job builds each generated Dendro application with the generated CMake project against Dendrolib `master` and runs the helper's checks, including the invalid-input and output-failure cases of `Leg.run_negatives`; it runs no AddressSanitizer or UndefinedBehaviorSanitizer build, no generated C++ self-test under CTest, no fault injected into the generated C++ at run time, and no build against a pinned Dendro-GR commit, so a pass is not evidence for any of these.
- Role: CI behavior
- Deciding authority: [main.yml](../../.github/workflows/main.yml), `dendro-validation`; [dendro_application_check.py](../../nrpy/examples/tests/dendro_application_check.py), `Leg.generate_and_build`, `Leg.run_negatives`
- Corroboration: [CMakeLists.py](../../nrpy/infrastructures/Dendro/CMakeLists.py), `output_CFunctions_function_prototypes_and_construct_CMakeLists`, Dendrolib `GIT_TAG "master"` and no test targets

These jobs intentionally create generated `project/` outputs. Treat those as CI
products, not committed documentation or hand-authored source, unless a selected
generated file has been deliberately registered as frozen evidence.

The helper's fixed output frequencies and its restart and rank comparison rules
are stated in [Production Validation And Deferred
Checks](../infrastructures/dendro/production-validation-and-deferred-checks.md).

## Sources

- [../../.github/workflows/main.yml](../../.github/workflows/main.yml) - `codegen-ubuntu`; [.github/full_nrpy_local_ci.sh](../../.github/full_nrpy_local_ci.sh) - `example_scripts`, `cuda_example_scripts`
- [../../.github/workflows/main.yml](../../.github/workflows/main.yml) - `codegen-mac`
- [../../.github/workflows/main.yml](../../.github/workflows/main.yml) - `einsteintoolkit-validation`; official Einstein Toolkit [Adding a test case](https://docs.einsteintoolkit.org/et-docs/Adding_a_test_case) - `A test case is...`
- [../../.github/workflows/main.yml](../../.github/workflows/main.yml) - `dendro-validation`
- [dendro_application_check.py](../../nrpy/examples/tests/dendro_application_check.py) - `Leg.run`, profiles, checks, and negative cases
- [dendro_application_check_reference.py](../../nrpy/examples/tests/dendro_application_check_reference.py) - stored run-A reference values
- [solver_context.py](../../nrpy/infrastructures/Dendro/solver_context.py) - `Ctx::diagnostic_output`, `Ctx::adm_output` output precision
- [diagnostics_file_output.py](../../nrpy/infrastructures/BHaH/BHaHAHA/diagnostics_file_output.py) - horizon diagnostics column formats
- [dendrolib-canary.yml](../../.github/workflows/dendrolib-canary.yml) - weekly `dendro-validation-dendrolib-master`
- [dendro_bssn.py](../../nrpy/examples/dendro_bssn.py) - current BSSN generation interface
- [dendro_fccz4.py](../../nrpy/examples/dendro_fccz4.py) - current fCCZ4 generation interface
- [CMakeLists.py](../../nrpy/infrastructures/Dendro/CMakeLists.py) - current generated source and target emission
- [test.ccl](../../nrpy/examples/et_WaveToyfiles/test/test.ccl) - `TEST WaveToyNRPy_test`, `RELTOL 1e-11`
- [../../.github/workflows/main.yml](../../.github/workflows/main.yml) - `charmpp-validation`; official Charm++ [Quickstart](https://charm.readthedocs.io/en/v8.0.0/quickstart.html) - `Compiling the Example`, `Running the Example`
- [../../.github/workflows/main.yml](../../.github/workflows/main.yml) - `sebob-consistency-test`
- [../../.github/workflows/main.yml](../../.github/workflows/main.yml) - `sebobv2-consistency-test`
- [sebobv2-projected-attachment.yml](../../.github/workflows/sebobv2-projected-attachment.yml) - `on`, `projected-reference-and-matching`, `Analyze the modified Python modules`, `Apply the canonical Hessian normalization to comparison sources`, generation/build steps, projected checker invocation, `Check generated prescribed frames, signed modes, and polarizations`, `Check the generated PN mean-axis sampler and raw control`, `Check the PN-to-frame adapter and unchanged IMR output`
- [single_file_static_analysis.sh](../../.github/single_file_static_analysis.sh) - `run_test_step` and target-file execution
- [SEOBNRv5_aligned_spin_Hamiltonian.py](../../nrpy/equations/seobnr/SEOBNRv5_aligned_spin_Hamiltonian.py) - `SEOBNRv5_aligned_spin_Hamiltonian_quantities.__init__`, Hessian doctests and `__main__`
- [SEOBNRv5_quasi_precessing_spin_Hamiltonian.py](../../nrpy/equations/seobnr/SEOBNRv5_quasi_precessing_spin_Hamiltonian.py) - `SEOBNRv5_quasi_precessing_spin_Hamiltonian_quantities.__init__`, Hessian and `AinplaneSS_avg` doctests and `__main__`
- [SEOBNRv5_spin_evolution_equations.py](../../nrpy/equations/seobnr/SEOBNRv5_spin_evolution_equations.py) - `SEOBNRv5_spin_evolution_equations.__init__`, exact identities, proper-rotation doctests, and `__main__`
- [sebobv2_projected_attachment_check.py](../../nrpy/examples/tests/sebobv2_projected_attachment_check.py) - `__main__`, `main`, `CASE_DATA`, `REFERENCE_SOURCE`, `read_waveform`, `check_handoff`, `check_matching`, `check_phase_overlap`, `compile_pn_tripwire`, `run_checked`
- [seobnr_precessing_frame_check.py](../../nrpy/examples/tests/seobnr_precessing_frame_check.py) - `MODE_SELECTIONS`, `generate`, `DRIVER_BODY`, `DRIVER_HELPERS`, `Product.compare`, `lie_rotation`, `stf_reference`, `check_points`, `check_histories`, `check_seed_history`, `check_storage`, `main`, `__main__`
- [seobnr_spin_sampling_check.py](../../nrpy/examples/tests/seobnr_spin_sampling_check.py) - `CASES`, `PROFILES`, `generate`, `HEADER`, `DRIVER`, `point_metrics`, `measure_output`, `bounds`, `refinement_metrics`, `check_rejection`, `main`, and `__main__`
- [SEOBNRv5_quasi_precessing_spin_dynamics.py](../../nrpy/infrastructures/BHaH/seobnr/dynamics/SEOBNRv5_quasi_precessing_spin_dynamics.py) - `register_CFunction_SEOBNRv5_quasi_precessing_spin_dynamics`, central selection, retained values/slopes, and cleanup
- [SEOBNRv5_quasi_precessing_spin_sample.py](../../nrpy/infrastructures/BHaH/seobnr/dynamics/SEOBNRv5_quasi_precessing_spin_sample.py) - `register_CFunction_SEOBNRv5_quasi_precessing_spin_sample`, raw and mean sampling and domain rejection
- [SEOBNRv5_coprecessing_angles.py](../../nrpy/infrastructures/BHaH/seobnr/SEOBNRv5_coprecessing_angles.py) - `register_CFunction_SEOBNRv5_coprecessing_frame`, `register_CFunction_SEOBNRv5_coprecessing_angles`
- [SEOBNRv5_coprecessing_rotations.py](../../nrpy/infrastructures/BHaH/seobnr/SEOBNRv5_coprecessing_rotations.py) - `register_CFunction_SEOBNRv5_J_frame`, `register_CFunction_SEOBNRv5_coprecessing_rotations`
- [sebobv2.py](../../nrpy/examples/sebobv2.py) - `generate_project`, `register_CFunction_main_c`
- [../../README.md](../../README.md) - `## Project Families and Example Generators`
- [../../README.md](../../README.md) - `## What Gets Generated?`
- [../../nrpy/examples/tests/sebob_consistency_check.py](../../nrpy/examples/tests/sebob_consistency_check.py) - `calculate_rmse`
- [../../nrpy/examples/tests/sebob_consistency_check.py](../../nrpy/examples/tests/sebob_consistency_check.py) - `process_input_set`
- [../../nrpy/examples/tests/sebob_consistency_check.py](../../nrpy/examples/tests/sebob_consistency_check.py) - module `__main__` entry point, `num_sets`
- [../../nrpy/examples/tests/sebobv2_consistency_check.py](../../nrpy/examples/tests/sebobv2_consistency_check.py) - `calculate_rmse`
- [../../nrpy/examples/tests/sebobv2_consistency_check.py](../../nrpy/examples/tests/sebobv2_consistency_check.py) - `process_input_set`
- [../../nrpy/examples/tests/sebobv2_consistency_check.py](../../nrpy/examples/tests/sebobv2_consistency_check.py) - module `__main__` entry point, `num_sets`

## See Also

- Parent: [Validation](index.md)
- Depends on: [Code Test Policy](code-test-policy.md)
- Contrasts with: [Static Analysis](static-analysis.md)
- See also: [Aligned-Spin Hamiltonian](../equations/seobnr/aligned-spin-hamiltonian.md)
- See also: [Precessing Dynamics](../equations/seobnr/precessing-dynamics.md)
- See also: [Precessing Rotations And Ringdown](../equations/seobnr/precessing-rotations-and-ringdown.md)
- See also: [SEOBNR BOB Generated Library](../infrastructures/bhah/seobnr-bob-generated-library.md)
- Example: [Waveform JAX PN Generators](../examples/waveform-jax-pn-generators.md)
- See also: [Glossary](../glossary.md)
- See also: [Workflows](../workflows.md)
