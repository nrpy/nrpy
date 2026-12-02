# Waveform JAX PN Generators

> Map SEOBNR/SEBOB waveform, JAX, and PN momentum example generators to generated project names, dependency classes, and example-owned consistency checks. · Status: confirmed
> Up: [Examples](index.md)

## Summary

This example leaf covers related generator families. The
`seobnrv5_aligned_spin_inspiral` route creates GSL-backed BHaH C waveform
projects whose project name is selected from the SEOBNRv5 approximant flag and
optional calibration suffix. `sebobv2` creates one GSL-backed BHaH C waveform
project named `sebobv2`. `sebobv1_jax` creates a Python/JAX project named
`sebobv1_jax`, but the current source-backed surface only initializes
SEOBNRv5 aligned-spin coefficients. `nrpypn_quasicircular_momenta` creates a
BHaH C utility project named `nrpypn_quasicircular_momenta` for 3.5PN
quasicircular binary-black-hole momenta.

The SEOB/SEBOB consistency scripts are example-owned validation helpers. They
build trusted and current generated executable directories, run matching
waveform outputs, compute amplitude-plus-phase RMSE-style differences, and
require the current-vs-trusted median error to stay within a perturbation-based
roundoff baseline. For calibration-mode SEOBNRv5 approximants, the
SEOBNRv5-family script additionally requires the trusted and current
executables to succeed or fail consistently on each input; any asymmetry
(one succeeds, the other crashes) fails the run independently of the median
check.

## Detail

`nrpy.examples.seobnrv5_aligned_spin_inspiral` is the flag-driven SEOBNRv5
aligned-spin generator. If no approximant flag is supplied, it defaults to
`-seobnrv5_bob`. Normal use chooses one approximant flag, then optionally adds
one of three mutually exclusive calibration/selector flags:
`-calibration_no_spin`, `-calibration_spin`, or `-nrpy_calibrated`
(`-nrpy_calibrated` selects the NRPy-calibrated `a6`/`Delta_t_NS` fit in
production mode and cannot be combined with either calibration flag):

| Flag family | Generated project name | NQC choice | Merger-ringdown choice | Dependency class |
| --- | --- | --- | --- | --- |
| `-seobnrv5_bob` or no approximant flag | `seobnrv5_bob` | BOB-informed NQC | BOB-informed merger-ringdown | BHaH C project with GSL |
| `-seobnrv5_nrnqc_bob` | `seobnrv5_nrnqc_bob` | native numerical-relativity NQC | BOB-informed merger-ringdown | BHaH C project with GSL |
| `-seobnrv5_nrpy` | `seobnrv5_nrpy` | native numerical-relativity NQC | native SEOBNRv5 merger-ringdown | BHaH C project with GSL |

Claim evidence:
- Claim: `nrpy.examples.seobnrv5_aligned_spin_inspiral` defaults to `-seobnrv5_bob` when no approximant flag is supplied, then optionally accepts one of three mutually exclusive calibration/selector flags (`-calibration_no_spin`, `-calibration_spin`, `-nrpy_calibrated`), where `-nrpy_calibrated` selects the NRPy-calibrated `a6`/`Delta_t_NS` fit in production mode and cannot be combined with either calibration flag; the three approximant flags map to generated project names `seobnrv5_bob`, `seobnrv5_nrnqc_bob`, and `seobnrv5_nrpy` with the NQC/merger-ringdown/dependency-class combinations in the adjacent table.
- Role: descriptive behavior
- Deciding authority: [seobnrv5_aligned_spin_inspiral.py](../../nrpy/examples/seobnrv5_aligned_spin_inspiral.py), `argparse` flag block and the `project_name` base-name assignment in the module `__main__` body
- Corroboration: none available; no registered test exercises this generator's flag parsing or table-mapped output

Project-name expansion is string-based. The script starts from the approximant
base name, then appends `_calibration_no_spin` for `-calibration_no_spin`,
`_calibration_spin` for `-calibration_spin`, or `_nrpy_calibrated` for
`-nrpy_calibrated`. It rejects combining the two calibration flags, and
rejects combining `-nrpy_calibrated` with either calibration flag. Thus
`-seobnrv5_bob -calibration_no_spin` writes
`project/seobnrv5_bob_calibration_no_spin/`, `-seobnrv5_nrpy -calibration_spin`
writes `project/seobnrv5_nrpy_calibration_spin/`, and
`-seobnrv5_bob -nrpy_calibrated` writes
`project/seobnrv5_bob_nrpy_calibrated/`. These flags also flow into SEOBNRv5
aligned-spin coefficient registration, so they are not only naming suffixes.

Claim evidence:
- Claim: Project-name expansion is string-based: the generator starts from the approximant base name, then appends `_calibration_no_spin`, `_calibration_spin`, or `_nrpy_calibrated`; it rejects combining the two calibration flags and rejects combining `-nrpy_calibrated` with either calibration flag, so `-seobnrv5_bob -calibration_no_spin` writes `project/seobnrv5_bob_calibration_no_spin/`, `-seobnrv5_nrpy -calibration_spin` writes `project/seobnrv5_nrpy_calibration_spin/`, and `-seobnrv5_bob -nrpy_calibrated` writes `project/seobnrv5_bob_nrpy_calibrated/`.
- Role: descriptive behavior
- Deciding authority: [seobnrv5_aligned_spin_inspiral.py](../../nrpy/examples/seobnrv5_aligned_spin_inspiral.py), `project_name` string-assignment block and the `calibration_no_spin`/`calibration_spin`/`nrpy_calibrated` `ValueError` guards
- Corroboration: none available; no registered test exercises this generator's project-name string construction

The SEOBNRv5 waveform projects are GSL-backed C projects. The generator sets
`Infrastructure` to `BHaH`, registers C functions for commondata I/O,
root-finding, initial conditions, ODE integration, spline/interpolation-backed
waveform processing, NQC corrections, merger-ringdown, and IMR assembly, then
emits GSL headers and a Makefile using `gsl-config --cflags` and
`gsl-config --libs`. Its command-line/parfile inputs are `mass_ratio`, `chi1`,
`chi2`, `initial_omega`, `total_mass`, and `dt`.

`nrpy.examples.sebobv2` is a separate BHaH C waveform generator with fixed
`project_name = "sebobv2"` and GSL dependencies. Its CLI calls
`generate_project` from `__main__`; importing the module does not generate a
project. `--waveform-configuration aligned` is the default, and
`--waveform-configuration projected-attachment` selects vector spins and a
separate PN spin evolution for attachment. Both write `project/sebobv2/`.
Generator help, invalid choices, and an invalid combination of
`--projected-attachment-diagnostics` with `aligned` terminate before the
generated project directory is removed. `generate_project` also validates its
configuration and diagnostics arguments before that removal.

Claim evidence:
- Claim: The SEBOBv2 CLI calls `generate_project` only from `__main__`, selects `aligned` by default or `projected-attachment`, and handles help, invalid choices, and incompatible reference diagnostics before removing `project/sebobv2/`; importing the module does not generate the project.
- Role: descriptive behavior
- Deciding authority: [sebobv2.py](../../nrpy/examples/sebobv2.py), `generate_project` (including its invalid-argument doctests) and `__main__` argument parsing
- Corroboration: none available; the generated-executable checker does not exercise Python import, CLI help, or pre-generation directory handling.

The aligned executable accepts `mass_ratio`, `chi1`, `chi2`, `initial_omega`,
`total_mass`, and `dt` in its parfile or as positional overrides in that order.
Aligned generation omits PN spin evolution, vector-spin inputs, and rotations.
The projected executable accepts the same mass, frequency, and timestep inputs
with `chi1_x`, `chi1_y`, `chi1_z`, `chi2_x`, `chi2_y`, and `chi2_z` in its
parfile. Its generated `main` derives internal `chi1` and `chi2` from the
z-components before coefficient initialization. It accepts no positional
overrides and rejects scalar `chi1`/`chi2` parfile entries. Both configurations
select `enable_strict_parfile=True`: unknown fields, including the removed
runtime input `use_projected_attachment`, cause an error before waveform
output. The scalar and vector input lists belong to different generated
executables; a parfile cannot switch the waveform configuration.

Claim evidence:
- Claim: Aligned SEBOBv2 uses the scalar input list above without PN spin evolution or rotations; projected attachment uses vector-spin parfile inputs, derives the initial scalar projections from z, and rejects positional overrides and scalar-spin fields. Both reject unknown parfile fields, including `use_projected_attachment`, before waveform output.
- Role: descriptive behavior
- Deciding authority: [sebobv2.py](../../nrpy/examples/sebobv2.py), `generate_project` and `register_CFunction_main_c`; [SEOBNRv5_quasi_precessing_spin_coefficients.py](../../nrpy/infrastructures/BHaH/seobnr/SEOBNRv5_quasi_precessing_spin_coefficients.py), `register_CFunction_SEOBNRv5_quasi_precessing_spin_coefficients`; [cmdline_input_and_parfiles.py](../../nrpy/infrastructures/BHaH/cmdline_input_and_parfiles.py), `register_CFunction_cmdline_input_and_parfile_parser` and `_generate_c_body`
- Corroboration: [sebobv2_projected_attachment_check.py](../../nrpy/examples/tests/sebobv2_projected_attachment_check.py), `main` checks the selected CLI and parfile rejections with empty stdout, and `compile_pn_tripwire` checks aligned execution for PN calls; registration and rotation omission are established by the generator source.

Both configurations store the positive-m inspiral modes listed by
`INSPIRAL_MODES`: `(2,2)`, `(2,1)`, `(3,3)`, `(3,2)`, `(4,4)`, `(4,3)`, and
`(5,5)`.
`OUTPUT_MODES = ((2, 2),)` identifies the completed IMR output: geometric
`time/M` relative to `t_attach`, `Re(h22)`, and `Im(h22)` on stdout. The mode is
unrotated; higher-mode ringdown is incomplete. The inspiral-only rotation
sandbox remains controlled by the development flag `validate_sandbox_flag`,
requires projected attachment, and leaves the IMR stdout calculation unchanged.

Claim evidence:
- Claim: Both SEBOBv2 configurations store the listed positive-m inspiral modes but output only unrotated `(2,2)` IMR strain with attachment-relative geometric time; the development-only rotation sandbox requires projected attachment and does not replace this output.
- Role: descriptive behavior
- Deciding authority: [sebobv2.py](../../nrpy/examples/sebobv2.py), `INSPIRAL_MODES`, `OUTPUT_MODES`, `validate_sandbox_flag`, `generate_project`, and `register_CFunction_main_c`
- Corroboration: [SEBOBv2_IMR_waveform.py](../../nrpy/infrastructures/BHaH/seobnr/SEBOBv2_IMR_waveform.py), `register_CFunction_SEBOBv2_IMR_waveform` fills attachment-relative time and `STRAIN22`; [sebobv2_projected_attachment_check.py](../../nrpy/examples/tests/sebobv2_projected_attachment_check.py), `read_waveform` and `main` check the output columns and time origin; [sebobv2-projected-attachment.yml](../../.github/workflows/sebobv2-projected-attachment.yml), `Check the PN-to-frame adapter and unchanged IMR output` compares sandbox-enabled and ordinary projected stdout byte for byte.

The sandbox registers the shared J basis, the public time-based frame
constructor, the PN adapter, and the mode/observer functions. It packs
`waveform_low` and `waveform_fine` into sample-major co-precessing inputs before
NQC. The adapter supplies `quat_JP` for all `nsteps_low + nsteps_fine` times;
the quaternion rotation computes every signed inertial coefficient for
`l=2..5`, and `SEOBNRv5_observer_strain` projects those same coefficients to
`h_plus - i*h_cross`. Euler angles are diagnostic only. See [Precessing
Rotations And Ringdown](../equations/seobnr/precessing-rotations-and-ringdown.md)
for mode ordering, symmetry, gauge, and polarization conventions, and [SEOBNR
BOB Generated Library](../infrastructures/bhah/seobnr-bob-generated-library.md#prescribed-frames-and-mode-rotation)
for the generated C interfaces and input assumptions.

With both `validate_sandbox_flag` and `enable_sandbox_diagnostics_flag` enabled,
`validation_waveform.txt` records the common inspiral time, diagnostic
`alpha_JP`, `beta_JP`, `gamma_JP`, scalar-first quaternion, real/imaginary
co-precessing inputs, complete signed inertial modes, and plus/cross strain.
Its header specifies the input and output mode orders, observer angles, and J
direction. These are development flags, not CLI options. The calculation uses
the existing projected-PN inspiral; it adds neither full vector-spin/orbital
coupling nor merger-ringdown frame continuation, and it supplies no physical
model for a co-precessing `m=0` or memory waveform.

Claim evidence:
- Claim: The SEBOBv2 development sandbox uses all low- and fine-inspiral times before NQC, rotates via `quat_JP` into complete signed inertial modes, and projects the same modes to observer strain. Optional `validation_waveform.txt` contains those common-time quantities and diagnostic Euler angles; full vector-spin/orbital coupling, ringdown-frame continuation, and physical memory modes are not implemented.
- Role: descriptive behavior
- Deciding authority: [sebobv2.py](../../nrpy/examples/sebobv2.py), `generate_project`, `register_CFunction_main_c`, `validate_sandbox_flag`, and `enable_sandbox_diagnostics_flag`; [SEOBNRv5_coprecessing_angles.py](../../nrpy/infrastructures/BHaH/seobnr/SEOBNRv5_coprecessing_angles.py), `register_CFunction_SEOBNRv5_coprecessing_angles`
- Corroboration: [sebobv2-projected-attachment.yml](../../.github/workflows/sebobv2-projected-attachment.yml), `Check the PN-to-frame adapter and unchanged IMR output` checks finite diagnostic rows, increasing times, quaternion norm, mode-power conservation, and unchanged IMR stdout for the default projected input. These are configured numerical checks, not independent PN-physics validation or a hosted result.

`nrpy/examples/tests/seobnr_precessing_frame_check.py` generates a separate C
test executable through the public frame, rotation, and observer registrars.
Without arguments it runs only inexpensive metric doctests. Explicit `--run`
checks prescribed frames and independent mode/strain references; adding
`--sanitizers` also builds with AddressSanitizer and UndefinedBehaviorSanitizer.
[Generated Project CI](../validation/generated-project-ci.md) owns the command,
mode variants, analytic histories, storage tests, and dedicated workflow route.

Claim evidence:
- Claim: `seobnr_precessing_frame_check.py` runs only metric doctests without arguments; `--run` explicitly generates, compiles, and checks prescribed-frame C calculations, and `--sanitizers` adds ASan/UBSan builds. It does not evolve or validate PN physics.
- Role: descriptive behavior
- Deciding authority: [seobnr_precessing_frame_check.py](../../nrpy/examples/tests/seobnr_precessing_frame_check.py), `generate`, `main`, and `__main__`
- Corroboration: [sebobv2-projected-attachment.yml](../../.github/workflows/sebobv2-projected-attachment.yml), `Check generated prescribed frames, signed modes, and polarizations` invokes `--run --sanitizers` explicitly.

`nrpy.examples.sebobv1_jax` is not a GSL-backed waveform executable. It sets
`Infrastructure` to `JAX`, writes `project/sebobv1_jax/`, registers Commondata
metadata, registers the `SEOBNRv5_aligned_spin_coefficients` Python/JAX
function, runs parallel codegen, and emits a generated Python package. Its own
user-facing text says the current project initializes SEOBNRv5 aligned-spin
coefficients. Class generation, the full SEBOBv1 JAX port, waveform-generation
tests, documentation, mismatch/calibration utilities, and possible SEBOBv2
JAX work are roadmap items in the example source, not completed workflow
features. Existing JAX infrastructure pages own the generated-package lifecycle
and the narrower Commondata/PyFunction details.

The generator supplies 14 Commondata names, dtypes, defaults, and
descriptions, and batch registration rejects lists of unequal length, so
generated `Commondata.py` includes the `a_f` field that the emitted coefficient
function passes to `Commondata(...)`. GitHub codegen generates and installs
the package, imports the coefficient function, and calls it once with
Python-scalar inputs; it does not run the generated basic test or check any
returned value, JAX accelerator, or numerical result.

Claim evidence:
- Claim: Both `codegen-ubuntu` and `codegen-mac` generate `sebobv1_jax`, run `pip install .` in the generated project, import `SEOBNRv5_aligned_spin_coefficients`, call it once without a JAX transformation such as `jax.jit`, with the Python-scalar inputs `(1.5, 0.3, -0.2, 0.02, 2.4627455127717882e-05, 50.0)`, and print the returned `Commondata`. The step fails only if generation, installation, import, or the call raises; it asserts no returned field or value and does not run the generated pytest, a float32 input, a traced function, or an accelerator.
- Role: CI behavior
- Deciding authority: [main.yml](../../.github/workflows/main.yml), jobs `codegen-ubuntu` and `codegen-mac`
- Corroboration: `none available`; no other configured file restates these job commands

The generated metadata declares `jax`, `jaxlib>=0.4.0`, and
`numpy>=1.21.0`; official JAX [Installation](https://docs.jax.dev/en/latest/installation.html)
under `Supported platforms` remains authority for current platform-specific JAX
installation, not NRPy's workflow.

`nrpy.examples.nrpypn_quasicircular_momenta` is the PN momentum utility
generator. It writes `project/nrpypn_quasicircular_momenta/`, sets
`Infrastructure` to `BHaH`, registers
`NRPyPN_quasicircular_momenta`, emits a default parfile and parser, then calls
the generated C function from `main`. Its command-line/parfile inputs are
`initial_sep`, `mass_ratio`, `bbhxy_BH_M_chix`, `bbhxy_BH_M_chiy`,
`bbhxy_BH_M_chiz`, `bbhxy_BH_m_chix`, `bbhxy_BH_m_chiy`, and
`bbhxy_BH_m_chiz`. Unlike the SEOBNR/SEBOB waveform examples above, this
source does not add GSL headers, GSL flags, or GSL libraries.

`nrpy.examples.tests.sebob_consistency_check` and
`nrpy.examples.tests.sebobv2_consistency_check` compare generated waveform
executables at workflow level. Each script takes `--trusted-exec` and
`--current-exec` as directories; the executable and parfile are expected to be
named after the directory basename. The SEOBNRv5-family script also checks
that trusted and current approximant directory names match, and it forces zero
spins for `no_spin` calibration approximants. Both scripts rebuild trusted and
current projects with `make clean` and `make`, run ten deterministic input
sets, form complex `h22` from stdout columns, unwrap phase, interpolate both
waveforms over the shared time interval, and compute normalized RMSE-style
amplitude and phase errors. A run passes only when the median current-vs-trusted
error is no larger than the median trusted-vs-perturbed baseline error.

For calibration-mode approximants (`_calibration_no_spin`/`_calibration_spin`
in the directory name), the SEOBNRv5-family script treats each input set's
trusted/current executable run as its own success/failure outcome instead of
letting a crash propagate: an input set where both executables succeed or
both fail contributes no regression signal (a consistent failure is excluded
from the median rather than aborting the script), but an input set where one
succeeds and the other crashes is reported as a regression and fails the run
regardless of the median comparison. This accounts for calibration-mode
approximants depending on externally supplied calibration coefficients that
this harness runs with placeholder parfile defaults. `sebobv2_consistency_check`
has no calibration-mode variants and is unaffected by this behavior.

Claim evidence:
- Claim: For calibration-mode approximants (`_calibration_no_spin`/`_calibration_spin` in the directory name), the SEOBNRv5-family consistency script treats each input set's trusted/current executable run as its own success/failure outcome instead of letting a crash propagate: an input set where both executables succeed or both fail contributes no regression signal (excluded from the median rather than aborting the script), but an input set where one succeeds and the other crashes is reported as a regression and fails the run regardless of the median comparison; `sebobv2_consistency_check` has no calibration-mode variants and is unaffected.
- Role: descriptive behavior
- Deciding authority: [sebob_consistency_check.py](../../nrpy/examples/tests/sebob_consistency_check.py), `process_input_set`, `__main__` (asymmetric-failure and consistent-failure branches)
- Corroboration: none available; reproducing this branch requires built trusted/current SEOBNRv5 calibration-mode executables not rebuilt in this pass

These consistency scripts document the example workflow, not a new validation
subsystem. The broader CI page is context for where generated projects are
built and compared; this page stays scoped to what the example generators and
their local helper scripts do. Workflow YAML configures every SEOBNRv5
approximant in its production, `-calibration_no_spin`, and `-calibration_spin`
variants, plus `sebobv2`, for trusted/current builds and executable comparisons;
the `-nrpy_calibrated` variants are built only. This is real run/result-check coverage for those stated
inputs, but no claim about latest CI success or general waveform accuracy.

## Sources

- [seobnrv5_aligned_spin_inspiral.py](../../nrpy/examples/seobnrv5_aligned_spin_inspiral.py) - `argparse` flags, `project_name`, `register_CFunction_main_c`, `register_CFunction_cmdline_input_and_parfile_parser`, `output_CFunctions_function_prototypes_and_construct_Makefile`
- [sebobv2.py](../../nrpy/examples/sebobv2.py) - `generate_project`, `__main__`, `register_CFunction_main_c`, `INSPIRAL_MODES`, `OUTPUT_MODES`, and development flags
- [SEOBNRv5_quasi_precessing_spin_coefficients.py](../../nrpy/infrastructures/BHaH/seobnr/SEOBNRv5_quasi_precessing_spin_coefficients.py) - `register_CFunction_SEOBNRv5_quasi_precessing_spin_coefficients`
- [cmdline_input_and_parfiles.py](../../nrpy/infrastructures/BHaH/cmdline_input_and_parfiles.py) - `register_CFunction_cmdline_input_and_parfile_parser`, `_generate_c_body`
- [SEBOBv2_IMR_waveform.py](../../nrpy/infrastructures/BHaH/seobnr/SEBOBv2_IMR_waveform.py) - `register_CFunction_SEBOBv2_IMR_waveform`
- [sebobv2_projected_attachment_check.py](../../nrpy/examples/tests/sebobv2_projected_attachment_check.py) - `main`, `read_waveform`, `compile_pn_tripwire`
- [SEOBNRv5_coprecessing_angles.py](../../nrpy/infrastructures/BHaH/seobnr/SEOBNRv5_coprecessing_angles.py) - `register_CFunction_SEOBNRv5_coprecessing_frame`, `register_CFunction_SEOBNRv5_coprecessing_angles`
- [SEOBNRv5_coprecessing_rotations.py](../../nrpy/infrastructures/BHaH/seobnr/SEOBNRv5_coprecessing_rotations.py) - `register_CFunction_SEOBNRv5_J_frame`, `register_CFunction_SEOBNRv5_coprecessing_rotations`
- [seobnr_precessing_frame_check.py](../../nrpy/examples/tests/seobnr_precessing_frame_check.py) - `generate`, `main`, `__main__`
- [sebobv2-projected-attachment.yml](../../.github/workflows/sebobv2-projected-attachment.yml) - `Check generated prescribed frames, signed modes, and polarizations`, `Check the PN-to-frame adapter and unchanged IMR output`
- [sebobv1_jax.py](../../nrpy/examples/sebobv1_jax.py) - `project_name`, `Infrastructure`, `register_commondata_params`, `register_PyFunction_SEOBNRv5_aligned_spin_coefficients`, `output_PyFunction_files_and_construct_project`; official JAX [Installation](https://docs.jax.dev/en/latest/installation.html) - `Supported platforms`
- [nrpypn_quasicircular_momenta.py](../../nrpy/examples/nrpypn_quasicircular_momenta.py) - `project_name`, `register_CFunction_main_c`, `register_CFunction_NRPyPN_quasicircular_momenta`, `register_CFunction_cmdline_input_and_parfile_parser`
- [sebob_consistency_check.py](../../nrpy/examples/tests/sebob_consistency_check.py) - `run_sebob`, `calculate_rmse`, `process_input_set`, `__main__`
- [sebobv2_consistency_check.py](../../nrpy/examples/tests/sebobv2_consistency_check.py) - `run_sebobv2`, `calculate_rmse`, `process_input_set`, `__main__`

## See Also

- Parent: [Examples](index.md)
- See also: [First Wave Equation Run](first-wave-equation-run.md)
- Depends on: [SEOBNR BOB Generated Library](../infrastructures/bhah/seobnr-bob-generated-library.md)
- Depends on: [Precessing Rotations And Ringdown](../equations/seobnr/precessing-rotations-and-ringdown.md)
- See also: [SEBOBv1 JAX Workflow](../infrastructures/jax/sebobv1-jax-workflow.md)
- See also: [Python Codegen](../core/python-codegen.md)
- Validated by: [Generated Project CI](../validation/generated-project-ci.md)
