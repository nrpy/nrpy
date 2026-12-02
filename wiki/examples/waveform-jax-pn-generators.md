# Waveform JAX PN Generators

> Map SEOBNR/SEBOB waveform, JAX, and PN momentum example generators to generated project names, dependency classes, and example-tree consistency checks. · Status: confirmed
> Up: [Examples](index.md)

## Summary

The `seobnrv5_aligned_spin_inspiral` route creates GSL-backed BHaH C waveform
projects whose project name is selected from the SEOBNRv5 approximant flag and
optional calibration suffix. `sebobv2` creates one GSL-backed BHaH C waveform
project named `sebobv2`, selecting `aligned` or `projected-attachment` at
generation time. `sebobv1_jax` creates a Python/JAX project named
`sebobv1_jax`, but the current source-backed code only initializes
SEOBNRv5 aligned-spin coefficients. `nrpypn_quasicircular_momenta` creates a
BHaH C utility project named `nrpypn_quasicircular_momenta` for 3.5PN
quasicircular binary-black-hole momenta.

Generated-executable comparisons, strict-input checks, prescribed-frame tests,
and PN-sampling tests are described in [Generated Project CI](../validation/generated-project-ci.md).

## Detail

### SEOBNRv5 C Waveform Generators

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

Evidence (descriptive behavior): `seobnrv5_aligned_spin_inspiral.py::argparse` flag block and the `project_name` base-name assignment in the module `__main__` body.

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

Evidence (descriptive behavior): `seobnrv5_aligned_spin_inspiral.py::project_name` string-assignment block and the `calibration_no_spin`/`calibration_spin`/`nrpy_calibrated` `ValueError` guards.

The SEOBNRv5 waveform projects are GSL-backed C projects. The generator sets
`Infrastructure` to `BHaH`, registers C functions for commondata I/O,
root-finding, initial conditions, ODE integration, spline/interpolation-backed
waveform processing, NQC corrections, merger-ringdown, and IMR assembly, then
emits GSL headers and a Makefile using `gsl-config --cflags` and
`gsl-config --libs`. Its command-line/parfile inputs are `mass_ratio`, `chi1`,
`chi2`, `initial_omega`, `total_mass`, and `dt`.

### SEBOBv2 Generation And Runtime Inputs

`nrpy.examples.sebobv2` calls import-safe `generate_project` only from its
`__main__` CLI. `--waveform-configuration aligned` is the default;
`--waveform-configuration projected-attachment` selects vector-spin attachment
with separate PN evolution. Both write `project/sebobv2/` and require GSL.
Help, invalid choices, and `--projected-attachment-diagnostics` combined with
`aligned` terminate before the generated directory is removed.
`generate_project` also validates its configuration/diagnostics arguments
before removal.

Evidence (descriptive behavior): `sebobv2.py::generate_project`, `__main__`.

The aligned executable accepts `mass_ratio`, `chi1`, `chi2`, `initial_omega`,
`total_mass`, `dt` in its parfile or as positional overrides in that order.
Generation omits vector-spin inputs, PN spin-evolution functions, and rotations.
The projected executable accepts `mass_ratio`, `initial_omega`, `total_mass`,
`dt` and `chi1_x`, `chi1_y`, `chi1_z`, `chi2_x`, `chi2_y`, `chi2_z` in its
parfile. It derives internal `chi1`, `chi2` from the z-components before
coefficient initialization, rejects scalar spin fields, and accepts no
positional overrides.

Both select `enable_strict_parfile=True`: unknown fields, including removed
runtime input `use_projected_attachment` and spins from the other configuration,
fail before waveform output. A parfile cannot switch the generated waveform
configuration. The [shared parser](../infrastructures/bhah/runtime-data-parameters-headers-and-cli.md#parfile-parser-cli-overrides-and-cuda-device-headers)
continues to warn by default for generators that do not select strict parsing.

Evidence (descriptive behavior): `sebobv2.py::generate_project`, `register_CFunction_main_c`; `SEOBNRv5_quasi_precessing_spin_coefficients.py::register_CFunction_SEOBNRv5_quasi_precessing_spin_coefficients`.

With projected generation, `--projected-attachment-diagnostics` enables
`NRPY_REFERENCE`, `NRPY_SPINS`, `NRPY_ATTACH`, `NRPY_FINE`, `NRPY_NQC`,
`NRPY_CORRECTED`, and `NRPY_IMR` records on `stderr` for the
[projected checker](../validation/generated-project-ci.md#projected-attachment-references-and-strict-input-checks).
Special-amplitude and NQC stages share only internal
[`projected_attachment_active`](../infrastructures/bhah/seobnr-bob-generated-library.md#projected-spin-attachment-and-nqc-corrections),
not a second user-selectable model input.

Evidence (descriptive behavior): `sebobv2.py::generate_project`, `register_CFunction_main_c` diagnostic generation.

### Inspiral Rotation Sandbox

`INSPIRAL_MODES` is `(2,2)`, `(2,1)`, `(3,3)`, `(3,2)`, `(4,4)`, `(4,3)`,
`(5,5)` in both configurations. `OUTPUT_MODES = ((2,2),)` specifies completed
IMR output: attachment-relative geometric `time/M`, `Re(h22)`, `Im(h22)` on
stdout for the unrotated mode. Higher-mode inspiral storage does not complete
higher-mode ringdown.

Evidence (descriptive behavior): `sebobv2.py::INSPIRAL_MODES`, `OUTPUT_MODES`, `register_CFunction_main_c`; `SEBOBv2_IMR_waveform.py::register_CFunction_SEBOBv2_IMR_waveform`.

Development flag `validate_sandbox_flag` requires projected attachment and
registers the J basis, time-based frame constructor, PN adapter, mode rotation,
and observer projection. Before NQC it packs all low/fine inspiral modes into
sample-major inputs, rotates via `quat_JP` into complete signed inertial modes,
then projects those modes to strain. Euler arrays are diagnostic only. See
[rotation conventions](../equations/seobnr/precessing-rotations-and-ringdown.md)
and [generated C interfaces](../infrastructures/bhah/seobnr-bob-generated-library.md#prescribed-frames-and-mode-rotation).

With `enable_sandbox_diagnostics_flag` also enabled,
`validation_waveform.txt` contains common inspiral time, diagnostic Euler
angles, scalar-first quaternion, real/imaginary co-precessing inputs, complete
inertial modes, and plus/cross strain. The header gives mode orders, observer
angles, and J direction. These development flags are not CLI options. The
sandbox keeps ordinary IMR stdout unchanged and implements neither full
vector-spin/orbital coupling, ringdown-frame continuation, nor a physical
co-precessing `m=0` memory model.

Evidence (descriptive behavior): `sebobv2.py::validate_sandbox_flag`, `enable_sandbox_diagnostics_flag`, `generate_project`, `register_CFunction_main_c`.

### JAX Package, PN Momentum Utility, And Consistency Scripts

`nrpy.examples.sebobv1_jax` is not a GSL-backed waveform executable. It sets
`Infrastructure` to `JAX`, writes `project/sebobv1_jax/`, registers Commondata
metadata, registers the `SEOBNRv5_aligned_spin_coefficients` Python/JAX
function, runs parallel codegen, and emits a generated Python package. Its own
user-facing text says the current project initializes SEOBNRv5 aligned-spin
coefficients. Class generation, the full SEBOBv1 JAX port, waveform-generation
tests, documentation, mismatch/calibration utilities, and possible SEBOBv2
JAX work are roadmap items in the example source, not completed workflow
features. Existing JAX infrastructure pages document generated-package emission
and the narrower Commondata/PyFunction details.

The [JAX workflow](../infrastructures/jax/sebobv1-jax-workflow.md) defines
`Commondata` fields, including `a_f`, and coefficient-function registration.

[Generated Project CI](../validation/generated-project-ci.md#sebobv1_jax-install-and-call-step)
gives the exact configured `sebobv1_jax` CI step and its evidence.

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

### Legacy Waveform Consistency Scripts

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
this consistency script runs with placeholder parfile defaults. `sebobv2_consistency_check`
has no calibration-mode variants and is unaffected by this behavior.

Evidence (descriptive behavior): `sebob_consistency_check.py::process_input_set`; `sebob_consistency_check.py::__main__`.

The dedicated projected-attachment, prescribed-frame, and PN-sampling checkers
have distinct inputs and numerical assertions; [Generated Project CI](../validation/generated-project-ci.md)
defines their commands, reference preparation, bounds, and cleanup.

## Sources

- [seobnrv5_aligned_spin_inspiral.py](../../nrpy/examples/seobnrv5_aligned_spin_inspiral.py) - `argparse` flags, `project_name`, `register_CFunction_main_c`, `register_CFunction_cmdline_input_and_parfile_parser`, `output_CFunctions_function_prototypes_and_construct_Makefile`
- [sebobv2.py](../../nrpy/examples/sebobv2.py) - `generate_project`, `__main__`, `register_CFunction_main_c`, mode lists, development flags
- [SEOBNRv5_quasi_precessing_spin_coefficients.py](../../nrpy/infrastructures/BHaH/seobnr/SEOBNRv5_quasi_precessing_spin_coefficients.py) - scalar/vector input registration
- [SEBOBv2_IMR_waveform.py](../../nrpy/infrastructures/BHaH/seobnr/SEBOBv2_IMR_waveform.py) - attachment-relative `(2,2)` stdout
- [sebobv1_jax.py](../../nrpy/examples/sebobv1_jax.py) - `project_name`, `Infrastructure`, `register_commondata_params`, `register_PyFunction_SEOBNRv5_aligned_spin_coefficients`, `output_PyFunction_files_and_construct_project`
- [JAX Installation](https://docs.jax.dev/en/latest/installation.html) - `Supported platforms`
- [nrpypn_quasicircular_momenta.py](../../nrpy/examples/nrpypn_quasicircular_momenta.py) - `project_name`, `register_CFunction_main_c`, `register_CFunction_NRPyPN_quasicircular_momenta`, `register_CFunction_cmdline_input_and_parfile_parser`
- [sebob_consistency_check.py](../../nrpy/examples/tests/sebob_consistency_check.py) - `run_sebob`, `calculate_rmse`, `process_input_set`, `__main__`
- [sebobv2_consistency_check.py](../../nrpy/examples/tests/sebobv2_consistency_check.py) - `run_sebobv2`, `calculate_rmse`, `process_input_set`, `__main__`

## See Also

- Depends on: [SEOBNR BOB Generated Library](../infrastructures/bhah/seobnr-bob-generated-library.md)
- Depends on: [SEBOBv1 JAX Workflow](../infrastructures/jax/sebobv1-jax-workflow.md)
- Depends on: [Python Codegen](../core/python-codegen.md)
