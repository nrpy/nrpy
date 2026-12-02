# SEOBNR BOB Generated Library

> BHaH generated C library flow for SEOBNRv5, BOB, and SEBOBv2 waveforms. · Status: confirmed
> Up: [BHaH](index.md)

## Summary

The BHaH SEOBNR/BOB infrastructure turns symbolic SEOBNR and BOB equation
modules into a standalone C executable or library-like generated project. The
assembly is not a grid evolution: it builds a `commondata_struct`, registers
GSL-backed root finding, ODE integration, spline interpolation, dynamics,
inspiral waveform, merger waveform, NQC, rotation, and output helpers, emits
headers and a Makefile with GSL flags, and fills `commondata` arrays for
dynamics and waveform samples.

## Detail

The aligned-spin SEOBNRv5 example registers a compact waveform call sequence. Its
generated `main` initializes `commondata`, parses parfile and command-line
inputs, computes coefficients, solves conservative and dissipative initial
conditions, integrates dynamics, generates inspiral waveform samples, applies
NQC corrections, builds the IMR waveform, optionally prints waveform rows, and
frees the `commondata` arrays.

SEBOBv2 selects `aligned` or `projected-attachment` in `generate_project`.
Both generated executables call `SEOBNRv5_quasi_precessing_spin_coefficients`
after input parsing. Its registration takes `enable_vector_spins=False` for
aligned generation and `True` for projected attachment. The projected `main`
first sets internal `chi1 = chi1_z` and `chi2 = chi2_z`; only the vector
components are spin parfile inputs in that configuration. Aligned generation
retains this SEBOB initializer and its mass-ratio error branch, rather than
selecting the native `SEOBNRv5_aligned_spin_coefficients` initializer.

Claim evidence:
- Claim: Both SEBOBv2 configurations use `SEOBNRv5_quasi_precessing_spin_coefficients` and its SEBOB mass initialization; `enable_vector_spins` selects scalar or vector spin inputs, and projected `main` derives scalar projections from z before initialization. Selecting `aligned` does not substitute the native aligned-spin initializer.
- Role: descriptive behavior
- Deciding authority: [sebobv2.py](../../../nrpy/examples/sebobv2.py), `generate_project` and `register_CFunction_main_c`; [SEOBNRv5_quasi_precessing_spin_coefficients.py](../../../nrpy/infrastructures/BHaH/seobnr/SEOBNRv5_quasi_precessing_spin_coefficients.py), `register_CFunction_SEOBNRv5_quasi_precessing_spin_coefficients`
- Corroboration: [sebobv2_projected_attachment_check.py](../../../nrpy/examples/tests/sebobv2_projected_attachment_check.py), `main` compares aligned and projected waveforms to the supplied scalar and projected baselines; its selected inputs do not test invalid-mass behavior.

Only projected attachment registers and calls the separate PN spin evolution:
`SEOBNRv5_quasi_precessing_spin_dynamics` follows coefficient initialization,
then conservative orbital initial conditions and post-adiabatic integration
use the aligned-spin orbital equations. `SEOBNRv5_projected_attachment_reference`
follows integration and prepares the `r = 10M` orbital and spin reference before
special-amplitude coefficients are computed. Both configurations then generate
inspiral modes, apply SEBOBv2 NQC corrections, assemble BOBv2 ringdown and the
IMR waveform, and free the waveform and dynamics arrays. Projected generation
also emits cleanup for its PN spin splines; aligned generation omits vector-spin
inputs, PN spin-evolution functions, and rotation functions.

Claim evidence:
- Claim: Projected SEBOBv2 calls separate PN spin dynamics after initialization and prepares the `10M` reference after aligned-spin orbital integration, before special-amplitude coefficients; aligned generation omits PN spin-evolution and rotation functions and vector-spin inputs. Both continue through inspiral, NQC, and BOBv2 IMR assembly.
- Role: descriptive behavior
- Deciding authority: [sebobv2.py](../../../nrpy/examples/sebobv2.py), `generate_project` and `register_CFunction_main_c`
- Corroboration: [sebobv2_projected_attachment_check.py](../../../nrpy/examples/tests/sebobv2_projected_attachment_check.py), `REFERENCE_SOURCE` and `main` compare the projected reference numerically; `compile_pn_tripwire` relinks aligned execution to fail on a PN call, with the old scalar executable as a positive control when `--baseline` is supplied. Generated registration and cleanup follow the source above.

Initial-condition and root-finding helpers are ordinary generated C functions
around GSL. `register_CFunction_SEOBNRv5_aligned_spin_initial_conditions_conservative`
builds a two-variable `gsl_multiroot_function_fdf`, seeds `r` and `pphi` from
`initial_omega`, calls the multidimensional root wrapper, and writes the result
to `commondata`. The nodf and dissipative initial-condition routes use the same
support family, while `root_finding_1d` and `root_finding_multidimensional`
provide reusable GSL wrappers used later by post-adiabatic and NQC stages.

Dynamics generation is split into equation kernels and integration managers.
`register_CFunction_SEOBNRv5_aligned_spin_pa_integration` first sets the final
radius `final_r = max(10, (2.7 + chi_eff (1 - 4 nu)) r_ISCO)`. If the starting
radius `commondata->r` satisfies `initial_r <= final_r`, the radial grid
from `initial_r` down to `final_r` is empty, so the function calls
`SEOBNRv5_aligned_spin_initial_conditions_dissipative` to set `commondata->prstar`
at the conservative `r` and `pphi`, then calls
`SEOBNRv5_aligned_spin_ode_integration` on the resulting initial conditions in
`commondata` and returns without a post-adiabatic stage or time offset.

Claim evidence:
- Claim: When `commondata->r` (`initial_r`) satisfies `initial_r <= final_r`,
  `SEOBNRv5_aligned_spin_pa_integration` calls
  `SEOBNRv5_aligned_spin_initial_conditions_dissipative` to set
  `commondata->prstar` at the conservative `r` and `pphi` before calling
  `SEOBNRv5_aligned_spin_ode_integration`, and returns without a
  post-adiabatic stage or time offset.
- Role: descriptive behavior
- Deciding authority: [SEOBNRv5_aligned_spin_pa_integration.py](../../../nrpy/infrastructures/BHaH/seobnr/dynamics/SEOBNRv5_aligned_spin_pa_integration.py), `register_CFunction_SEOBNRv5_aligned_spin_pa_integration`
- Corroboration: `none available` - this generated-C control-flow branch has no module-local trusted-expression or generated-project numerical check that isolates it; verification requires inspecting the generated `SEOBNRv5_aligned_spin_pa_integration` source directly

Otherwise it builds a radial grid,
solves alternating post-adiabatic `pphi` and `prstar` updates with one-dimensional
root finding, differentiates radial arrays, integrates time and phase, calls
`SEOBNRv5_aligned_spin_ode_integration`, merges post-adiabatic and ODE dynamics,
and stores augmented quantities in `commondata->dynamics_low`,
`dynamics_fine`, and `dynamics_raw`. `register_CFunction_SEOBNRv5_aligned_spin_ode_integration`
uses `gsl_odeiv2_step_rk8pd`, adaptive control, and
`SEOBNRv5_aligned_spin_right_hand_sides`; it tracks merger-side stop conditions,
splits coarse and fine dynamics, and refines peak times through spline helpers.

The inspiral waveform layer consumes stored dynamics rather than re-integrating.
`register_CFunction_SEOBNRv5_aligned_spin_waveform_from_dynamics` allocates
`waveform_low` and `waveform_fine`, loads each dynamics row into a local
`NUMVARS` array, calls `SEOBNRv5_aligned_spin_waveform`, and stores complex
strain modes by `IDX_WF`. Both SEBOBv2 configurations use the higher-mode
variants in the same subtree. Their shared `INSPIRAL_MODES` list contains the
positive-m modes `(2,2)`, `(2,1)`, `(3,3)`, `(3,2)`, `(4,4)`, `(4,3)`, and
`(5,5)` and defines the corresponding `STRAIN22` through `STRAIN55` indices in
`BHaH_defines.h`. `OUTPUT_MODES = ((2, 2),)` describes the completed IMR
calculation: stdout contains attachment-relative geometric `time/M`,
`Re(h22)`, and `Im(h22)` for the unrotated mode. Higher-mode inspiral storage
does not imply higher-mode ringdown or observer-polarization output.

Claim evidence:
- Claim: Both SEBOBv2 configurations share the listed positive-m inspiral storage and output only unrotated `(2,2)` IMR strain with attachment-relative geometric time; higher-mode ringdown is not completed.
- Role: descriptive behavior
- Deciding authority: [sebobv2.py](../../../nrpy/examples/sebobv2.py), `INSPIRAL_MODES`, `OUTPUT_MODES`, `generate_project`, and `register_CFunction_main_c`; [SEBOBv2_IMR_waveform.py](../../../nrpy/infrastructures/BHaH/seobnr/SEBOBv2_IMR_waveform.py), `register_CFunction_SEBOBv2_IMR_waveform`
- Corroboration: [sebobv2_projected_attachment_check.py](../../../nrpy/examples/tests/sebobv2_projected_attachment_check.py), `read_waveform` checks finite three-column output and increasing times, while `main` checks the projected time origin and optional baseline byte equality; it does not test higher-mode ringdown.

The SEBOBv2 example calls `SEOBNRv5_aligned_spin_special_coefficients` between
post-adiabatic integration and waveform generation.
`register_Cfunction_SEOBNRv5_aligned_spin_special_amplitude_coefficients` builds
cubic splines of the fine dynamics, locates the `(2,2)` attachment time from the
ISCO crossing, and evaluates the `(2,1)`, `(4,3)`, and `(5,5)` factors `rho` and
modes `h` with the coefficients still zero. It forms `K = |h| / |rho|` and
chooses `c_21`, `c_43`, and `c_55` so that each mode amplitude equals the
NR-fit amplitude `hNR` (with the amplitude floors in the routine), then stores
the three coefficients in `commondata`. At exact `chiA = 0`, equal masses
(`fabs(delta) <= 1e-14`, the equal-mass branch of the odd-mode factors) give
zero `rho` and `h` for these three modes, so `K` is `0/0`. The routine applies
the same zero coefficients throughout `fabs(chiA) < 1e-14`: the selected
equal-mass factors can depend on nonzero `chiA`, but do not use `c_21`, `c_43`,
or `c_55`. It therefore skips the three divisions and leaves the registered
defaults `c_21 = c_43 = c_55 = 0`. The odd inspiral modes stay in
`waveform_low` and `waveform_fine`; `waveform_IMR` holds only `(2,2)`, so its
other mode slots are not evidence about the odd modes.

Claim evidence:
- Claim: At exact `chiA = 0`, `fabs(delta) <= 1e-14` (the equal-mass branch
  of the odd-mode factors) makes the three `K = |h| / |rho|` divisions `0/0`.
  `register_Cfunction_SEOBNRv5_aligned_spin_special_amplitude_coefficients`
  bypasses them throughout `fabs(chiA) < 1e-14` and leaves
  `commondata->c_21`, `commondata->c_43`, and `commondata->c_55` at their
  registered zero defaults because the selected equal-mass factors do not use
  those coefficients.
- Role: descriptive behavior
- Deciding authority: [SEOBNRv5_aligned_spin_special_amplitude_coefficients.py](../../../nrpy/infrastructures/BHaH/seobnr/inspiral_waveform/SEOBNRv5_aligned_spin_special_amplitude_coefficients.py), `register_Cfunction_SEOBNRv5_aligned_spin_special_amplitude_coefficients`
- Corroboration: `none available` - this generated-C control-flow branch has no module-local trusted-expression or generated-project numerical check that isolates it; verification requires inspecting the generated `SEOBNRv5_aligned_spin_special_amplitude_coefficients` source directly

Merger and IMR assembly sit above the inspiral arrays. Both
`SEOBNRv5_aligned_spin_IMR_waveform` and `SEBOBv2_IMR_waveform` convert the
input `dt` to the geometric-unit spacing `dT` and call
`SEOBNRv5_aligned_spin_interpolate_modes`, which resamples the `(2,2)` inspiral
strain by cubic spline at `t_first + i dT`, with
`floor((t_last - t_first) / dT) + 1` samples between the first and last
inspiral times. Floating-point rounding can place `t_first + i dT` for the
final sample past `t_last`; that sample is set to `t_last`, so its spacing
differs from `dT` by roundoff only. Each routine sets `idx_match` to the index
of the last resampled time at or before `t_attach`, but never to the final
sample: when `t_attach` is at or after the final resampled time, `idx_match` is
the second-to-last sample. The resampled time at `idx_match` is `t_match`, and
ringdown samples follow at `t_match + (i + 1) dT`, so `waveform_IMR` keeps the
requested spacing. The inspiral part of `waveform_IMR` copies samples
`0..idx_match` only.

Claim evidence:
- Claim: `SEOBNRv5_aligned_spin_IMR_waveform` and `SEBOBv2_IMR_waveform`
  resample the `(2,2)` inspiral strain at `t_first + i dT` for
  `i < floor((t_last - t_first) / dT) + 1`, where `dT` is the input `dt` in
  geometric units; a final sample that rounding places after `t_last` is set to
  `t_last`. Ringdown samples follow at `t_match + (i + 1) dT`. Uniform spacing
  holds only up to floating-point roundoff.
- Role: descriptive behavior
- Deciding authority: [SEOBNRv5_aligned_spin_interpolate_modes.py](../../../nrpy/infrastructures/BHaH/seobnr/inspiral_waveform/SEOBNRv5_aligned_spin_interpolate_modes.py), `register_CFunction_SEOBNRv5_aligned_spin_interpolate_modes`; [SEOBNRv5_aligned_spin_IMR_waveform.py](../../../nrpy/infrastructures/BHaH/seobnr/SEOBNRv5_aligned_spin_IMR_waveform.py), `register_CFunction_SEOBNRv5_aligned_spin_IMR_waveform`; [SEBOBv2_IMR_waveform.py](../../../nrpy/infrastructures/BHaH/seobnr/SEBOBv2_IMR_waveform.py), `register_CFunction_SEBOBv2_IMR_waveform`
- Corroboration: `none available` - the SEOB and SEBOBv2 consistency checks compare waveform amplitude and phase against the trusted revision but do not check sample times; verification requires inspecting the generated sources directly

Although the final resampled sample is never copied into the inspiral part of
`waveform_IMR`, it still enters the ringdown. When `idx_match` is the
second-to-last sample, the BOB ringdown branch of both routines sets the
ringdown phase offset `phase_match = h22_phase_new[idx_match + 1]`, the final
sample's unwrapped phase, and the aligned-spin routine takes the sign of the
ringdown phase from `h22_phase_new[idx_match + 1] - h22_phase_new[idx_match]`.
In the native SEOBNRv5 merger-ringdown branch of the aligned-spin routine, the
cubic spline that sets the amplitude, phase, and their time derivatives at
`t_match` covers samples `max(idx_match, 5) - 5` through
`min(n, idx_match + 5) - 1`, where `n` is the number of resampled samples, so
it includes the final sample whenever `idx_match >= n - 5`. The endpoint
override changes the final sample only at roundoff level, so in these cases
the ringdown differs by roundoff from one attached to an unmodified final
sample. This use of the final sample
is intended behavior. When a generated `main` calls `commondata_io` (the
examples' `output_commondata` option), the final sample is also written to
`commondata.bin` with the rest of `waveform_inspiral`.

Claim evidence:
- Claim: `SEOBNRv5_aligned_spin_IMR_waveform` and `SEBOBv2_IMR_waveform` read
  the final resampled inspiral sample when `idx_match` is the second-to-last
  sample: the BOB ringdown branch sets `phase_match` from its unwrapped phase,
  and the aligned-spin routine also sets the ringdown phase sign from the
  difference between it and the sample at `idx_match`. The native SEOBNRv5
  merger-ringdown branch of `SEOBNRv5_aligned_spin_IMR_waveform` includes it
  in the attachment spline when `idx_match >= n - 5`. Neither routine copies
  it into the inspiral part of `waveform_IMR`.
- Role: descriptive behavior
- Deciding authority: [SEOBNRv5_aligned_spin_IMR_waveform.py](../../../nrpy/infrastructures/BHaH/seobnr/SEOBNRv5_aligned_spin_IMR_waveform.py), `register_CFunction_SEOBNRv5_aligned_spin_IMR_waveform`; [SEBOBv2_IMR_waveform.py](../../../nrpy/infrastructures/BHaH/seobnr/SEBOBv2_IMR_waveform.py), `register_CFunction_SEBOBv2_IMR_waveform`
- Corroboration: `none available` - the SEOB and SEBOBv2 consistency checks compare the whole waveform's amplitude and phase and do not isolate the ringdown phase offset or the attachment spline; verification requires inspecting the generated sources directly

After resampling, the aligned-spin routine allocates ringdown arrays, then
selects either native
SEOBNRv5 merger-ringdown or BOB ringdown based on the registration flag before
concatenating inspiral and ringdown into `commondata->waveform_IMR`.
`SEBOBv2_IMR_waveform` follows the same assembly shape but calls
`BOB_v2_waveform_from_times` and stores the current `(2,2)` SEBOBv2 output.
The BOBv2 helper evaluates amplitude and wrapped phase at requested times,
unwraps phase with `SEOBNRv5_aligned_spin_unwrap`, and zero-references the
phase at the first ringdown sample.

The `enable_projected_attachment` generation argument selects the
special-amplitude attachment calculation. In projected generation,
special-amplitude coefficients use the prepared `10M` state for remnant
quantities, PN spin projections at the ISCO for `Delta_t`, and projections at
attachment for internal `chi1` and `chi2`. This function registers and sets
the internal `projected_attachment_active` state. NQC reads that state to retain
the established projected `t_attach` or determine the aligned attachment from
`r_ISCO` and `Delta_t`. The state is not a parfile input or a second user model
choice. The special-amplitude function's local constant
`use_projected_attachment` is likewise not a `commondata` member or parfile input.

Claim evidence:
- Claim: `enable_projected_attachment` selects the generated special-amplitude calculation; that function owns the internal `projected_attachment_active` state consumed by NQC. Projected NQC retains the prepared `t_attach`, while aligned NQC locates its attachment from `r_ISCO` and `Delta_t`. Neither this internal state nor the local `use_projected_attachment` constant is a parfile input.
- Role: descriptive behavior
- Deciding authority: [SEOBNRv5_aligned_spin_special_amplitude_coefficients.py](../../../nrpy/infrastructures/BHaH/seobnr/inspiral_waveform/SEOBNRv5_aligned_spin_special_amplitude_coefficients.py), `register_Cfunction_SEOBNRv5_aligned_spin_special_amplitude_coefficients`; [SEBOBv2_NQC_corrections.py](../../../nrpy/infrastructures/BHaH/seobnr/nqc_corrections/SEBOBv2_NQC_corrections.py), `register_CFunction_SEBOBv2_NQC_corrections`
- Corroboration: [sebobv2_projected_attachment_check.py](../../../nrpy/examples/tests/sebobv2_projected_attachment_check.py), `check_handoff` requires identical attachment times and QNM aliases, `check_matching` checks the NQC equations, and `main` checks rejection of the old runtime flag.

NQC correction functions solve attachment systems and modify the inspiral
waveform arrays before IMR assembly. `SEBOBv2_NQC_corrections` allocates basis,
radius, frequency, amplitude, and phase arrays; selects the attachment time;
configures BOB peak data; builds cropped spline systems around the attachment
point; solves amplitude and phase correction systems with GSL matrices; and
applies the corrections to low and fine waveform samples. The aligned-spin and
higher-mode BOB NQC modules perform the corresponding calculations for other
approximant choices. `register_CFunction_BOB_v2_setup_peak_attachment` registers
the internal `t_p_BOB` field used to place the BOB news peak in both SEBOBv2
configurations.

Claim evidence:
- Claim: `register_CFunction_BOB_v2_setup_peak_attachment` registers internal `t_p_BOB` for both SEBOBv2 configurations; the generated setup function sets it from `t_attach` and the news-to-strain peak lag.
- Role: descriptive behavior
- Deciding authority: [BOB_v2_setup_peak_attachment.py](../../../nrpy/infrastructures/BHaH/seobnr/merger_waveform/BOB_v2_setup_peak_attachment.py), `register_CFunction_BOB_v2_setup_peak_attachment`
- Corroboration: [sebobv2.py](../../../nrpy/examples/sebobv2.py), `generate_project` registers BOB peak setup for both configurations; [SEBOBv2_NQC_corrections.py](../../../nrpy/infrastructures/BHaH/seobnr/nqc_corrections/SEBOBv2_NQC_corrections.py), `register_CFunction_SEBOBv2_NQC_corrections` calls it after selecting attachment.

### Prescribed Frames And Mode Rotation

`register_CFunction_SEOBNRv5_coprecessing_frame` emits the public time-based
constructor:

```c
int SEOBNRv5_coprecessing_frame(
    const size_t nsteps, const REAL *restrict time_array,
    const REAL *restrict axis_x_array, const REAL *restrict axis_y_array,
    const REAL *restrict axis_z_array, const REAL initial_quaternion[4],
    REAL *restrict quaternion_array);
```

Inputs are geometric-unit times `t/M`, unit axes in J, and a unit scalar-first
Hamilton quaternion mapping `e_z` to the first axis. That quaternion fixes the
initial axial gauge. Output is a flat sample-major array, with `(w,x,y,z)` at
`quaternion_array[4*i..4*i+3]`. The constructor seeds the history by transporting
the initial quaternion along the shorter great-circle arc between each pair of
neighboring axes. It then applies two axial corrections obtained by
differentiating and integrating not-a-knot splines in time. A final constant
right rotation restores the supplied initial gauge, and consecutive quaternion
signs are chosen continuously. Below four samples, zero spline second
derivatives give a piecewise-linear knot approximation. No orbital frequency is
an input to this calculation.

The caller must supply finite, strictly increasing times with numerically
resolved spacings and representable intermediate arithmetic, finite unit axes,
and a resolved axis path with nonantipodal neighbors. Finite inputs alone do not
satisfy these assumptions; antipodal neighbors cannot specify a unique shorter
arc. Zero samples return success without accessing inputs or output. The
function returns 0 on success and 1 on workspace allocation failure or
allocation-size overflow; failure frees workspace and leaves output untouched.
These statuses do not check the mathematical input assumptions.

Claim evidence:
- Claim: `SEOBNRv5_coprecessing_frame` takes time, unit-axis components, and an initial unit Hamilton quaternion, forms a neighbor-transport seed, applies two time-spline axial corrections, and writes sample-major quaternions with the supplied initial gauge. It assumes resolved representable time/axis data and nonantipodal neighbors, uses no frequency, and preserves output on allocation failure or size overflow.
- Role: descriptive behavior
- Deciding authority: [SEOBNRv5_coprecessing_angles.py](../../../nrpy/infrastructures/BHaH/seobnr/SEOBNRv5_coprecessing_angles.py), `register_CFunction_SEOBNRv5_coprecessing_frame`
- Corroboration: [seobnr_precessing_frame_check.py](../../../nrpy/examples/tests/seobnr_precessing_frame_check.py), `DRIVER_BODY`, `storage_checks` in `DRIVER_HELPERS`, `check_storage`, `check_histories`, and `check_seed_history` exercise the generated constructor, full-frame and axial-phase comparisons, unused frequency labels, and allocation-failure cleanup.

Register `SEOBNRv5_J_frame` explicitly through
`register_CFunction_SEOBNRv5_J_frame`. It evaluates the shared symbolic
`B = R_IJ` basis with columns `(e1,e2,e3)`. J must be nonzero with representable
squared norm and normalized components. Its projected-seed gauge and quaternion
conventions are defined in [Precessing Rotations And
Ringdown](../../equations/seobnr/precessing-rotations-and-ringdown.md).
`register_CFunction_SEOBNRv5_coprecessing_rotations(modes=...)` emits both mode
rotation and observer projection:

| Generated call | Input and output meaning |
| --- | --- |
| `SEOBNRv5_J_frame(J_f_x, J_f_y, J_f_z, B)` | Writes the fixed J-basis columns into `B[3][3]`. |
| `SEOBNRv5_coprecessing_rotations(nsteps, J_f_x, J_f_y, J_f_z, quat_JP_array, hP_array, hI_array)` | Uses `Q = R_JP` quaternions and computes `hI = D(BQ) hP`; caller-allocated complex arrays are sample-major. |
| `SEOBNRv5_observer_strain(nsteps, iota, varphi_0, hI_array, h_plus_I_array, h_cross_I_array)` | Projects the same full signed `hI` to `h_plus - i*h_cross`, writing one real value per sample to each output array. |

`hP_array` follows the selected nonnegative input order; its negative-m partners
are implicit, and an explicitly selected complex `m=0` is included once.
`hI_array` contains all signed m for every selected l, sorted by l and m. The
default seven inputs give stride 32 for the complete `l=2..5` output;
`(2,2)` alone gives stride five. These packed arrays contain no time column and
are distinct from `IDX_WF` storage. Observer projection accepts arbitrary full
inertial coefficients in that order without reconstructing a negative-mode
symmetry. Supporting an explicit `m=0` coefficient does not supply a physical
memory waveform.

Claim evidence:
- Claim: The separately registered J basis and mode/observer functions use `hI = D(BQ) hP` with sample-major arrays: selected nonnegative inputs in caller order, complete signed inertial outputs sorted by l and m, and observer strain from those same outputs. Default strides are seven inputs and 32 outputs; explicit complex `m=0` is used once.
- Role: descriptive behavior
- Deciding authority: [SEOBNRv5_coprecessing_rotations.py](../../../nrpy/infrastructures/BHaH/seobnr/SEOBNRv5_coprecessing_rotations.py), `register_CFunction_SEOBNRv5_J_frame` and `register_CFunction_SEOBNRv5_coprecessing_rotations`
- Corroboration: [seobnr_precessing_frame_check.py](../../../nrpy/examples/tests/seobnr_precessing_frame_check.py), `generate`, `DRIVER_BODY`, `MODE_SELECTIONS`, and `Product.compare` compile these public functions and compare signed modes, power, inverse rotations, and observer strain with independent calculations.

### PN Evolution And Frequency Sampling

`SEOBNRv5_quasi_precessing_spin_coefficients` supplies normalized masses
`m1 = q/(1+q)` and `m2 = 1/(1+q)`. The PN equation module uses `M = 1`,
dimensionless time `t_phys/M_phys`, frequency `M_phys*Omega_phys`, and
`S_A = m_A**2*chi_A`. The [mean-axis construction](../../equations/seobnr/precessing-dynamics.md#unit-mean-axis-construction)
defines the unit geometric mean/model axis used by the optional mean variant.
The raw Eq. (71) direction rate retains the longitudinal term of Eq. (72).

`register_CFunction_SEOBNRv5_quasi_precessing_spin_dynamics` centrally
registers the RHS, reduced Eq. (65) angular-momentum evaluator, sampler,
integrator, and cleanup. Its arguments are fixed at code generation:

| Argument | Default | Effect |
| --- | --- | --- |
| `enable_mean_axis` | `False` | Selects raw evolution and natural-cubic sampling, or tangent mean-axis evolution and consistent Hermite sampling together. |
| `ode_atol` | `1e-12` | GSL absolute integration tolerance. |
| `ode_rtol` | `1e-11` | GSL relative integration tolerance. |
| `initial_step_divisor` | `5.0` | Requested initial step is `2*pi/(initial_omega*initial_step_divisor)`; adaptive GSL control can shorten it. |

The generated integrator uses `gsl_odeiv2_step_rk8pd`, starting from `e_z`
and the supplied physical dimensionless spin components. Mean-axis RHS
generation normalizes only local axis values, evaluates tangent Eq. (71),
and evaluates the unchanged spin Eq. (66) and chirp Eq. (69) on that same
axis. Neither the RHS nor sample storage overwrites the ODE state with a
normalized state. Direct RHS registration also defaults to
`enable_mean_axis=False`.

Claim evidence:
- Claim: Central PN dynamics registration selects matching raw or mean RHS and sampling functions, registers integration and cleanup, and exposes the generation-time defaults listed above. The mean RHS uses a normalized local axis and source spin/chirp rates without mutating the input state.
- Role: descriptive behavior
- Deciding authority: [SEOBNRv5_quasi_precessing_spin_dynamics.py](../../../nrpy/infrastructures/BHaH/seobnr/dynamics/SEOBNRv5_quasi_precessing_spin_dynamics.py), `register_CFunction_SEOBNRv5_quasi_precessing_spin_dynamics`; [SEOBNRv5_quasi_precessing_spin_equations.py](../../../nrpy/infrastructures/BHaH/seobnr/dynamics/SEOBNRv5_quasi_precessing_spin_equations.py), `register_CFunction_SEOBNRv5_quasi_precessing_spin_equations`
- Corroboration: [seobnr_spin_sampling_check.py](../../../nrpy/examples/tests/seobnr_spin_sampling_check.py), `generate` exercises the default registrations directly, while `checked_rhs` and `points` in `DRIVER` and `point_metrics` check compiled input immutability, tangency, and local-axis normalization.

Both variants retain 16 GSL natural-cubic series on the same accepted,
retained frequency knots: the spin projections `chi1_lnhat`, `chi2_lnhat`,
`chi1_l`, `chi2_l`; six spin components; three normalized `lnhat` components;
and three reduced canonical `L` components. Raw generation evaluates `L`
from the raw direction before normalizing the stored `lnhat`, and stores each
projection against its corresponding normalized direction. Its sampler
returns the independent spline values literally. Thus interpolated vector
dot products need not equal interpolated projections, and the interpolated
raw-control `lnhat` need not have unit norm.

Mean generation computes stored `L` from the stored normalized axis and
stores PN frequency derivatives at every retained knot `k`:

```text
spin_domega[9*k + 0..2] = f[LN_X..LN_Z]/f[OMEGA_PN],
spin_domega[9*k + 3..5] = f[CHI1_X..CHI1_Z]/f[OMEGA_PN],
spin_domega[9*k + 6..8] = f[CHI2_X..CHI2_Z]/f[OMEGA_PN].
```

The rates are evaluated on the stored unit axis and accepted spin components,
after any final-knot removal. The GSL series still hold the values; the mean
sampler reads their knot arrays directly. The stored `L` and projection
series are derived diagnostics for this variant. `spin_domega` is an internal
`commondata` pointer, initialized to `NULL` and unallocated in raw generation.

Claim evidence:
- Claim: Raw generation retains the independent natural-cubic values and raw-direction `L`; mean generation retains the same series as storage and diagnostics and adds nine PN frequency slopes per retained knot in axis/chi1/chi2 order. Raw sampling does not promise mutually consistent interpolated dot products.
- Role: descriptive behavior
- Deciding authority: [SEOBNRv5_quasi_precessing_spin_dynamics.py](../../../nrpy/infrastructures/BHaH/seobnr/dynamics/SEOBNRv5_quasi_precessing_spin_dynamics.py), `register_CFunction_SEOBNRv5_quasi_precessing_spin_dynamics`, `spline_names`, `spin_domega`, and retained-knot storage; [SEOBNRv5_quasi_precessing_spin_sample.py](../../../nrpy/infrastructures/BHaH/seobnr/dynamics/SEOBNRv5_quasi_precessing_spin_sample.py), `register_CFunction_SEOBNRv5_quasi_precessing_spin_sample`
- Corroboration: [seobnr_spin_sampling_check.py](../../../nrpy/examples/tests/seobnr_spin_sampling_check.py), `DRIVER` observes accepted production steps, checks common knots and stored slopes against the compiled RHS, and compares raw sampling with separate `gsl_spline_eval` calls; `bounds` requires exact raw-spline agreement at the checked frequencies.

### Shared Spin-State Sampler

`register_CFunction_SEOBNRv5_quasi_precessing_spin_sample` registers this
value type and generated function:

```c
typedef struct {
  REAL chi1[3], chi2[3], lnhat[3], L[3];
  REAL chi1_lnhat, chi2_lnhat, chi1_l, chi2_l;
} SEOBNRv5_spin_state;

void SEOBNRv5_quasi_precessing_spin_sample(
    commondata_struct *restrict commondata, const REAL omega,
    SEOBNRv5_spin_state *restrict spin);
```

The type is registered through `register_BHaH_defines` and emitted in
`BHaH_defines.h` after `REAL` is defined. `spline_struct.h` defines only the
GSL spline/accelerator container. `spin->L` is the reduced Eq. (65) vector
`Q_65/(M*mu)`, with physical total-mass-unit angular momentum `nu*spin->L`.
The function updates interpolation accelerators through `commondata`.

Claim evidence:
- Claim: The shared sampler writes the listed `SEOBNRv5_spin_state` fields, including reduced Eq. (65) `L`; its value type is registered in `BHaH_defines.h` after `REAL`, while `spline_struct.h` contains only `spline_data`.
- Role: descriptive behavior
- Deciding authority: [SEOBNRv5_quasi_precessing_spin_sample.py](../../../nrpy/infrastructures/BHaH/seobnr/dynamics/SEOBNRv5_quasi_precessing_spin_sample.py), `register_CFunction_SEOBNRv5_quasi_precessing_spin_sample`; [BHaH_defines_h.py](../../../nrpy/infrastructures/BHaH/BHaH_defines_h.py), `register_BHaH_defines`, `_register_general_defines`, and `output_BHaH_defines_h`; [spline_struct.h](../../../nrpy/infrastructures/BHaH/seobnr/spline_struct.h), `spline_data`
- Corroboration: [seobnr_spin_sampling_check.py](../../../nrpy/examples/tests/seobnr_spin_sampling_check.py), `generate` inserts the registered type after `REAL` in `HEADER` and compiles the public generated functions; `flatten` in `DRIVER` reads named fields without assuming structure padding.

For mean sampling, GSL locates the enclosing frequency interval. The sampler
selects four consecutive retained knots containing that interval, shifting the
stencil at either end of the history. If fewer initialized knots are available,
it uses all of them. Accepted values and PN slopes define a Hermite polynomial
of degree at most seven, or at most `2*N-1` for `N` selected knots. All nine
axis/spin components use the same stencil and weights. Node offsets are centered
on the query and scaled by the enclosing interval width; slope weights restore
that frequency width. With smooth frequency-indexed components and exact knot
values and slopes, the four-knot value error is eighth order in stencil span;
integration and roundoff errors remain.

The returned axis is normalized, and the sampler calls
`SEOBNRv5_quasi_precessing_spin_angular_momentum` on exactly those sampled
spins, that axis, and the query frequency. It then forms
`chiA_lnhat = chiA dot lnhat` and `chiA_l = chiA dot L/|L|`.
Physical `chi_A` vectors are not renormalized, including zero-spin inputs;
their magnitudes retain integration and interpolation error. The mean model
uses source `Q_65`, with the scalar/vector distinction explained in
[Mean Angular Momentum And Circular Frequency](../../equations/seobnr/precessing-dynamics.md#mean-angular-momentum-and-circular-frequency).

Claim evidence:
- Claim: Mean sampling uses a common local four-knot value-and-PN-slope Hermite interpolation, with corresponding lower degree for smaller initialized histories, normalizes only the returned axis, and recomputes reduced Eq. (65) and both projection families from the same vectors. Physical spin magnitudes retain numerical error.
- Role: descriptive behavior
- Deciding authority: [SEOBNRv5_quasi_precessing_spin_sample.py](../../../nrpy/infrastructures/BHaH/seobnr/dynamics/SEOBNRv5_quasi_precessing_spin_sample.py), `register_CFunction_SEOBNRv5_quasi_precessing_spin_sample`, Hermite weights, normalization, and projections; [SEOBNRv5_quasi_precessing_spin_angular_momentum.py](../../../nrpy/infrastructures/BHaH/seobnr/dynamics/SEOBNRv5_quasi_precessing_spin_angular_momentum.py), `register_CFunction_SEOBNRv5_quasi_precessing_spin_angular_momentum`
- Corroboration: [seobnr_spin_sampling_check.py](../../../nrpy/examples/tests/seobnr_spin_sampling_check.py), `DRIVER`, `measure_output`, and `bounds`, compare actual production knots, midpoints, first-interval queries, and shared frequencies with RKF45 evolution in frequency, and check returned geometry and spin magnitudes. These finite-point checks do not prove a global interpolation-error bound or independently test PN coefficients.

The mean sampler assumes initialized component arrays sharing at least two
strictly increasing, numerically resolved frequency knots from the same PN
integration; an invertible chirp with nonzero `omega_dot` at the slope knots;
and finite, resolved, nonzero interpolated axis and reconstructed `L`, with
representable intermediate arithmetic. These assumptions are not general
input-validation checks. The named mean sampler itself rejects nonfinite
`omega` and frequencies outside the inclusive stored support with its
`SEOBNRv5_quasi_precessing_spin_sample()` diagnostic and `EXIT_FAILURE`.
Both exact support endpoints are allowed. It neither extrapolates nor clamps
queries. This explicit domain rejection belongs only to the mean-generated
sampler; the raw function retains direct GSL evaluations and caller-established
support assumptions.

Claim evidence:
- Claim: Given initialized shared knot/slopes storage and the stated nonzero, resolved geometry assumptions, the mean sampler accepts inclusive support endpoints and rejects nonfinite or out-of-support frequency with a named diagnostic and `EXIT_FAILURE`, without query clamping or extrapolation. The explicit rejection is specific to mean generation.
- Role: descriptive behavior
- Deciding authority: [SEOBNRv5_quasi_precessing_spin_sample.py](../../../nrpy/infrastructures/BHaH/seobnr/dynamics/SEOBNRv5_quasi_precessing_spin_sample.py), `register_CFunction_SEOBNRv5_quasi_precessing_spin_sample`, generated preconditions, and mean-only frequency check
- Corroboration: [seobnr_spin_sampling_check.py](../../../nrpy/examples/tests/seobnr_spin_sampling_check.py), inclusive endpoint checks in `DRIVER` and `check_rejection`, exercise immediately below/above support, NaN, and both infinities, including sanitized execution.

### PN Stopping And Cleanup

PN integration retains its existing stopping rules: superluminal `v`, decreasing
frequency, an increment below `1e-9` when `r = omega**(-2/3) < 6`, or
`omega > 0.35`, subject to its time ceiling. The final sample is removed for
the frequency-peak/tiny-increment stop or a final time increment below `1e-12`.
Consequently `omega_spin_max` is the last retained knot and can depend on
adaptive steps and integration settings. It is not a fixed-frequency endpoint
obtained by solving a stopping event.

`SEOBNRv5_quasi_precessing_spin_dynamics_free(commondata)` frees all 16
splines and their accelerators plus `spin_domega`, resetting every freed pointer
to `NULL`. Initialized storage must own no live PN allocation before another
integration; call this cleanup first. Projected SEBOBv2 `main` uses the same
generated cleanup function.

Claim evidence:
- Claim: PN stopping remains step-dependent, with support ending at the last retained knot. Generated cleanup releases the spline/accelerator storage and frequency derivatives and clears pointers; projected SEBOBv2 calls it.
- Role: descriptive behavior
- Deciding authority: [SEOBNRv5_quasi_precessing_spin_dynamics.py](../../../nrpy/infrastructures/BHaH/seobnr/dynamics/SEOBNRv5_quasi_precessing_spin_dynamics.py), `register_CFunction_SEOBNRv5_quasi_precessing_spin_dynamics`, stopping conditions, final-sample removal, and `SEOBNRv5_quasi_precessing_spin_dynamics_free` registration; [sebobv2.py](../../../nrpy/examples/sebobv2.py), `register_CFunction_main_c`
- Corroboration: [seobnr_spin_sampling_check.py](../../../nrpy/examples/tests/seobnr_spin_sampling_check.py), `DRIVER` observes production steps and checks stored support; `release_spin` checks cleared pointers and repeated cleanup, while `rejection_cleanup` calls it after intentional domain rejection. `main` configures ASan/UBSan with leak checking for representative cases.

### PN Inspiral Adapter And SEBOBv2 Caller

The coprecessing-angle adapter, projected reference, and projected
special-amplitude coefficients call the shared sampler. Their existing
frequency checks, near-boundary frequency adjustments, reference continuation,
and caller-side axis normalizations remain at their original call sites.
In particular, the reference samples in-support frequencies and uses its
separate earlier PN continuation when the `10M` reference precedes support;
this is not sampler extrapolation. The optional direct raw-spline comparison
dump in the angle module remains a diagnostic bypass.

`sebobv2.py` registers central spin dynamics with default arguments only for
`projected-attachment`, so it still selects raw evolution and natural-cubic
sampling. `aligned` remains PN-free. There is no mean-axis waveform CLI
configuration. Mean-axis evolution is available through the registrars and
the scoped PN numerical checker; P5 full vector-spin/orbital coupling remains
unimplemented.

Claim evidence:
- Claim: Angles, projected reference, and special-amplitude calculations use the shared sampler while retaining their caller-side frequency handling and normalizations. SEBOBv2 keeps default raw projected sampling and PN-free aligned generation; the mean registrar option does not add a waveform configuration or P5 orbital coupling.
- Role: descriptive behavior
- Deciding authority: [SEOBNRv5_coprecessing_angles.py](../../../nrpy/infrastructures/BHaH/seobnr/SEOBNRv5_coprecessing_angles.py), `register_CFunction_SEOBNRv5_coprecessing_angles`; [SEOBNRv5_projected_attachment_reference.py](../../../nrpy/infrastructures/BHaH/seobnr/SEOBNRv5_projected_attachment_reference.py), `register_CFunction_SEOBNRv5_projected_attachment_reference`; [SEOBNRv5_aligned_spin_special_amplitude_coefficients.py](../../../nrpy/infrastructures/BHaH/seobnr/inspiral_waveform/SEOBNRv5_aligned_spin_special_amplitude_coefficients.py), `register_Cfunction_SEOBNRv5_aligned_spin_special_amplitude_coefficients`; [sebobv2.py](../../../nrpy/examples/sebobv2.py), `generate_project`
- Corroboration: [sebobv2_projected_attachment_check.py](../../../nrpy/examples/tests/sebobv2_projected_attachment_check.py), `main`, `REFERENCE_SOURCE`, and `compile_pn_tripwire`, check projected references, optional baseline bytes, and absence of aligned PN calls; [seobnr_spin_sampling_check.py](../../../nrpy/examples/tests/seobnr_spin_sampling_check.py), `generate` and `PROFILES`, exercise the separate mean selection.

`register_CFunction_SEOBNRv5_coprecessing_angles` emits the PN adapter, which
requires separate registration of the frame constructor and J-basis function.
It calls the shared spin sampler by orbital frequency on the low- plus
fine-inspiral grid, constructs the fixed J direction at attachment, transforms
the orbital axes into that basis, and calls the time-based constructor. For the
first inertial axis `LN_I(0)`, it uses the shared J construction to choose the
physical basis `C0 = J_frame(LN_I(0))`, then sets `Q0 = B^T C0`. Thus an initial
axis `e_z` gives `R_IP(0) = I`, rather than an arbitrary initial axial phase.

The adapter registers internal `J_f_x`, `J_f_y`, `J_f_z`, `quat_JP`,
`alpha_JP`, `beta_JP`, and `gamma_JP` fields. `quat_JP` contains four components
for every one of the `nsteps_low + nsteps_fine` samples; the Euler arrays contain
diagnostic Z-Y-Z angles for those same samples. Actual mode rotation reads
`quat_JP`. Repeated adapter calls replace the arrays. The existing fallback
sets J to `e_z` when its computed norm is below `1e-15`; this numerical fallback
does not make transitional precession near J=0 a supported physical regime.

Claim evidence:
- Claim: The PN adapter calls the shared frequency-indexed spin sampler but constructs frames in time, uses `Q0 = B^T J_frame(LN_I(0))`, and stores `quat_JP` plus diagnostic Euler arrays on all low- and fine-inspiral samples. Its small-J z-axis fallback does not establish a physical frame at J=0.
- Role: descriptive behavior
- Deciding authority: [SEOBNRv5_coprecessing_angles.py](../../../nrpy/infrastructures/BHaH/seobnr/SEOBNRv5_coprecessing_angles.py), `register_CFunction_SEOBNRv5_coprecessing_angles`
- Corroboration: [sebobv2.py](../../../nrpy/examples/sebobv2.py), `register_CFunction_main_c` passes `commondata.quat_JP` to mode rotation; [sebobv2-projected-attachment.yml](../../../.github/workflows/sebobv2-projected-attachment.yml), `Check the PN-to-frame adapter and unchanged IMR output` checks finite diagnostic rows, increasing times, quaternion norm, mode-power conservation, and unchanged IMR bytes for the default projected input. It does not test the small-J regime or independently validate PN physics.

In SEBOBv2, these registrations and fields exist only when the development flag
`validate_sandbox_flag` is enabled, which requires `projected-attachment`.
The sandbox packs the existing inspiral modes before NQC, constructs quaternions,
rotates to complete signed inertial modes, and projects them to observer strain.
`enable_sandbox_diagnostics_flag` enables the common-time frame, mode, and
polarization output described in [Waveform JAX PN
Generators](../../examples/waveform-jax-pn-generators.md). Generated `main` frees
the quaternion and Euler arrays. The ordinary stdout calculation still outputs
only unrotated `(2,2)` IMR strain. Full vector-spin/orbital coupling and
merger-ringdown frame continuation are not implemented by this sandbox.

Claim evidence:
- Claim: SEBOBv2's development sandbox requires projected attachment, rotates only the existing inspiral before NQC through quaternions and complete signed modes, and keeps ordinary stdout as unrotated `(2,2)` IMR strain; it implements neither full vector-spin/orbital coupling nor ringdown-frame continuation.
- Role: descriptive behavior
- Deciding authority: [sebobv2.py](../../../nrpy/examples/sebobv2.py), `validate_sandbox_flag`, `enable_sandbox_diagnostics_flag`, `generate_project`, and `register_CFunction_main_c`
- Corroboration: [sebobv2-projected-attachment.yml](../../../.github/workflows/sebobv2-projected-attachment.yml), `Check the PN-to-frame adapter and unchanged IMR output` compares sandbox-enabled and ordinary projected stdout byte for byte; [seobnr_precessing_frame_check.py](../../../nrpy/examples/tests/seobnr_precessing_frame_check.py) checks prescribed frames independently of the PN calculation.

### Project Assembly

Project assembly is explicit. `sebobv2.py` writes commondata-only
`set_CodeParameters*.h` parameter-access headers, registers
`commondata_struct_set_to_default`, emits the parfile/parser with waveform
command-line inputs, copies `spline_struct.h`, adds GSL and complex-number
includes to `BHaH_defines.h`, defines SEOBNR array index macros and mode
constants, registers the generated `main`, and constructs a Makefile with
`gsl-config --cflags` and `gsl-config --libs`. CI then builds current and
trusted SEOB/SEBOB executables and compares waveform outputs through the SEOB
consistency scripts.

## Sources

- [seobnrv5_aligned_spin_inspiral.py](../../../nrpy/examples/seobnrv5_aligned_spin_inspiral.py) - `register_CFunction_main_c`, `SEOBNRv5_aligned_spin_IMR_waveform`
- [sebobv2.py](../../../nrpy/examples/sebobv2.py) - `generate_project`, `register_CFunction_main_c`, `INSPIRAL_MODES`, `OUTPUT_MODES`, `validate_sandbox_flag`
- [SEOBNRv5_quasi_precessing_spin_coefficients.py](../../../nrpy/infrastructures/BHaH/seobnr/SEOBNRv5_quasi_precessing_spin_coefficients.py) - `register_CFunction_SEOBNRv5_quasi_precessing_spin_coefficients`
- [SEOBNRv5_quasi_precessing_spin_dynamics.py](../../../nrpy/infrastructures/BHaH/seobnr/dynamics/SEOBNRv5_quasi_precessing_spin_dynamics.py) - `register_CFunction_SEOBNRv5_quasi_precessing_spin_dynamics`, central selection, integration settings, retained values/slopes, stopping, and cleanup
- [SEOBNRv5_quasi_precessing_spin_sample.py](../../../nrpy/infrastructures/BHaH/seobnr/dynamics/SEOBNRv5_quasi_precessing_spin_sample.py) - `register_CFunction_SEOBNRv5_quasi_precessing_spin_sample`, `SEOBNRv5_spin_state`, raw natural-cubic and mean Hermite sampling, reconstruction, and domain rejection
- [SEOBNRv5_quasi_precessing_spin_angular_momentum.py](../../../nrpy/infrastructures/BHaH/seobnr/dynamics/SEOBNRv5_quasi_precessing_spin_angular_momentum.py) - `register_CFunction_SEOBNRv5_quasi_precessing_spin_angular_momentum`, reduced Eq. (65) on supplied state
- [SEOBNRv5_quasi_precessing_spin_equations.py](../../../nrpy/infrastructures/BHaH/seobnr/dynamics/SEOBNRv5_quasi_precessing_spin_equations.py) - `register_CFunction_SEOBNRv5_quasi_precessing_spin_equations`, raw default and locally normalized tangent mean-axis rates
- [SEOBNRv5_spin_evolution_equations.py](../../../nrpy/equations/seobnr/SEOBNRv5_spin_evolution_equations.py) - `SEOBNRv5_spin_evolution_equations.__init__`, normalized units, raw longitudinal rate, and mean tangency doctests
- [Khalil et al., arXiv:2303.18143v2](https://arxiv.org/abs/2303.18143v2) - Eqs. (64)-(66), (69), (71)-(72), and (86)-(88), mean-axis interpretation and distinct angular-momentum quantities
- [PNexp_EOMs.m](https://arxiv.org/src/2303.18143v2/anc/PNexp_EOMs.m) - `Notation`, `lNdotS1S2`, and `lNdot`
- [sebobv2_projected_attachment_check.py](../../../nrpy/examples/tests/sebobv2_projected_attachment_check.py) - `main`, `REFERENCE_SOURCE`, `read_waveform`, `compile_pn_tripwire`, `check_handoff`, `check_matching`
- [seobnr_spin_sampling_check.py](../../../nrpy/examples/tests/seobnr_spin_sampling_check.py) - `generate`, `HEADER`, `DRIVER`, `PROFILES`, `point_metrics`, `measure_output`, `bounds`, `check_rejection`, and `main`
- [SEOBNRv5_projected_attachment_reference.py](../../../nrpy/infrastructures/BHaH/seobnr/SEOBNRv5_projected_attachment_reference.py) - `register_CFunction_SEOBNRv5_projected_attachment_reference`, shared in-support sampler and separate earlier continuation
- [BHaH_defines_h.py](../../../nrpy/infrastructures/BHaH/BHaH_defines_h.py) - `register_BHaH_defines`, `_register_general_defines`, and `output_BHaH_defines_h`, registered type emission after `REAL`
- [SEOBNRv5_aligned_spin_initial_conditions_conservative.py](../../../nrpy/infrastructures/BHaH/seobnr/initial_conditions/SEOBNRv5_aligned_spin_initial_conditions_conservative.py) - `register_CFunction_SEOBNRv5_aligned_spin_initial_conditions_conservative`
- [root_finding_1d.py](../../../nrpy/infrastructures/BHaH/seobnr/utils/root_finding_1d.py) - `register_CFunction_root_finding_1d`
- [root_finding_multidimensional.py](../../../nrpy/infrastructures/BHaH/seobnr/utils/root_finding_multidimensional.py) - `register_CFunction_root_finding_multidimensional`
- [SEOBNRv5_aligned_spin_pa_integration.py](../../../nrpy/infrastructures/BHaH/seobnr/dynamics/SEOBNRv5_aligned_spin_pa_integration.py) - `register_CFunction_SEOBNRv5_aligned_spin_pa_integration`
- [SEOBNRv5_aligned_spin_ode_integration.py](../../../nrpy/infrastructures/BHaH/seobnr/dynamics/SEOBNRv5_aligned_spin_ode_integration.py) - `register_CFunction_SEOBNRv5_aligned_spin_ode_integration`
- [SEOBNRv5_aligned_spin_waveform_from_dynamics.py](../../../nrpy/infrastructures/BHaH/seobnr/inspiral_waveform/SEOBNRv5_aligned_spin_waveform_from_dynamics.py) - `register_CFunction_SEOBNRv5_aligned_spin_waveform_from_dynamics`
- [SEOBNRv5_aligned_spin_special_amplitude_coefficients.py](../../../nrpy/infrastructures/BHaH/seobnr/inspiral_waveform/SEOBNRv5_aligned_spin_special_amplitude_coefficients.py) - `register_Cfunction_SEOBNRv5_aligned_spin_special_amplitude_coefficients`
- [SEOBNRv5_aligned_spin_interpolate_modes.py](../../../nrpy/infrastructures/BHaH/seobnr/inspiral_waveform/SEOBNRv5_aligned_spin_interpolate_modes.py) - `register_CFunction_SEOBNRv5_aligned_spin_interpolate_modes`
- [SEOBNRv5_aligned_spin_IMR_waveform.py](../../../nrpy/infrastructures/BHaH/seobnr/SEOBNRv5_aligned_spin_IMR_waveform.py) - `register_CFunction_SEOBNRv5_aligned_spin_IMR_waveform`
- [SEBOBv2_IMR_waveform.py](../../../nrpy/infrastructures/BHaH/seobnr/SEBOBv2_IMR_waveform.py) - `register_CFunction_SEBOBv2_IMR_waveform`
- [BOB_v2_waveform_from_times.py](../../../nrpy/infrastructures/BHaH/seobnr/merger_waveform/BOB_v2_waveform_from_times.py) - `register_CFunction_BOB_v2_waveform_from_times`
- [BOB_v2_setup_peak_attachment.py](../../../nrpy/infrastructures/BHaH/seobnr/merger_waveform/BOB_v2_setup_peak_attachment.py) - `register_CFunction_BOB_v2_setup_peak_attachment`
- [SEBOBv2_NQC_corrections.py](../../../nrpy/infrastructures/BHaH/seobnr/nqc_corrections/SEBOBv2_NQC_corrections.py) - `register_CFunction_SEBOBv2_NQC_corrections`
- [SEOBNRv5_coprecessing_angles.py](../../../nrpy/infrastructures/BHaH/seobnr/SEOBNRv5_coprecessing_angles.py) - `register_CFunction_SEOBNRv5_coprecessing_frame`, `register_CFunction_SEOBNRv5_coprecessing_angles`
- [SEOBNRv5_coprecessing_rotations.py](../../../nrpy/infrastructures/BHaH/seobnr/SEOBNRv5_coprecessing_rotations.py) - `register_CFunction_SEOBNRv5_J_frame`, `register_CFunction_SEOBNRv5_coprecessing_rotations`
- [seobnr_precessing_frame_check.py](../../../nrpy/examples/tests/seobnr_precessing_frame_check.py) - `MODE_SELECTIONS`, `generate`, `DRIVER_BODY`, `DRIVER_HELPERS`, `Product.compare`, `check_storage`, `check_histories`, `check_seed_history`
- [sebobv2-projected-attachment.yml](../../../.github/workflows/sebobv2-projected-attachment.yml) - `Check the PN-to-frame adapter and unchanged IMR output`
- [spline_struct.h](../../../nrpy/infrastructures/BHaH/seobnr/spline_struct.h) - `spline_data`

## See Also

- Parent: [BHaH](index.md)
- Depends on: [Lifecycle And Project Assembly](lifecycle-and-project-assembly.md)
- Depends on: [SEOBNR And BOB](../../equations/seobnr/index.md)
- Depends on: [Precessing Dynamics](../../equations/seobnr/precessing-dynamics.md)
- Depends on: [Precessing Rotations And Ringdown](../../equations/seobnr/precessing-rotations-and-ringdown.md)
- Example: [Waveform JAX PN Generators](../../examples/waveform-jax-pn-generators.md)
- Validated by: [Generated Project CI](../../validation/generated-project-ci.md)
