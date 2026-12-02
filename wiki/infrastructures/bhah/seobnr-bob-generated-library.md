# SEOBNR BOB Generated Library

> BHaH generated C library flow for SEOBNRv5, BOB, and SEBOBv2 waveforms. · Status: confirmed
> Up: [BHaH](index.md)

## Summary

The BHaH SEOBNR/BOB modules generate C functions for GSL root finding, orbital
and spin evolution, waveform interpolation, NQC, ringdown, and rotations.
Headers define `commondata` arrays; a GSL-linked Makefile builds the executable.

## Detail

### Initial Conditions And Post-Adiabatic/ODE Dynamics

Generated `main` initializes/parses `commondata`, computes coefficients and
initial conditions, integrates dynamics, generates modes, applies NQC, assembles
IMR strain, and frees arrays. Projected SEBOBv2 adds PN spins after coefficient
initialization. Both
[SEBOBv2 configurations](../../examples/waveform-jax-pn-generators.md#sebobv2-generation-and-runtime-inputs)
use aligned-spin orbital kernels; projected generation prepares a `10M`
reference after orbital integration and before special-amplitude coefficients.

Evidence (descriptive behavior): `sebobv2.py::generate_project`, `register_CFunction_main_c`.

Conservative initial conditions seed `r`, `pphi` from `initial_omega` for
GSL multiroot. The residual is `dHreal_dr_circ` and
`dHreal_dpphi_circ - initial_omega`; the derivative-based solver uses the
circular Hessian as its Jacobian. The dissipative radial-momentum condition
uses `dLdr = -dHreal_dr_dr/dHreal_dr_dpphi` and
`rdot_dyn = xi*dHreal_dprstar`, with the [canonical normalization](../../equations/seobnr/aligned-spin-hamiltonian.md#energy-and-canonical-derivatives).

Evidence (descriptive behavior): `SEOBNRv5_aligned_spin_Hamiltonian_circular_orbit.py`; `SEOBNRv5_aligned_spin_Hamiltonian_circular_orbit_dRHS.py`; `SEOBNRv5_aligned_spin_radial_momentum_condition.py`.

Post-adiabatic integration sets
`final_r = max(10, (2.7 + chi_eff*(1-4*nu))*r_ISCO)`. For
`initial_r <= final_r`, it sets dissipative `prstar` at the conservative
`r`, `pphi`, calls ODE integration, and returns without a PA stage or time
offset. Otherwise alternating one-dimensional solves update `pphi` and
`prstar` on a radial grid; radial differentiation and integration supply time
and phase before joining the ODE trajectory. The ODE uses
`gsl_odeiv2_step_rk8pd`, adaptive control, merger-side stopping, and spline
peak refinement. Augmented arrays are `dynamics_low`, `dynamics_fine`, and
`dynamics_raw`.

Evidence (descriptive behavior): `SEOBNRv5_aligned_spin_pa_integration.py::register_CFunction_SEOBNRv5_aligned_spin_pa_integration`; `SEOBNRv5_aligned_spin_ode_integration.py::register_CFunction_SEOBNRv5_aligned_spin_ode_integration`.

### Inspiral Modes, Resampling, And IMR/NQC Assembly

Stored dynamics supply `waveform_low`/`waveform_fine` through `IDX_WF` and
`STRAIN22` through `STRAIN55`; see the [inspiral/IMR mode lists](../../examples/waveform-jax-pn-generators.md#inspiral-rotation-sandbox).

Before waveform generation, special-amplitude coefficients use cubic splines
of fine dynamics and attachment data. For `(2,1)`, `(4,3)`, `(5,5)`, they
evaluate `rho`, `h` with zero coefficients, form `K = |h|/|rho|`, and choose
`c_21`, `c_43`, `c_55` to match the floored NR-fit amplitudes. Equal masses
(`fabs(delta) <= 1e-14`) and exact `chiA = 0` give `0/0`; throughout
`fabs(chiA) < 1e-14` in that branch, the routine skips these divisions and
leaves the coefficients zero. The selected equal-mass factors do not use them,
even if `chiA` is slightly nonzero. Odd-mode data remain in the inspiral
arrays; unused `waveform_IMR` slots say nothing about those modes.

Evidence (descriptive behavior): `SEOBNRv5_aligned_spin_special_amplitude_coefficients.py::c_21`, `c_43`, `c_55`.

Both IMR routines convert input `dt` to geometric `dT` and call
`SEOBNRv5_aligned_spin_interpolate_modes`. Cubic resampling of `(2,2)` uses
`t_first + i*dT`, with `n = floor((t_last-t_first)/dT)+1`; a final time
rounded past `t_last` is set to `t_last`. `idx_match` is the last resampled
index at or before `t_attach`, capped at `n-2`. Only `0..idx_match` is copied
into IMR inspiral; ringdown follows `t_match = time[idx_match]` at
`t_match + (i+1)*dT`. Spacing is uniform up to roundoff.

Evidence (descriptive behavior): `SEOBNRv5_aligned_spin_interpolate_modes.py`; `SEOBNRv5_aligned_spin_IMR_waveform.py`; `SEBOBv2_IMR_waveform.py`.

The final resampled point still affects ringdown. At `idx_match = n-2`, both
BOB branches take `phase_match = h22_phase_new[idx_match+1]`, and the aligned
routine takes the phase sign from the difference with `h22_phase_new[idx_match]`.
The native SEOBNRv5 attachment spline covers `max(idx_match,5)-5` through
`min(n,idx_match+5)-1`, including the endpoint when `idx_match >= n-5`.
Endpoint adjustment therefore changes these ringdowns only by roundoff.
`commondata_io`, when requested, also writes that point in `waveform_inspiral`
to `commondata.bin`.

Evidence (descriptive behavior): `SEOBNRv5_aligned_spin_IMR_waveform.py::register_CFunction_SEOBNRv5_aligned_spin_IMR_waveform`; `SEBOBv2_IMR_waveform.py::register_CFunction_SEBOBv2_IMR_waveform`.

The aligned routine selects native SEOBNRv5 or BOB ringdown at generation.
SEBOBv2 calls `BOB_v2_waveform_from_times`, which evaluates amplitude and
wrapped phase, unwraps it, and zero-references phase at the first ringdown
sample before IMR concatenation.

### Projected-Spin Attachment And NQC Corrections

`SEOBNRv5_projected_attachment_reference` stores the `10M` orbital and spin
state, continuing the initialized EOB equations and PN spins backward if needed.
Generation argument `enable_projected_attachment` selects special-amplitude
use of this state for remnant quantities, PN projections at the ISCO for
`Delta_t`, and attachment projections for internal `chi1`, `chi2`. That
function registers and sets internal `projected_attachment_active`; NQC reads
it to preserve prepared `t_attach` or locate aligned attachment from
`r_ISCO`, `Delta_t`. Neither this state nor the function's local
`use_projected_attachment` constant is a parfile input.

Evidence (descriptive behavior): `SEOBNRv5_projected_attachment_reference.py`; `SEOBNRv5_aligned_spin_special_amplitude_coefficients.py`; `SEBOBv2_NQC_corrections.py`.

NQC allocates basis, radius, frequency, amplitude, and phase arrays, configures
BOB peak data, builds cropped attachment splines, solves GSL amplitude/phase
systems, and corrects low/fine inspiral samples. `BOB_v2_setup_peak_attachment`
registers internal `t_p_BOB` for both configurations and sets it from
`t_attach` and the news-to-strain peak lag.

Evidence (descriptive behavior): `SEBOBv2_NQC_corrections.py::register_CFunction_SEBOBv2_NQC_corrections`; `BOB_v2_setup_peak_attachment.py::register_CFunction_BOB_v2_setup_peak_attachment`.

### PN Evolution And Frequency Sampling

`register_CFunction_SEOBNRv5_quasi_precessing_spin_dynamics` centrally registers
the RHS, angular-momentum evaluator, sampler, integrator, and cleanup.
Generation defaults are `enable_mean_axis=False`, `ode_atol=1e-12`,
`ode_rtol=1e-11`, `initial_step_divisor=5.0`; the requested initial step is
`2*pi/(initial_omega*initial_step_divisor)`, subject to adaptive GSL reduction.
Coefficient initialization supplies `m1=q/(1+q)`, `m2=1/(1+q)`.
[Precessing Dynamics](../../equations/seobnr/precessing-dynamics.md) defines PN
units, raw longitudinal motion, tangent mean-axis rates, and reduced `Q_65`.

RK8PD starts at axis `e_z` and supplied `chi_A`. Mean generation normalizes a
local axis for tangent/spin/chirp rates without overwriting the ODE state in
RHS evaluation or storage. Direct RHS registration also defaults to raw.

Evidence (descriptive behavior): `SEOBNRv5_quasi_precessing_spin_dynamics.py::register_CFunction_SEOBNRv5_quasi_precessing_spin_dynamics`; `SEOBNRv5_quasi_precessing_spin_equations.py::register_CFunction_SEOBNRv5_quasi_precessing_spin_equations`.

Both variants retain 16 GSL natural-cubic series on common accepted frequency
knots: four projections, six spin components, three normalized `lnhat`
components, and three reduced `L` components. Raw generation evaluates `L`
before normalizing stored `lnhat`; sampling returns all spline values
literally. Interpolated dot products need not equal interpolated projections,
and interpolated raw-control `lnhat` need not be unit.

Mean generation evaluates stored `L` on the normalized axis and adds
`spin_domega[9*k + 0..8]` at each retained knot: axis, `chi1`, then `chi2`
rates divided by `omega_dot`. Slopes use stored unit axes and accepted spins
after final-knot removal. Its `L` and projection series are derived diagnostics;
the nine vector series supply common interpolation values. `spin_domega` is
initialized to `NULL` and unallocated in raw generation.

Evidence (descriptive behavior): `SEOBNRv5_quasi_precessing_spin_dynamics.py::spline_names`, `spin_domega`; `SEOBNRv5_quasi_precessing_spin_sample.py::enable_mean_axis`.

### Shared Spin-State Sampler And Cleanup

The sampler registers a value type in `BHaH_defines.h` after `REAL`:

```c
typedef struct {
  REAL chi1[3], chi2[3], lnhat[3], L[3];
  REAL chi1_lnhat, chi2_lnhat, chi1_l, chi2_l;
} SEOBNRv5_spin_state;

void SEOBNRv5_quasi_precessing_spin_sample(
    commondata_struct *restrict commondata, const REAL omega,
    SEOBNRv5_spin_state *restrict spin);
```

`spline_struct.h` defines only GSL `spline_data`. `spin->L = Q_65/(M*mu)`;
physical total-mass-unit angular momentum is `nu*spin->L`. Calls update
`commondata` interpolation accelerators.

Evidence (descriptive behavior): `SEOBNRv5_quasi_precessing_spin_sample.py::SEOBNRv5_spin_state`; `BHaH_defines_h.py::output_BHaH_defines_h`; `spline_struct.h::spline_data`.

Mean sampling selects four consecutive retained knots containing the enclosing
interval, shifting at the endpoints or using all initialized knots if fewer.
One value-and-slope Hermite polynomial per vector component uses common nodes
and weights for all nine components; degree is at most seven (`2*N-1` for
`N` knots). Offsets are centered on the query and scaled by interval width,
with slope weights restoring that width. For smooth components and exact
values/slopes, four-knot value error is eighth order in stencil span.

Only the returned axis is normalized. Eq. (65) `L` and both projection
families use those same sampled spins, axis, and query frequency. Spins are
not renormalized, including zero-spin inputs; magnitudes retain numerical error.

Evidence (descriptive behavior): `SEOBNRv5_quasi_precessing_spin_sample.py::register_CFunction_SEOBNRv5_quasi_precessing_spin_sample`; `SEOBNRv5_quasi_precessing_spin_angular_momentum.py::register_CFunction_SEOBNRv5_quasi_precessing_spin_angular_momentum`.

Mean sampling assumes initialized shared arrays with at least two strictly
increasing, numerically resolved frequency knots, nonzero `omega_dot` at slope
knots, finite nonzero interpolated axis and reconstructed `L`, and representable
arithmetic. It explicitly rejects nonfinite or out-of-support `omega` with its
named diagnostic and `EXIT_FAILURE`; both exact endpoints are allowed, without
clamping or extrapolation. Raw sampling retains direct GSL calls and caller
support assumptions.

Evidence (descriptive behavior): `SEOBNRv5_quasi_precessing_spin_sample.py::enable_mean_axis` frequency check.

PN stops include superluminal `v`, decreasing frequency, an increment below
`1e-9` at `r = omega**(-2/3) < 6`, or `omega > 0.35`, subject to the time
ceiling. Frequency-peak/tiny-increment stops or a final time increment below
`1e-12` remove the last sample. Thus `omega_spin_max` is step-dependent, not
a solved event frequency. `SEOBNRv5_quasi_precessing_spin_dynamics_free` frees
all spline/accelerator and slope storage and resets pointers to `NULL`.
Release live PN allocations before reintegration; projected `main` calls this
cleanup. Numerical assertions are defined by the [PN checker](../../validation/generated-project-ci.md#pn-spin-sampling-checker).

Evidence (descriptive behavior): `SEOBNRv5_quasi_precessing_spin_dynamics.py::SEOBNRv5_quasi_precessing_spin_dynamics_free`; `sebobv2.py::register_CFunction_main_c`.

### Prescribed Frames And Mode Rotation

`register_CFunction_SEOBNRv5_coprecessing_frame` emits

```c
int SEOBNRv5_coprecessing_frame(
    const size_t nsteps, const REAL *restrict time_array,
    const REAL *restrict axis_x_array, const REAL *restrict axis_y_array,
    const REAL *restrict axis_z_array, const REAL initial_quaternion[4],
    REAL *restrict quaternion_array);
```

Inputs are `t/M`, unit J-frame axes, and a unit scalar-first Hamilton quaternion
mapping `e_z` to the first axis and fixing axial gauge. Output is sample-major
`(w,x,y,z)` at `4*i..4*i+3`. Shorter-arc neighbor transport seeds two axial
corrections from not-a-knot time-spline differentiation/integration. A constant
right rotation restores initial gauge; consecutive signs are continuous.
Below four samples, zero spline second derivatives give piecewise-linear
knots. No frequency is input.

Times must be finite, strictly increasing, and numerically resolved; axes must
be finite unit vectors with resolved, nonantipodal neighbors and representable
intermediates. Status does not validate those assumptions. Zero samples access
no arrays and return 0. Allocation failure or size overflow returns 1, frees
workspace, and leaves output untouched; success returns 0.

Evidence (descriptive behavior): `SEOBNRv5_coprecessing_angles.py::register_CFunction_SEOBNRv5_coprecessing_frame`.

Separately register `SEOBNRv5_J_frame(J_f_x,J_f_y,J_f_z,B)` for `B[3][3]`.
`register_CFunction_SEOBNRv5_coprecessing_rotations(modes=...)` emits
`SEOBNRv5_coprecessing_rotations(nsteps,J_f_x,J_f_y,J_f_z,quat_JP_array,hP_array,hI_array)`
and `SEOBNRv5_observer_strain(nsteps,iota,varphi_0,hI_array,h_plus_I_array,h_cross_I_array)`.
Complex arrays are caller-allocated, sample-major, without time columns, and
distinct from `IDX_WF`. `hP` follows selected input order; `hI` follows full
signed l,m order (default strides seven and 32; `(2,2)` alone gives one and
five). [Rotation conventions](../../equations/seobnr/precessing-rotations-and-ringdown.md#complete-inertial-modes-and-observer-strain)
define composition, implicit partners, complex `m=0`, and observer strain.

Evidence (descriptive behavior): `SEOBNRv5_coprecessing_rotations.py::register_CFunction_SEOBNRv5_J_frame`, `register_CFunction_SEOBNRv5_coprecessing_rotations`.

### PN Inspiral Adapter And Project Assembly

Angles, projected reference, and special-amplitude functions use the shared
spin sampler, retaining caller-side support checks, near-boundary adjustments,
and axis normalization. The reference's earlier PN continuation is separate
from in-support sampling. The optional raw-spline diagnostic dump bypasses the
sampler. SEBOBv2 registers raw PN defaults only for projected attachment; the
mean option is available through registrars, without another waveform CLI choice.

Evidence (descriptive behavior): `SEOBNRv5_coprecessing_angles.py`; `SEOBNRv5_projected_attachment_reference.py`; `SEOBNRv5_aligned_spin_special_amplitude_coefficients.py`; `sebobv2.py::generate_project`.

The PN adapter requires separate frame and J-basis registration. On low-plus-fine
inspiral samples it queries spins by orbital frequency, fixes J at attachment,
transforms axes into J, then constructs frames in time. Initial gauge is
`Q0 = B^T J_frame(LN_I(0))`, giving `R_IP(0)=I` when `LN_I(0)=e_z`.
Internal `quat_JP` holds four components per `nsteps_low+nsteps_fine` sample;
`alpha_JP`, `beta_JP`, `gamma_JP` are diagnostic Z-Y-Z arrays. Repeated calls
replace them. The existing J-norm `<1e-15` fallback to `e_z` does not establish
a physical frame for transitional precession at J=0.

Evidence (descriptive behavior): `SEOBNRv5_coprecessing_angles.py::register_CFunction_SEOBNRv5_coprecessing_angles`.

The [sandbox](../../examples/waveform-jax-pn-generators.md#inspiral-rotation-sandbox)
uses the adapter before NQC; `main` frees quaternion/Euler arrays. Emission
writes commondata-only `set_CodeParameters*.h`, defaults, selected parfile/parser,
`spline_struct.h`, GSL/complex includes and mode macros in `BHaH_defines.h`,
`main`, and Makefile flags from `gsl-config --cflags`/`--libs`.

## Sources

- [Aligned generator](../../../nrpy/examples/seobnrv5_aligned_spin_inspiral.py) - main registration
- [sebobv2.py](../../../nrpy/examples/sebobv2.py) - `generate_project`, `register_CFunction_main_c`
- [Spin coefficients](../../../nrpy/infrastructures/BHaH/seobnr/SEOBNRv5_quasi_precessing_spin_coefficients.py) - normalized masses
- [Projected reference](../../../nrpy/infrastructures/BHaH/seobnr/SEOBNRv5_projected_attachment_reference.py) - `10M` state
- [Conservative initial conditions](../../../nrpy/infrastructures/BHaH/seobnr/initial_conditions/SEOBNRv5_aligned_spin_initial_conditions_conservative.py) - GSL setup
- [Circular residual](../../../nrpy/infrastructures/BHaH/seobnr/initial_conditions/SEOBNRv5_aligned_spin_Hamiltonian_circular_orbit.py)
- [Circular Jacobian](../../../nrpy/infrastructures/BHaH/seobnr/initial_conditions/SEOBNRv5_aligned_spin_Hamiltonian_circular_orbit_dRHS.py)
- [Radial-momentum condition](../../../nrpy/infrastructures/BHaH/seobnr/initial_conditions/SEOBNRv5_aligned_spin_radial_momentum_condition.py)
- [PA integration](../../../nrpy/infrastructures/BHaH/seobnr/dynamics/SEOBNRv5_aligned_spin_pa_integration.py)
- [Orbital ODE integration](../../../nrpy/infrastructures/BHaH/seobnr/dynamics/SEOBNRv5_aligned_spin_ode_integration.py)
- [Inspiral from dynamics](../../../nrpy/infrastructures/BHaH/seobnr/inspiral_waveform/SEOBNRv5_aligned_spin_waveform_from_dynamics.py)
- [Special-amplitude coefficients](../../../nrpy/infrastructures/BHaH/seobnr/inspiral_waveform/SEOBNRv5_aligned_spin_special_amplitude_coefficients.py)
- [Inspiral resampling](../../../nrpy/infrastructures/BHaH/seobnr/inspiral_waveform/SEOBNRv5_aligned_spin_interpolate_modes.py)
- [Aligned IMR](../../../nrpy/infrastructures/BHaH/seobnr/SEOBNRv5_aligned_spin_IMR_waveform.py)
- [SEBOBv2 IMR](../../../nrpy/infrastructures/BHaH/seobnr/SEBOBv2_IMR_waveform.py)
- [BOBv2 ringdown](../../../nrpy/infrastructures/BHaH/seobnr/merger_waveform/BOB_v2_waveform_from_times.py)
- [BOBv2 peak attachment](../../../nrpy/infrastructures/BHaH/seobnr/merger_waveform/BOB_v2_setup_peak_attachment.py)
- [SEBOBv2 NQC](../../../nrpy/infrastructures/BHaH/seobnr/nqc_corrections/SEBOBv2_NQC_corrections.py)
- [PN dynamics](../../../nrpy/infrastructures/BHaH/seobnr/dynamics/SEOBNRv5_quasi_precessing_spin_dynamics.py) - central registration, knots, slopes, stopping, cleanup
- [PN RHS](../../../nrpy/infrastructures/BHaH/seobnr/dynamics/SEOBNRv5_quasi_precessing_spin_equations.py) - raw and mean
- [Spin sampler](../../../nrpy/infrastructures/BHaH/seobnr/dynamics/SEOBNRv5_quasi_precessing_spin_sample.py) - type, splines, Hermite reconstruction
- [PN angular momentum](../../../nrpy/infrastructures/BHaH/seobnr/dynamics/SEOBNRv5_quasi_precessing_spin_angular_momentum.py) - reduced Eq. (65)
- [BHaH_defines_h.py](../../../nrpy/infrastructures/BHaH/BHaH_defines_h.py) - type emission after `REAL`
- [Frame constructor and PN adapter](../../../nrpy/infrastructures/BHaH/seobnr/SEOBNRv5_coprecessing_angles.py)
- [J-basis, mode, and observer registrars](../../../nrpy/infrastructures/BHaH/seobnr/SEOBNRv5_coprecessing_rotations.py)
- [spline_struct.h](../../../nrpy/infrastructures/BHaH/seobnr/spline_struct.h) - `spline_data`

## See Also

- See also: [Project Assembly, main.c, And Makefile Emission](lifecycle-and-project-assembly.md)
- Depends on: [SEOBNR And BOB](../../equations/seobnr/index.md)
- Validated by: [Generated Project CI](../../validation/generated-project-ci.md)
