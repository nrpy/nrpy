# SEOBNR Precessing Rotations And Ringdown

> Map the J basis, quaternion Wigner rotations, complete inertial modes, observer strain, and separate symbolic merger-ringdown quantities. · Status: confirmed
> Up: [SEOBNR And BOB](index.md)

## Summary

`SEOBNRv5_Coprecessing_Rotations` defines the final-angular-momentum basis,
quaternion Wigner rotations of co-precessing modes into complete signed inertial
modes, and observer harmonics. The generated time-based frame constructor and
PN inspiral adapter are described in [SEOBNR BOB Generated
Library](../../infrastructures/bhah/seobnr-bob-generated-library.md).
`SEOBNRv5_MergerRingdown_Quantities` separately defines symbolic post-merger Euler
angles, precession frequency, and J-frame to co-precessing-frame QNM frequencies.
Those expressions do not extend the SEBOBv2 inspiral rotation sandbox through
ringdown.

## Detail

### Bases And Quaternion Convention

`R_AB` maps components in basis B to components in basis A. Write
`B = R_IJ`, `Q = R_JP`, and `R_IP = B Q`. Scalar-first Hamilton quaternions
`q = (w,x,y,z)` act actively as `q v conjugate(q)`; consequently
`q_IP = q_IJ q_JP` in this order.

`j_frame` constructs `B` from nonzero `J_f = (J_f_x,J_f_y,J_f_z)`. Its columns
are `e1`, `e2`, and `e3`, where `e3 = J_f / |J_f|`. Project `e_x` onto the plane
normal to `e3` when `abs(e3_x) < 0.9`; otherwise project `e_y`. Normalize that
projection to obtain `e1`, then set `e2 = e3 cross e1`. The switch changes the
axial gauge at the chart boundary; it does not blend seed directions.
`j_frame_quaternion` represents this same basis without Z-Y-Z Euler extraction.
The generated calculation assumes a nonzero J with representable squared norm
and normalized components. Finite components alone are insufficient, and J=0
does not define a physical J frame.

Claim evidence:
- Claim: The rotation uses basis columns `B = R_IJ`, `Q = R_JP`, and Hamilton multiplication `q_IP = q_IJ q_JP`; the J basis projects `e_x` for `abs(e3_x) < 0.9` and `e_y` otherwise, with an axial-gauge change at the boundary. Generated evaluation requires nonzero J and representable normalization arithmetic.
- Role: descriptive behavior
- Deciding authority: [SEOBNRv5_coprecessing_rotations_quantities.py](../../../nrpy/equations/seobnr/SEOBNRv5_coprecessing_rotations_quantities.py), `j_frame`, `j_frame_quaternion`, and `SEOBNRv5_Coprecessing_Rotations.__init__`; [SEOBNRv5_coprecessing_rotations.py](../../../nrpy/infrastructures/BHaH/seobnr/SEOBNRv5_coprecessing_rotations.py), `register_CFunction_SEOBNRv5_J_frame`
- Corroboration: [seobnr_precessing_frame_check.py](../../../nrpy/examples/tests/seobnr_precessing_frame_check.py), `basis`, `proper_error`, and `check_points` compare Cartesian-axis and near-switch J bases, `BQ=I`, noncommuting rotations, and fixed physical rotations across J gauges.

### Complete Inertial Modes And Observer Strain

The default co-precessing input list is `(2,2)`, `(2,1)`, `(3,3)`, `(3,2)`,
`(4,4)`, `(4,3)`, and `(5,5)`. `modes` preserves a caller's input order. The
constructor rejects empty or duplicate lists and indices outside `l >= 2`,
`0 <= m <= l`. Missing co-precessing coefficients are zero. For positive m,
it supplies `hP[l,-m] = (-1)^l conjugate(hP[l,m])`; an explicitly selected
complex `m=0` coefficient is included once, with its imaginary part intact.
The default list omits `m=0`. Accepting such a coefficient does not provide a
physical `m=0` or memory-waveform model.

`inertial_modes` contains every `m=-l..l` for each selected degree, sorted by l
and then m. Thus the default inputs produce 32 inertial coefficients for
`l=2..5`, and a `(2,2)`-only input produces all five quadrupole coefficients.
The class computes `hI = D(BQ) hP` and imposes no negative-mode symmetry on
`hI`. `wigner_D_quaternion` evaluates a homogeneous polynomial of degree `2*l`
using `a = w - i*z` and `b = y + i*x`. Its convention is
`D[m,k](Rz(alpha) Ry(beta) Rz(gamma)) = exp(-i*m*alpha) d[m,k](beta) exp(-i*k*gamma)`.
The polynomial remains defined at Euler poles and is invariant under `q -> -q`
for integer l.

Claim evidence:
- Claim: The selected nonnegative co-precessing inputs, the implicit negative-m partners of positive-m inputs, and an optional complex `m=0` used once generate every signed inertial coefficient for the selected degrees in sorted order through `hI = D(BQ) hP`; no inertial symmetry or physical memory model is supplied.
- Role: descriptive behavior
- Deciding authority: [SEOBNRv5_coprecessing_rotations_quantities.py](../../../nrpy/equations/seobnr/SEOBNRv5_coprecessing_rotations_quantities.py), `SEOBNRv5_Coprecessing_Rotations.__init__` and `wigner_D_quaternion`
- Corroboration: [seobnr_precessing_frame_check.py](../../../nrpy/examples/tests/seobnr_precessing_frame_check.py), `MODE_SELECTIONS`, `lie_rotation`, `stf_reference`, and `check_points` compare default, `(2,2)`-only, and reordered complex-`m=0` inputs with independent Cartesian STF and angular-momentum matrix calculations.

`observer_harmonic` supplies
`{}_-2 Y_lm(iota,varphi_0) = sqrt((2*l+1)/(4*pi)) d[l,m,2](iota) exp(i*m*varphi_0)`.
The observer calculation sums these weights against the same complete `hI`:
`h_plus - i*h_cross = sum(hI[l,m] * {}_-2 Y_lm)`. The polarization basis is
`(e_theta,e_phi)`, including its azimuth-dependent limiting basis at either
observer pole. The cached `wigner_d_small_template` and `wigner_d_small` provide
the small-d factors. Actual mode rotation uses quaternions, not diagnostic Euler
angles.

Claim evidence:
- Claim: Observer strain is `h_plus - i*h_cross` obtained by projecting the complete signed `hI` onto spin-weight -2 harmonics in the `(e_theta,e_phi)` basis, with the supplied azimuth fixing the limiting polarization basis at the poles.
- Role: descriptive behavior
- Deciding authority: [SEOBNRv5_coprecessing_rotations_quantities.py](../../../nrpy/equations/seobnr/SEOBNRv5_coprecessing_rotations_quantities.py), `observer_harmonic`; [SEOBNRv5_coprecessing_rotations.py](../../../nrpy/infrastructures/BHaH/seobnr/SEOBNRv5_coprecessing_rotations.py), `register_CFunction_SEOBNRv5_coprecessing_rotations` and its generated `SEOBNRv5_observer_strain`
- Corroboration: [seobnr_precessing_frame_check.py](../../../nrpy/examples/tests/seobnr_precessing_frame_check.py), `stf_reference`, `Product.compare`, and `check_points` check complex strain, explicit harmonic signs, observer poles, and rigid source-observer covariance.

The symbolic outputs are `B`, `quat_IJ`, `quat_IP`, `hI`, and `harmonics`, with
`modes` and `inertial_modes` defining the coefficient orders. Intermediate
symbols let generated C evaluate the fixed J basis once per history, compose
each quaternion, and then evaluate the modes. Observer weights are evaluated
once per observer call. The [generated C interfaces and PN
adapter](../../infrastructures/bhah/seobnr-bob-generated-library.md#prescribed-frames-and-mode-rotation)
use these expressions directly.

Claim evidence:
- Claim: The symbolic class exposes `B`, `quat_IJ`, `quat_IP`, `hI`, and `harmonics`, with `modes` and `inertial_modes` defining coefficient order; generated C evaluates the fixed J basis once per history and observer weights once per observer call.
- Role: descriptive behavior
- Deciding authority: [SEOBNRv5_coprecessing_rotations_quantities.py](../../../nrpy/equations/seobnr/SEOBNRv5_coprecessing_rotations_quantities.py), `SEOBNRv5_Coprecessing_Rotations.__init__`; [SEOBNRv5_coprecessing_rotations.py](../../../nrpy/infrastructures/BHaH/seobnr/SEOBNRv5_coprecessing_rotations.py), `register_CFunction_SEOBNRv5_coprecessing_rotations`
- Corroboration: [seobnr_precessing_frame_check.py](../../../nrpy/examples/tests/seobnr_precessing_frame_check.py), `generate` and `DRIVER_BODY`, use these registrars and the declared input/output orders in compiled calculations.

### Separate Symbolic Merger-Ringdown Quantities

`SEOBNRv5_MergerRingdown_Quantities` starts from final spin and final orbital
angular-momentum symbols, stores the matching angles `alpha_match`,
`beta_match`, and `gamma_match`, and stores times `t` and `t_match`.
It computes `chi_f_dot_L_f` and uses no-branch coordinate-bound helpers to
select the prograde or retrograde precession-frequency expression. The selected
frequency is stored as `omega_prec`.

At `chi_f_dot_L_f == 0`, both strict branch masks vanish, so the current
expression selects `omega_prec = 0`.

The merger-ringdown class advances post-merger Euler angles as
`alpha_merger_RD`, `beta_merger_RD`, and `gamma_merger_RD`. It declares
J-frame QNM symbols for `(2,2)`, `(2,1)`, `(3,3)`, `(3,2)`, `(4,4)`, `(4,3)`,
and `(5,5)`, then stores co-precessing-frame QNM outputs with names such as
`omega_QNM_P_l2_m2`, `omega_QNM_P_l3_m3`, and `omega_QNM_P_l5_m5`.

These symbolic post-merger expressions remain separate from the SEBOBv2
inspiral adapter. That example rotates the existing projected-PN inspiral before
NQC; it implements neither full vector-spin/orbital coupling nor continuation
of the frame through merger-ringdown. Ordinary stdout remains the unrotated
`(2,2)` IMR waveform.

Claim evidence:
- Claim: `SEOBNRv5_MergerRingdown_Quantities` defines symbolic post-merger angles and QNM conversion, while SEBOBv2's quaternion sandbox covers only the projected-PN inspiral before NQC; full vector-spin/orbital coupling and ringdown-frame continuation are not implemented there.
- Role: descriptive behavior
- Deciding authority: [SEOBNRv5_merger_ringdown.py](../../../nrpy/equations/seobnr/SEOBNRv5_merger_ringdown.py), `SEOBNRv5_MergerRingdown_Quantities`; [sebobv2.py](../../../nrpy/examples/sebobv2.py), `generate_project` and `register_CFunction_main_c`
- Corroboration: [SEOBNRv5_coprecessing_angles.py](../../../nrpy/infrastructures/BHaH/seobnr/SEOBNRv5_coprecessing_angles.py), `register_CFunction_SEOBNRv5_coprecessing_angles` constructs only `nsteps_low + nsteps_fine` samples; the merger-ringdown `trusted_dict` covers symbolic expressions, not an attached generated precessing waveform.

### Validation Scope

The rotation module's doctests check J-basis identities, quaternion composition,
Wigner identities, harmonic signs, and mode ordering. Its `__main__` path sends
the default `quat_IP`, `hI`, and `harmonics`, plus explicit J-basis samples in
both seed charts, through `process_dictionary_of_expressions` and the sibling
`trusted_dict`. The merger-ringdown module validates its object state, including
post-merger angles, `omega_prec`, and J-frame/P-frame QNM frequencies, against
its own trusted dictionary.

`seobnr_precessing_frame_check.py` separately generates and executes the public
C frame constructor, mode rotation, and observer projection. Its analytic
histories check full rotations and axial phase, not only the image of `e_z`.
Independent Cartesian STF quadrupoles and 70-digit angular-momentum matrix
exponentials compare signed modes and strain. [Generated Project
CI](../../validation/generated-project-ci.md) describes the prescribed histories,
mode variants, storage checks, and sanitizer invocation. Its assertions concern
the prescribed-frame calculation under the tested sampling assumptions; they do
not validate PN dynamics or waveform accuracy against numerical relativity.

Claim evidence:
- Claim: The generated-C checker compares full prescribed frames, signed modes, and observer strain through the public functions using analytic histories and independent STF and angular-momentum calculations; its numerical scope excludes validation of PN dynamics and physical waveform accuracy.
- Role: descriptive behavior
- Deciding authority: [seobnr_precessing_frame_check.py](../../../nrpy/examples/tests/seobnr_precessing_frame_check.py), `generate`, `DRIVER_BODY`, `Product.compare`, `check_points`, `check_histories`, and `check_seed_history`
- Corroboration: [SEOBNRv5_coprecessing_angles.py](../../../nrpy/infrastructures/BHaH/seobnr/SEOBNRv5_coprecessing_angles.py), `register_CFunction_SEOBNRv5_coprecessing_frame`, accepts prescribed time and axis arrays without a PN-frequency input; its PN adapter is a separate function.

## Sources

- [SEOBNRv5_coprecessing_rotations_quantities.py](../../../nrpy/equations/seobnr/SEOBNRv5_coprecessing_rotations_quantities.py) - `SEOBNRv5_Coprecessing_Rotations`, `j_frame`, `j_frame_quaternion`, `wigner_D_quaternion`, `wigner_d_small`, `observer_harmonic`, `__main__`
- [SEOBNRv5_coprecessing_angles.py](../../../nrpy/infrastructures/BHaH/seobnr/SEOBNRv5_coprecessing_angles.py) - `register_CFunction_SEOBNRv5_coprecessing_frame`, `register_CFunction_SEOBNRv5_coprecessing_angles`
- [SEOBNRv5_coprecessing_rotations.py](../../../nrpy/infrastructures/BHaH/seobnr/SEOBNRv5_coprecessing_rotations.py) - `register_CFunction_SEOBNRv5_J_frame`, `register_CFunction_SEOBNRv5_coprecessing_rotations`
- [sebobv2.py](../../../nrpy/examples/sebobv2.py) - `generate_project`, `register_CFunction_main_c`
- [seobnr_precessing_frame_check.py](../../../nrpy/examples/tests/seobnr_precessing_frame_check.py) - `MODE_SELECTIONS`, `generate`, `DRIVER_BODY`, `basis`, `lie_rotation`, `stf_reference`, `Product.compare`, `check_points`, `check_histories`, `check_seed_history`
- [SEOBNRv5_merger_ringdown.py](../../../nrpy/equations/seobnr/SEOBNRv5_merger_ringdown.py) - `SEOBNRv5_MergerRingdown_Quantities`, `chi_f_dot_L_f`, `omega_prec`, `alpha_merger_RD`
- [SEOBNRv5_coprecessing_rotations_quantities.py](../../../nrpy/equations/seobnr/tests/SEOBNRv5_coprecessing_rotations_quantities.py) - `trusted_dict`
- [SEOBNRv5_merger_ringdown.py](../../../nrpy/equations/seobnr/tests/SEOBNRv5_merger_ringdown.py) - `trusted_dict`
- [Min_Max_and_Piecewise_Expressions.py](../../../nrpy/equations/grhd/Min_Max_and_Piecewise_Expressions.py) - `coord_greater_bound`, `coord_less_bound`
- [SEOBNRv5PHM paper landing page](https://arxiv.org/abs/2303.18046) - background orientation only; cited rotation/ringdown equations have no exact revision mapping here

## See Also

- Parent: [SEOBNR And BOB](index.md)
- Depends on: [Aligned-Spin Waveforms](aligned-spin-waveforms.md)
- See also: [Precessing Dynamics](precessing-dynamics.md)
- See also: [BOB Waveforms](bob-waveforms.md)
- Depends on: [Geometry And Special-Function Support](../geometry-and-special-function-support.md)
- See also: [Trusted Expression Pipeline](../trusted-expression-pipeline.md)
- See also: [SEOBNR BOB Generated Library](../../infrastructures/bhah/seobnr-bob-generated-library.md)
- Example: [Waveform JAX PN Generators](../../examples/waveform-jax-pn-generators.md)
- Validated by: [Generated Project CI](../../validation/generated-project-ci.md)
