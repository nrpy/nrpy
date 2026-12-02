# SEOBNR Precessing Rotations And Ringdown

> J-frame gauge, quaternion Wigner rotations, signed inertial modes, observer strain, and separate merger-ringdown quantities. · Status: contested
> Up: [SEOBNR And BOB](index.md)

## Summary

`SEOBNRv5_Coprecessing_Rotations` constructs a final-angular-momentum basis,
quaternion Wigner rotations into complete signed inertial modes, and observer
harmonics. `SEOBNRv5_MergerRingdown_Quantities` separately constructs post-merger
Euler angles and QNM shifts. Its `omega_prec` coordinate weights remain
contested near zero ([CONTR-0020](../../contradictions.md#contr-0020)); the
inspiral quaternion calculation does not resolve that defect or continue the
frame through ringdown.

## Detail

### Bases And Quaternion Convention

`R_AB` maps B components into A components. Write `B = R_IJ`, `Q = R_JP`,
and `R_IP = B Q`. Scalar-first Hamilton quaternions `(w,x,y,z)` act actively
as `q v conjugate(q)`, so `q_IP = q_IJ*q_JP` in that order.

`j_frame` takes nonzero `J_f = (J_f_x,J_f_y,J_f_z)` and returns basis
columns `(e1,e2,e3)`, with `e3 = J_f/|J_f|`. It projects `e_x` perpendicular
to `e3` when `abs(e3_x) < 0.9`, otherwise `e_y`; normalizes the projection
to get `e1`; and sets `e2 = e3 cross e1`. The chart switch changes axial
gauge without blending seeds. `j_frame_quaternion` represents the same basis
without Z-Y-Z extraction. Generated evaluation requires a nonzero J with
representable squared norm and normalized components; finite components alone
are insufficient. J=0 defines no physical J frame.

Evidence (descriptive behavior): `seobnr/SEOBNRv5_coprecessing_rotations_quantities.py::j_frame`, `j_frame_quaternion`, `SEOBNRv5_Coprecessing_Rotations`.

### Complete Inertial Modes And Observer Strain

The default nonnegative co-precessing inputs are `(2,2)`, `(2,1)`, `(3,3)`,
`(3,2)`, `(4,4)`, `(4,3)`, `(5,5)`. `modes` preserves caller order; the
constructor rejects empty or duplicate lists and indices outside `l >= 2`,
`0 <= m <= l`. Missing coefficients are zero. Positive m supplies
`hP[l,-m] = (-1)^l conjugate(hP[l,m])`; an explicitly selected complex
`m=0` is included once with its imaginary part intact. The default omits it;
acceptance does not provide a physical memory-waveform model.

`inertial_modes` includes every `m=-l..l` for each selected degree, sorted by
l then m: 32 coefficients for default `l=2..5`, or five for `(2,2)` alone.
The class computes `hI = D(BQ) hP` without imposing negative-mode symmetry on
`hI`. `wigner_D_quaternion` is homogeneous of degree `2*l` in the quaternion,
using `a = w-i*z`, `b = y+i*x`, with convention

```text
D[m,k](Rz(alpha) Ry(beta) Rz(gamma))
    = exp(-i*m*alpha) d[m,k](beta) exp(-i*k*gamma).
```

It is defined at Euler poles and invariant under `q -> -q` for integer l.

Evidence (descriptive behavior): `seobnr/SEOBNRv5_coprecessing_rotations_quantities.py::SEOBNRv5_Coprecessing_Rotations.__init__`, `wigner_D_quaternion`.

`observer_harmonic` gives
`{}_-2 Y_lm(iota,varphi_0) = sqrt((2*l+1)/(4*pi))*d[l,m,2](iota)*exp(i*m*varphi_0)`.
Observer strain sums those weights against the same complete signed modes:
`h = h_plus - i*h_cross = sum(hI[l,m] * {}_-2 Y_lm)`. Its polarization basis
is `(e_theta,e_phi)`, with the supplied azimuth fixing the limiting basis at
either observer pole. `wigner_d_small_template` and `wigner_d_small` supply
the small-d factors; mode rotation itself uses quaternions.

Evidence (descriptive behavior): `seobnr/SEOBNRv5_coprecessing_rotations_quantities.py::observer_harmonic`; `SEOBNRv5_coprecessing_rotations.py::register_CFunction_SEOBNRv5_coprecessing_rotations`.

The symbolic outputs are `B`, `quat_IJ`, `quat_IP`, `hI`, and `harmonics`;
`modes` and `inertial_modes` specify coefficient orders. Intermediate symbols
allow generated C to evaluate the fixed J basis once per history and harmonics
once per observer call. The [time-based C interfaces and PN adapter](../../infrastructures/bhah/seobnr-bob-generated-library.md#prescribed-frames-and-mode-rotation)
use these expressions directly.

Evidence (descriptive behavior): `seobnr/SEOBNRv5_coprecessing_rotations_quantities.py::SEOBNRv5_Coprecessing_Rotations`; `SEOBNRv5_coprecessing_rotations.py::register_CFunction_SEOBNRv5_coprecessing_rotations`.

### Merger-Ringdown Precession Frequency And QNM Shifts

`SEOBNRv5_MergerRingdown_Quantities` starts from final spin and final orbital
angular-momentum symbols, stores the matching angles `alpha_match`,
`beta_match`, and `gamma_match`, and stores times `t` and `t_match`.
It computes `chi_f_dot_L_f` and combines the prograde and retrograde
precession frequencies using `coord_greater_bound` and `coord_less_bound`, with
`nrpyAbs` replaced by `Abs`. These helpers provide fractional weights rather
than exact branch selection. Let `d = chi_f_dot_L_f` and
`epsilon = TINYDOUBLE > 0`. Away from singular points, positive `d` multiplies
the prograde frequency by `d/(d+epsilon)`, while negative `d` multiplies the
retrograde frequency by `d/(d-epsilon)`. At `d = ±epsilon/2`, the active
frequency is reduced to one third. At `d = ±epsilon`, the inactive term has a
zero denominator. The resulting `omega_prec` feeds the Euler angles and QNM
frequency shifts below.

At `d=0`, both strict weights vanish and `omega_prec=0` for positive `epsilon`.

Claim status: contested; contradiction: CONTR-0020.
See [CONTR-0020](../../contradictions.md#contr-0020).

Evidence (descriptive behavior): `seobnr/SEOBNRv5_merger_ringdown.py::SEOBNRv5_MergerRingdown_Quantities.__init__`; `grhd/Min_Max_and_Piecewise_Expressions.py::coord_greater_bound` and `coord_less_bound`.

The merger-ringdown class advances post-merger Euler angles as
`alpha_merger_RD`, `beta_merger_RD`, and `gamma_merger_RD`. It declares
J-frame QNM symbols for `(2,2)`, `(2,1)`, `(3,3)`, `(3,2)`, `(4,4)`, `(4,3)`,
and `(5,5)`, then stores co-precessing-frame QNM outputs with names such as
`omega_QNM_P_l2_m2`, `omega_QNM_P_l3_m3`, and `omega_QNM_P_l5_m5`.

These symbolic ringdown expressions are separate from the SEBOBv2
[inspiral sandbox](../../examples/waveform-jax-pn-generators.md#inspiral-rotation-sandbox),
which rotates the projected inspiral before NQC and leaves ordinary stdout as
unrotated `(2,2)` IMR strain. That calculation implements neither full
vector-spin/orbital coupling nor ringdown-frame continuation.

### Expression And Generated-C Checks

Rotation doctests check J-basis identities, quaternion composition, Wigner
identities, harmonic signs, and mode ordering. Its script entry point compares
default `quat_IP`, `hI`, `harmonics`, and J-basis samples in both charts with
the sibling `trusted_dict`. The merger-ringdown script separately compares
post-merger angles, `omega_prec`, and J/P QNM frequencies with its dictionary;
that comparison does not resolve the shifted-weight defect.

Evidence (descriptive behavior): `seobnr/SEOBNRv5_coprecessing_rotations_quantities.py::__main__`; `seobnr/SEOBNRv5_merger_ringdown.py::__main__`.

The [prescribed-frame checker](../../validation/generated-project-ci.md#prescribed-frame-checker)
tests the public generated C functions with analytic full-frame histories and
independent Cartesian STF and angular-momentum matrix calculations. Its scope
is frame construction, signed modes, and strain under the tested sampling
assumptions, not PN dynamics or numerical-relativity waveform accuracy.

## Sources

- [SEOBNRv5_coprecessing_rotations_quantities.py](../../../nrpy/equations/seobnr/SEOBNRv5_coprecessing_rotations_quantities.py) - `SEOBNRv5_Coprecessing_Rotations`, `j_frame`, `j_frame_quaternion`, `wigner_D_quaternion`, `wigner_d_small_template`, `wigner_d_small`, `observer_harmonic`, `__main__`
- [SEOBNRv5_coprecessing_rotations.py](../../../nrpy/infrastructures/BHaH/seobnr/SEOBNRv5_coprecessing_rotations.py) - `register_CFunction_SEOBNRv5_coprecessing_rotations`, generated observer projection
- [SEOBNRv5_merger_ringdown.py](../../../nrpy/equations/seobnr/SEOBNRv5_merger_ringdown.py) - `SEOBNRv5_MergerRingdown_Quantities`, `chi_f_dot_L_f`, `omega_prec`, `alpha_merger_RD`
- [SEOBNRv5_coprecessing_rotations_quantities.py](../../../nrpy/equations/seobnr/tests/SEOBNRv5_coprecessing_rotations_quantities.py) - `trusted_dict`
- [SEOBNRv5_merger_ringdown.py](../../../nrpy/equations/seobnr/tests/SEOBNRv5_merger_ringdown.py) - `trusted_dict`
- [Min_Max_and_Piecewise_Expressions.py](../../../nrpy/equations/grhd/Min_Max_and_Piecewise_Expressions.py) - `coord_greater_bound`, `coord_less_bound`
- [SEOBNRv5PHM paper landing page](https://arxiv.org/abs/2303.18046) - background orientation only; cited rotation/ringdown equations have no exact revision mapping here

## See Also

- See also: [Aligned-Spin Waveforms](aligned-spin-waveforms.md)
- See also: [Precessing Dynamics](precessing-dynamics.md)
- Validated by: [Expression Validation Helpers](../../validation/expression-validation-helpers.md)
