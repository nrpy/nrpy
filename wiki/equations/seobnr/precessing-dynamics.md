# SEOBNR Precessing Dynamics

> Map NRPy's quasi-precessing SEOBNRv5 Hamiltonian and spin/orbital evolution equation builders. · Status: confirmed
> Up: [SEOBNR And BOB](index.md)

## Summary

The quasi-precessing Hamiltonian constructs conservative EOB quantities and
circular-orbit averages of in-plane spin terms. The PN spin equations retain
the source's raw direction rate, including its longitudinal component, and
add a tangent mean/model-axis rate. The latter describes a specified circular
phase mean through retained PN and quadratic-spin orders; it does not identify
every instantaneous geometric normal or supply full dissipative closure.
Equation references below use Khalil et al., arXiv:2303.18143v2 and its
versioned Mathematica supplements.

## Detail

### Hamiltonian Inputs And Canonical Derivatives

`SEOBNRv5_quasi_precessing_spin_Hamiltonian_quantities` takes masses,
`r`, `phi`, `prstar`, `pphi`, vector spin components, independently supplied
projections `chi1_l`, `chi2_l` onto the canonical angular-momentum unit vector,
`chi1_ln`, `chi2_ln` onto the Newtonian direction, and `a6`, `dSO`. With
`X_A = m_A/(m1+m2)`, it forms `a_plus = X1*chi1 + X2*chi2` and
`a_minus = X1*chi1 - X2*chi2`. Black-hole spin-induced multipole constants
equal one, so their tilded deviations in Eqs. (4)-(5) vanish.

The outputs include `xi`, `Hreal`, `AinplaneSS_avg`, first derivatives
`dHreal_dr`, `dHreal_dprstar`, `dHreal_dpphi`, and noncircular Hessians
`dHreal_dr_dr`, `dHreal_dr_dpphi`. Circular outputs are
`dHreal_dr_circ`, `dHreal_dpphi_circ`, `dHreal_dr_dr_circ`,
`dHreal_dr_dpphi_circ`, and `dHreal_dpphi_dpphi_circ`, formed after
`prstar = 0`. As in the [aligned-spin energy convention](aligned-spin-hamiltonian.md#energy-and-canonical-derivatives),
`Hreal = H_EOB/M`, and all `dHreal_*` differentiate `Hreal/nu` exactly once
in normalization. Neither Hessian divides an already-normalized first
derivative by `nu` again. Each partial fixes the other independent orbital
variables, masses, spin components, projections, `a6`, and `dSO`; it is not a
derivative along a spin history or calibration fit. `prstar = xi*pr` means an
`r` partial at fixed `prstar` includes the radial dependence of `xi`.

Evidence (descriptive behavior): `seobnr/SEOBNRv5_quasi_precessing_spin_Hamiltonian.py::SEOBNRv5_quasi_precessing_spin_Hamiltonian_quantities.__init__`; corroboration: arXiv:2303.18143v2, Eqs. (4)-(7), (42), (44).

### Orbit-Averaged In-Plane Potential

`AinplaneSS_avg` is the black-hole specialization of Eq. (49a) with the
circular average of Eq. (54). For radial unit vector `n` and Newtonian unit
direction `l_N`, replace `(n dot a_minus)**2` by
`(a_minus dot a_minus - (l_N dot a_minus)**2)/2`, and likewise for the
plus-spin square and mixed product. With `u = 1/r`, the 4PN minus-spin term is

```text
u**5 * (-41*nu**2/8 + 583*nu/32 - 171/64) * <(n dot a_minus)**2>.
```

The coefficient is `583/32`, not `583/2`. Equal masses, opposite in-plane
spins `(c,0,0)` and `(-c,0,0)`, and zero projections reduce the potential to
`-c**2/(4*r**4) + 25*c**2/(32*r**5)`, the constructor's isolated symbolic
check of this coefficient.

Evidence (scientific/interface requirement): arXiv:2303.18143v2, Eqs. (49a), (54), and Hamiltonian.m, ASSplane; corroboration: `seobnr/SEOBNRv5_quasi_precessing_spin_Hamiltonian.py::AinplaneSS_avg`.

### PN Units And Public Outputs

`SEOBNRv5_spin_evolution_equations` requires positive mass fractions
`m1 = X1`, `m2 = X2`, `m1 + m2 = 1`. It forms canonical Newton-Wigner spins
from the actual inputs as `S_A = X_A**2*chi_A`; dimensional masses are invalid
here. Time is `tau = t_phys/M_phys`, frequency is `omega = M_phys*Omega_phys`,
and `v = omega**(1/3)`. Rates differentiate with respect to `tau`. The
black-hole specialization sets `C21tild = C22tild = 0`.

Evidence (descriptive behavior): `seobnr/SEOBNRv5_spin_evolution_equations.py::SEOBNRv5_spin_evolution_equations.__init__`; corroboration: PNexp_EOMs.m, Notation and black-hole specialization.

| Outputs | Meaning |
| --- | --- |
| `chi1_dot_x`, `chi1_dot_y`, `chi1_dot_z`, `chi2_dot_x`, `chi2_dot_y`, `chi2_dot_z` | Eq. (66) spin cross-product rates divided by `X_A**2`. |
| `ln_dot_x`, `ln_dot_y`, `ln_dot_z` | Raw Eq. (71), retaining the Eq. (72) longitudinal component and omitting Eq. (77) direction radiation reaction as in the PHM selection. |
| `ln_mean_dot_x`, `ln_mean_dot_y`, `ln_mean_dot_z` | Tangent extension of the raw direction rate for any nonzero axis. |
| `L_x`, `L_y`, `L_z` | Eq. (65) vector average `Q_65/(M*mu)`, or `Q_65/nu` in these units. |
| `omega_dot` | `3*v**2*v_dot` with `v_dot` from Eq. (69). |

Evidence (descriptive behavior): `seobnr/SEOBNRv5_spin_evolution_equations.py::SEOBNRv5_spin_evolution_equations`; corroboration: arXiv:2303.18143v2, Eqs. (65), (66), (69), (71), (72), and the PHM omission following Eq. (77).

### Raw Direction And Tangent Mean-Axis Rate

Let `ell = (ln_x,ln_y,ln_z)`, `delta = X1-X2`, `nu = X1*X2`, and
`T = ell dot (S1 cross S2)`. At unit input, Eq. (72) gives

```text
ell dot ell_dot = delta*T/nu * (-v**9/4 + (35*nu - 54)*v**11/96).
```

For arbitrary raw `ell`, the implemented Eq. (71c) polynomial adds

```text
(ell dot ell - 1) * delta*T/nu * (-5*v**9/8 + (89*nu - 27)*v**11/96).
```

This is generally nonzero even at unit input. Calling the source variable a
unit direction does not make its raw Cartesian ODE norm preserving. The raw
`ln_dot_*` outputs retain both terms.

Evidence (descriptive behavior): `seobnr/SEOBNRv5_spin_evolution_equations.py::ln_dot_spin1_spin2`; corroboration: arXiv:2303.18143v2, Eqs. (71c), (72), and PNexp_EOMs.m, lNdotS1S2.

Writing that field as `F_71`, the additional outputs implement

```text
F_mean(ell) = F_71(ell) - ell*(ell dot F_71(ell))/(ell dot ell).
```

For every nonzero `ell`, `ell dot F_mean = 0` and
`ell cross (F_mean - F_71) = 0`. On a unit mean axis `m`, this is
`P_m F_71`, where `P_m = I - m m^T`. Tangency is an ODE identity; finite-step
integration retains numerical error. The [generated mean RHS](../../infrastructures/bhah/seobnr-bob-generated-library.md#pn-evolution-and-frequency-sampling)
evaluates the rates on a normalized local axis without changing the input state.

Evidence (descriptive behavior): `seobnr/SEOBNRv5_spin_evolution_equations.py::ln_mean_dot` and constructor tangency doctests.

### Unit Mean-Axis Construction

Use a common inertial frame for `S_A = X_A**2 chi_A`. The unit geometric
mean/model axis `m`, spins, and `v` are fixed in a circular **phase** average.
For radial unit vector `e` and `lambda = m cross e`,
`<lambda lambda^T>_m = P_m/2`. This is not a time average along an arbitrary
precessing trajectory. If `k` is the instantaneous canonical angular-momentum
unit direction, Eq. (64b) gives its linear-spin displacement
`u = lambda*(lambda dot B)`, with

```text
B = (b1*S1 + b2*S2)/nu,
b1 = -(nu + 3*X2)*v**3/2
     + (nu**2/8 - 9*nu/8 + (3*nu/2 + 9/8)*X2)*v**5
     + (nu**3/48 + 9*nu**2/4 - 27*nu/16
        + (-nu**2/2 + 15*nu/4 + 27/16)*X2)*v**7,
b2 = b1 with body labels exchanged.
```

Set `p_m = <u>_m = P_m B/2` and `R_m = P_m <k_SS>_m` using Eq. (64c),
whose tangent powers are `v**4`, `v**6`, `v**8`. Unit normalization gives
`m dot k_SS = -|u|**2/2` and `<|u|**2>_m = 2*|p_m|**2`, hence

```text
<k>_m = m + p_m + R_m - m*|p_m|**2,
K = Phi(m) = <k>_m/|<k>_m|
           = m + p_m + R_m - m*|p_m|**2/2 = Q_65/|Q_65|,
m = Psi(K) = K - p_K - R_K - (K dot B)*p_K/2 - K*|p_K|**2/2.
```

`K` is the unit canonical mean axis and `Q_65 = <L>_m` is the canonical
**vector** average. These are truncated PN series through quadratic spin:
linear map powers `v**3`, `v**5`, `v**7` and quadratic normal powers
`v**6`, `v**8`. Products and inverses are truncated consistently; the
equalities are not exact finite-spin identities of untruncated polynomials.

For `G_mA = Omega_A^66 cross S_A`, `G_KA = Omega_A^86 cross S_A`, and
`f_m = P_m F_71`, substitution gives
`G_KA(Phi(m),S,v) = G_mA(m,S,v)` through spin-rate SO `v**9` and SS `v**10`.
Differentiating the map in both axis and spins gives
`D_m Phi[f_m] + sum_A D_SA Phi[G_mA] = P_K F_88,cons`
through direction SO `v**10` and SS `v**11`. This is conservative fixed-`v`
transport; the conservative `Phi_v*v_dot` contribution starts at cubic spin.
It supports the specified mean/model axis, not universal equivalence to the
instantaneous Eq. (60) normal or an arbitrary instantaneous-to-mean initial-data
transformation.

Evidence (scientific/interface requirement): arXiv:2303.18143v2, Eqs. (51)-(53), (60), (64)-(66), (71), (86), (88), with the stated phase average and PN/spin truncation.

### Mean Angular Momentum And Circular Frequency

The scalar mean magnitude differs from the norm of the vector mean. With
`L0 = nu/v * (1 + (3/2 + nu/6)*v**2 + ...)`, the absence of linear-spin phase
dependence in the magnitude gives the tilt variance

```text
DeltaLambda = <|L|>_m - |<L>_m|
            = L0/2 * (<|u|**2>_m - |<u>_m|**2) = L0*|P_m B|**2/8,
Lambda_87(v,Phi(m),S) = |Q_65| + DeltaLambda.
```

Retain `DeltaLambda` through `v**7 S**2`. The reduced canonical circular model
uses `L_c = Lambda_87 K`, while sampled NRPy `L` is `Q_65/nu`. A common
direction through retained orders does not equate the magnitudes or untruncated
vectors.

For the circular binding energy `E_c(v,K,S)` from the same Hamiltonian and
mean-axis conversion of Eq. (67), the first law gives

```text
omega_c = (partial E_c/partial v)/(partial Lambda_87/partial v),
Omega_A = (partial E_c/partial S_A)_v,K
          - omega_c*(partial Lambda_87/partial S_A)_v,K,
S_A_dot = Omega_A cross S_A.
```

The `v` derivatives fix `K` and physical spins; the ratio uses matching
nonspinning PN orders. Eqs. (64), (67), (87) give
`omega_c - v**3 = -v**3*|P_K B|**2/4` through `v**11 S**2`. The torque
agrees with Eq. (86); this frequency shift changes it first at cubic spin.
Conserving the same circular scalar requires
`v_dot_cons = -D0(Lambda_87)/(partial Lambda_87/partial v)`, where `D0`
follows spin and tangent-axis motion at fixed `v`. This conservative modulation
is distinct from the flux-driven chirp of Eq. (69).

Evidence (scientific/interface requirement): arXiv:2303.18143v2, Eqs. (64)-(65), (67), (86)-(87), with the circular first law and stated tilt-variance truncation.

### Frequency-Indexed Mean Model And Its Limits

The decoupled mean model starts at `m(omega_initial) = e_z` and evolves

```text
m_dot = P_m F_71,              chi_A_dot = Omega_A^66 cross chi_A,
omega_dot = 3*v**2*V_69,       v = omega**(1/3),
dm/domega = m_dot/omega_dot,   dchi_A/domega = chi_A_dot/omega_dot.
```

Frequency sampling requires an invertible chirp and nonzero `omega_dot` at
slope knots. Eq. (69) supplies the decoupled flux clock; the conservative
frequency modulation above and the explicit direction radiation-reaction
sector remain omitted. Conservative mean-map transport proves neither full
physical dissipative closure nor equality of PN and EOB time. The construction
does not establish instantaneous-trajectory equivalence or strong-field waveform
accuracy.

Evidence (descriptive behavior): `SEOBNRv5_quasi_precessing_spin_equations.py::register_CFunction_SEOBNRv5_quasi_precessing_spin_equations`; corroboration: arXiv:2303.18143v2, Eqs. (66), (69), (71), and omission following Eq. (77).

The [central dynamics registrar and sampler](../../infrastructures/bhah/seobnr-bob-generated-library.md#pn-evolution-and-frequency-sampling)
select this model with `enable_mean_axis=True`. SEBOBv2's
[waveform configurations](../../examples/waveform-jax-pn-generators.md#sebobv2-generation-and-runtime-inputs)
keep raw projected sampling and aligned-spin orbital equations. Full
vector-spin/orbital coupling remains unimplemented; the quasi-precessing
Hamiltonian and its in-plane potential are not used in those orbital kernels.

Evidence (descriptive behavior): `sebobv2.py::generate_project` aligned-spin initial-condition and dynamics registrations.

### Expression Checks

Hamiltonian doctests check the circular Hessian restriction, high-precision
finite differences at nonspinning `q = 2`, `r = 12`, `prstar = -0.02`,
`pphi = sqrt(12)`, `a6 = dSO = 0`, and the transverse-spin potential reduction.
PN doctests check spin-norm identities, the raw longitudinal polynomial and a
nonzero unit-axis example, exact mean tangency, common raw/mean tangent
components, body exchange, and covariance under a rational proper rotation.
Both `delta` and `T` change sign under body exchange. The rotation checks
vector rates and `L`, and scalar `omega_dot`.

Evidence (descriptive behavior): `seobnr/SEOBNRv5_quasi_precessing_spin_Hamiltonian.py::__init__`; `seobnr/SEOBNRv5_spin_evolution_equations.py::__init__` doctests.

Script entry points also compare processed expressions with sibling
`trusted_dict` files. These checks establish neither the full mean-map
coefficient derivation nor its scalar first-law relation. The separate
[PN numerical checker](../../validation/generated-project-ci.md#pn-spin-sampling-checker)
tests integration and interpolation of the same RHS, not independent PN
coefficients or waveform accuracy.

## Sources

- [SEOBNRv5_quasi_precessing_spin_Hamiltonian.py](../../../nrpy/equations/seobnr/SEOBNRv5_quasi_precessing_spin_Hamiltonian.py) - constructor, `AinplaneSS_avg`, canonical derivatives, doctests
- [SEOBNRv5_spin_evolution_equations.py](../../../nrpy/equations/seobnr/SEOBNRv5_spin_evolution_equations.py) - constructor, `ln_dot_spin1_spin2`, `ln_mean_dot`, `L`, `omega_dot`, doctests
- [SEOBNRv5_quasi_precessing_spin_Hamiltonian.py](../../../nrpy/equations/seobnr/tests/SEOBNRv5_quasi_precessing_spin_Hamiltonian.py) - `trusted_dict`
- [SEOBNRv5_spin_evolution_equations.py](../../../nrpy/equations/seobnr/tests/SEOBNRv5_spin_evolution_equations.py) - `trusted_dict`
- [SEOBNRv5_quasi_precessing_spin_equations.py](../../../nrpy/infrastructures/BHaH/seobnr/dynamics/SEOBNRv5_quasi_precessing_spin_equations.py) - raw and locally normalized mean RHS registration
- [sebobv2.py](../../../nrpy/examples/sebobv2.py) - `generate_project`, aligned-spin orbital registrations
- [Khalil et al., arXiv:2303.18143v2](https://arxiv.org/pdf/2303.18143v2) - Eqs. (4)-(7), (42), (44), (49a), (51)-(54), (60), (64)-(67), (69), (71)-(72), (86)-(88), and PHM selection following Eq. (77)
- [Hamiltonian.m](https://arxiv.org/src/2303.18143v2/anc/Hamiltonian.m) - `ASSplane` and orbit averages under partial precessing-spin dynamics
- [PNexp_EOMs.m](https://arxiv.org/src/2303.18143v2/anc/PNexp_EOMs.m) - `Notation`, `L`, spin frequencies, `lNdotS1S2`, `lNdotRR`, `lNdot`, `vdot`

## See Also

- See also: [Aligned-Spin Hamiltonian](aligned-spin-hamiltonian.md)
- See also: [Precessing Rotations And Ringdown](precessing-rotations-and-ringdown.md)
- Validated by: [Expression Validation Helpers](../../validation/expression-validation-helpers.md)
