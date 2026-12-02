# SEOBNR Precessing Dynamics

> Map NRPy's quasi-precessing SEOBNRv5 Hamiltonian and spin/orbital evolution equation builders. · Status: confirmed
> Up: [SEOBNR And BOB](index.md)

## Summary

The precessing-dynamics SEOBNR modules build symbolic expressions for two
adjacent parts of the precessing binary-black-hole model. The quasi-precessing
Hamiltonian module owns conservative EOB quantities, Hamiltonian derivatives,
and the orbit-averaged in-plane spin-spin potential. The spin-evolution module
owns the post-Newtonian spin and frequency rates, scaled canonical angular
momentum, and raw Newtonian orbital-direction rate. That raw direction rate
has a longitudinal component and does not preserve the raw direction's norm.
Additional `ln_mean_dot_*` outputs define a tangent mean/model-axis rate;
the generated mean-axis sampler reconstructs angular momentum and spin
projections from one frequency-indexed vector state.

The cited equations use [Khalil et al., arXiv:2303.18143v2](https://arxiv.org/abs/2303.18143v2)
and its versioned Mathematica supplements. The Hamiltonian is the black-hole,
partially precessing specialization with circular-orbit averaging of in-plane
terms. SEBOBv2's generated orbital evolution still uses the aligned-spin
Hamiltonian in both configurations. The unit mean-axis construction is justified
through retained PN and quadratic-spin orders for a specified phase average,
without identifying it with every instantaneous unaveraged trajectory.
`projected-attachment` retains raw PN sampling by default; mean-axis evolution
is selected through the generating functions and exercised by the scoped PN
numerical checker. Full vector-spin/orbital coupling remains unimplemented.

## Detail

### Hamiltonian Inputs And Canonical Derivatives

`SEOBNRv5_quasi_precessing_spin_Hamiltonian_quantities` declares masses,
canonical variables `r`, `phi`, `prstar`, and `pphi`, vector spin components,
projections `chi1_l`, `chi2_l` onto the canonical angular-momentum unit vector,
projections `chi1_ln`, `chi2_ln` onto the Newtonian angular-momentum unit vector,
and calibration symbols `a6` and `dSO`. The projections enter as independent
scalar symbols. It forms `a_plus = X1*chi1 + X2*chi2` and
`a_minus = X1*chi1 - X2*chi2`, where `X_A = m_A/(m1+m2)`. Black-hole
spin-induced multipole constants equal one; their tilded deviations in
Eqs. (4)-(5) vanish. The constructor combines nonspinning potentials,
even- and odd-in-spin terms, and spin-orbit calibration.

The Hamiltonian object's outputs include `xi`, `Hreal`, `AinplaneSS_avg`,
`dHreal_dr`, `dHreal_dprstar`, `dHreal_dpphi`, `dHreal_dr_dr`, and
`dHreal_dr_dpphi`. It also stores circular-orbit derivatives obtained by
substituting `prstar = 0`: `dHreal_dr_circ`, `dHreal_dpphi_circ`,
`dHreal_dr_dr_circ`, `dHreal_dr_dpphi_circ`, and
`dHreal_dpphi_dpphi_circ`. `Hreal = H_EOB/M`, while every `dHreal_*` output
is a partial derivative of `Hreal/nu`. Both circular and noncircular Hessians
differentiate the already-normalized first derivatives without another
division by `nu`. Each partial holds the other independent orbital variables,
masses, spin components, independently supplied projections, `a6`, and `dSO`
fixed. These are not derivatives along a PN spin history or calibration fit.
`pr = prstar/xi` follows Eq. (42), with `xi` from Eq. (44); an `r` derivative
holds `prstar` fixed and includes the radial dependence of `xi`.

Claim evidence:
- Claim: The quasi-precessing class exposes the listed Hamiltonian quantities and derivatives; all `dHreal_*` outputs differentiate `Hreal/nu` with a single normalization, holding independent spins, projections, masses, and calibration inputs fixed. It uses `pr = prstar/xi` and the black-hole multipole specialization.
- Role: descriptive behavior
- Deciding authority: [SEOBNRv5_quasi_precessing_spin_Hamiltonian.py](../../../nrpy/equations/seobnr/SEOBNRv5_quasi_precessing_spin_Hamiltonian.py), `SEOBNRv5_quasi_precessing_spin_Hamiltonian_quantities.__init__`
- Corroboration: [Khalil et al. v2](https://arxiv.org/abs/2303.18143v2), Eqs. (4)-(7), (42), and (44), supplies the physical conventions; the constructor's doctests check the circular restriction and finite-difference Hessian of `Hreal/nu`.

### Orbit-Averaged In-Plane Potential

The public `AinplaneSS_avg` is the black-hole specialization of Eq. (49a)
after the orbit averaging of Eq. (54). For radial unit vector `n` and unit
Newtonian orbital direction `l_N`, the averaging replaces
`(n dot a_minus)**2` with
`(a_minus dot a_minus - (l_N dot a_minus)**2)/2`, and similarly for
`a_plus` and the mixed product. With `u = 1/r`, its 4PN term proportional to
the averaged minus-spin square is

```text
u**5 * (-41*nu**2/8 + 583*nu/32 - 171/64)
     * <(n dot a_minus)**2>.
```

The coefficient `583/32` is exact. The constructor's inexpensive symbolic
check takes equal masses, opposite in-plane spins `(c,0,0)` and `(-c,0,0)`,
and zero projections. It requires
`AinplaneSS_avg = -c**2/(4*r**4) + 25*c**2/(32*r**5)`, isolating this
coefficient without evaluating the full Hamiltonian numerically.

Claim evidence:
- Claim: `AinplaneSS_avg` exposes the black-hole, orbit-averaged Eq. (49a) potential with the exact `583/32` coefficient and the stated equal-mass opposite-in-plane-spin reduction.
- Role: public/scientific contract
- Deciding authority: [Khalil et al. v2](https://arxiv.org/abs/2303.18143v2), Eqs. (49a) and (54); [SEOBNRv5_quasi_precessing_spin_Hamiltonian.py](../../../nrpy/equations/seobnr/SEOBNRv5_quasi_precessing_spin_Hamiltonian.py), `SEOBNRv5_quasi_precessing_spin_Hamiltonian_quantities.__init__`, `AinplaneSS_avg` and its transverse-spin doctest
- Corroboration: [Hamiltonian.m](https://arxiv.org/src/2303.18143v2/anc/Hamiltonian.m), `ASSplane` and the orbit-average substitutions under `Hamiltonian with partial precessing-spin dynamics (Sec. III.A)`, with the untilded black-hole multipole constants set to one.

The generated SEBOBv2 orbital equations use the aligned-spin Hamiltonian in
both `aligned` and `projected-attachment`. The quasi-precessing Hamiltonian
remains unused by that orbital calculation. The in-plane expression therefore
does not establish a full vector-spin-coupled waveform model.

Claim evidence:
- Claim: Both generated SEBOBv2 configurations register aligned-spin orbital equations; the quasi-precessing Hamiltonian and its in-plane potential are not coupled into their orbital evolution.
- Role: descriptive behavior
- Deciding authority: [sebobv2.py](../../../nrpy/examples/sebobv2.py), `generate_project`, initial-condition, post-adiabatic, and trajectory registrations
- Corroboration: [SEOBNRv5_aligned_spin_radial_momentum_condition.py](../../../nrpy/infrastructures/BHaH/seobnr/initial_conditions/SEOBNRv5_aligned_spin_radial_momentum_condition.py), `register_CFunction_SEOBNRv5_aligned_spin_radial_momentum_condition`, constructs the aligned Hamiltonian and uses its Hessian attributes.

### PN Units And Public Outputs

`SEOBNRv5_spin_evolution_equations` uses `M = 1`. Supply positive mass
fractions `m1 = X1`, `m2 = X2`, with `m1 + m2 = 1`. Although the coefficients
use normalized mass combinations, the spin vectors are constructed from the
actual input masses as `S_A = X_A**2 * chi_A`; dimensional masses are not
valid inputs. Time is `tau = t_phys/M_phys`, frequency is
`omega = M_phys*Omega_phys`, and `v = omega**(1/3)` in geometric units.
Rates are derivatives with respect to `tau`. The black-hole selection sets
the supplement's `C21tild = C22tild = 0`.

| Public outputs | Meaning in the retained PN expressions |
| --- | --- |
| `chi1_dot_x`, `chi1_dot_y`, `chi1_dot_z`, `chi2_dot_x`, `chi2_dot_y`, `chi2_dot_z` | Eq. (66) spin cross-product rates divided by the corresponding `X_A**2`. |
| `ln_dot_x`, `ln_dot_y`, `ln_dot_z` | Raw Eq. (71) direction rate, retaining Eq. (72)'s longitudinal component and omitting the Eq. (77) radiation-reaction contribution as in the paper's PHM selection. |
| `ln_mean_dot_x`, `ln_mean_dot_y`, `ln_mean_dot_z` | Tangent extension `ln_dot - ln*(ln dot ln_dot)/(ln dot ln)` for any nonzero axis; equals the projected Eq. (71) rate on a unit mean axis. |
| `L_x`, `L_y`, `L_z` | Eq. (65) phase-averaged canonical vector `Q_65` divided by `M*mu`; the omitted overall factor is `M*mu = nu` in these units. This is distinct from the Eq. (87) scalar angular momentum. |
| `omega_dot` | `3*v**2*v_dot`, with `v_dot` from the explicit Eq. (69). |

Claim evidence:
- Claim: The PN class requires positive normalized masses summing to one and dimensionless spins and frequency; it preserves the raw Eq. (71), spin, chirp, and reduced Eq. (65) outputs and adds the tangent `ln_mean_dot_*` extension for a nonzero axis. Direction radiation reaction remains omitted.
- Role: descriptive behavior
- Deciding authority: [SEOBNRv5_spin_evolution_equations.py](../../../nrpy/equations/seobnr/SEOBNRv5_spin_evolution_equations.py), `SEOBNRv5_spin_evolution_equations.__init__`, `S1`, `S2`, `L`, `ln_dot`, `ln_mean_dot`, and `omega_dot`; its doctests check raw longitudinal terms and exact mean-rate tangency.
- Corroboration: [Khalil et al. v2](https://arxiv.org/abs/2303.18143v2), Eqs. (65), (66), (69), (71), (72), and the PHM omission following Eq. (77); [PNexp_EOMs.m](https://arxiv.org/src/2303.18143v2/anc/PNexp_EOMs.m), `Notation`, `L`, spin-precession frequencies, `lNdot`, and `vdot`, specialized to `M = 1`, black holes, and no `lNdotRR`.

### Raw Direction And Tangent Mean-Axis Rate

Write `ell = (ln_x, ln_y, ln_z)`, `delta = X1-X2`,
`nu = X1*X2`, and `T = ell dot (S1 cross S2)`. At unit input direction,
the retained Eq. (72) gives

```text
ell dot ell_dot = delta*T/nu * (-v**9/4 + (35*nu - 54)*v**11/96).
```

This is generally nonzero. The paper and supplement label `lN` a unit
direction, but that label does not make integration of this raw Cartesian
right-hand side norm preserving. For arbitrary raw `ell`, the implemented
Eq. (71c) polynomial adds

```text
(ell dot ell - 1) * delta*T/nu * (-5*v**9/8 + (89*nu - 27)*v**11/96)
```

to the unit-input expression. The raw `ln_dot_*` outputs retain this term.

Claim evidence:
- Claim: The retained raw PN direction rate has the stated longitudinal component even at unit input, and the stated additional term away from unit norm. Calling the published variable a unit vector does not establish a norm-preserving ODE for the raw state.
- Role: descriptive behavior
- Deciding authority: [SEOBNRv5_spin_evolution_equations.py](../../../nrpy/equations/seobnr/SEOBNRv5_spin_evolution_equations.py), `ln_dot_spin1_spin2`, `ln_dot`, and the constructor's `eq72` and `off_unit` doctest expressions
- Corroboration: [Khalil et al. v2](https://arxiv.org/abs/2303.18143v2), Eqs. (71c) and (72); [PNexp_EOMs.m](https://arxiv.org/src/2303.18143v2/anc/PNexp_EOMs.m), `lNdotS1S2`, contains both the longitudinal and cross-product terms.

Writing the raw field as `F_71`, the additional outputs implement

```text
F_mean(ell) = F_71(ell) - ell*(ell dot F_71(ell))/(ell dot ell).
```

For any nonzero `ell`, `ell dot F_mean = 0` and
`ell cross (F_mean - F_71) = 0`. On a unit axis `m`, this is
`P_m F_71`, with `P_m = I - m m^T`. The generated RHS selected by
`enable_mean_axis=True` first normalizes a local copy of the axis, then
evaluates this tangent rate and the source spin and chirp rates on that same
axis. It never modifies the input ODE array. Default registration retains the
raw arithmetic. Tangency is an ODE identity; finite-step integration still has
numerical error.

Claim evidence:
- Claim: `ln_mean_dot_*` is tangent for every nonzero axis and removes only the raw longitudinal rate. Mean-axis C generation evaluates the tangent, spin, and chirp rates on a normalized local axis without input mutation; the default RHS retains raw Eq. (71).
- Role: descriptive behavior
- Deciding authority: [SEOBNRv5_spin_evolution_equations.py](../../../nrpy/equations/seobnr/SEOBNRv5_spin_evolution_equations.py), `ln_mean_dot` and constructor doctests; [SEOBNRv5_quasi_precessing_spin_equations.py](../../../nrpy/infrastructures/BHaH/seobnr/dynamics/SEOBNRv5_quasi_precessing_spin_equations.py), `register_CFunction_SEOBNRv5_quasi_precessing_spin_equations`
- Corroboration: [seobnr_spin_sampling_check.py](../../../nrpy/examples/tests/seobnr_spin_sampling_check.py), `DRIVER` functions `checked_rhs` and `points`, and `point_metrics`, check compiled input immutability, local normalization, tangency, body exchange, rotation, and a nonzero raw Eq. (72) input.

### Unit Mean-Axis Construction

Use canonical Newton-Wigner spins `S_A = X_A**2 chi_A` in a common inertial
frame. The mean/model axis `m` is the unit geometric reference axis held fixed
in a circular **phase** average, together with the spins and `v`. If `e` is the
radial unit vector and `lambda = m cross e`, then
`<lambda lambda^T>_m = P_m/2`. This specifies an average of the source circular
expressions, rather than a time average along an arbitrary precessing orbit.
Let `k` denote the instantaneous canonical angular-momentum unit direction.
Eq. (64b) gives its linear-spin displacement as `u = lambda*(lambda dot B)`,
where, in `M = 1` units,

```text
B = (b1*S1 + b2*S2)/nu,
b1 = -(nu + 3*X2)*v**3/2
     + (nu**2/8 - 9*nu/8 + (3*nu/2 + 9/8)*X2)*v**5
     + (nu**3/48 + 9*nu**2/4 - 27*nu/16
        + (-nu**2/2 + 15*nu/4 + 27/16)*X2)*v**7,
b2 = b1 with body labels exchanged.
```

Define `p_m = <u>_m = P_m B/2` and
`R_m = P_m <k_SS>_m`, using the quadratic-spin term of Eq. (64c).
Its tangent powers are `v**4`, `v**6`, and `v**8`. Unit normalization of
the instantaneous expansion gives `m dot k_SS = -|u|**2/2` and
`<|u|**2>_m = 2*|p_m|**2`. Thus averaging and then normalizing gives

```text
<k>_m = m + p_m + R_m - m*|p_m|**2,
K = Phi(m) = <k>_m/|<k>_m|
           = m + p_m + R_m - m*|p_m|**2/2
           = Q_65/|Q_65|,
m = Psi(K) = K - p_K - R_K - (K dot B)*p_K/2 - K*|p_K|**2/2.
```

Here `K` is the unit canonical mean axis and `Q_65 = <L>_m` is the canonical
**vector** average in Eq. (65).
These equalities are PN series through quadratic spin, with linear map powers
`v**3`, `v**5`, `v**7` and quadratic normal powers `v**6`, `v**8`;
products and inverse series are truncated accordingly. They are not exact
finite-spin identities for untruncated source polynomials.

The map also relates the conservative evolution equations. With
`G_mA = Omega_A^66 cross S_A`, `G_KA = Omega_A^86 cross S_A`, and
`f_m = P_m F_71`, substituting `K = Phi(m)` gives
`G_KA(Phi(m),S,v) = G_mA(m,S,v)` through the retained spin-rate orders
(SO through `v**9`, SS through `v**10`). Differentiating the map with respect
to both the axis and spins gives
`D_m Phi[f_m] + sum_A D_SA Phi[G_mA] = P_K F_88,cons`
through direction SO `v**10` and SS `v**11`. This is the conservative
fixed-`v` transport identity; conservative `Phi_v*v_dot` first contributes
at cubic spin. These relations justify the tangent mean-axis construction
through the retained orders. They do not identify `m` with the instantaneous
geometric normal of Eq. (60) for every trajectory or provide an arbitrary
instantaneous-to-mean initial-data transformation.

Claim evidence:
- Claim: Eqs. (64)-(65) define the stated normalized phase-mean map and inverse through retained PN and quadratic-spin orders; transporting spin Eq. (86) and tangent conservative Eq. (88) gives Eq. (66) and tangent Eq. (71). This supports the specified unit mean/model axis, not universal equivalence to instantaneous Eq. (60).
- Role: public/scientific contract
- Deciding authority: [Khalil et al. v2](https://arxiv.org/abs/2303.18143v2), Eqs. (51)-(53), (60), (64)-(66), (71), (86), and (88), with the phase average and order truncation displayed above
- Corroboration: [SEOBNRv5_spin_evolution_equations.py](../../../nrpy/equations/seobnr/SEOBNRv5_spin_evolution_equations.py), `SEOBNRv5_spin_evolution_equations.__init__`, implements the geometric-axis fields and checks exact tangency and covariance. Those doctests check the implemented projection, not the full mean-map coefficient derivation.

### Mean Angular Momentum And Circular Frequency

The mean scalar magnitude and the norm of the mean vector differ. Write the
nonspinning circular magnitude as
`L0 = nu/v * (1 + (3/2 + nu/6)*v**2 + ...)`. Since the scalar magnitude has
no phase dependence at linear spin, the tilt variance gives

```text
DeltaLambda = <|L|>_m - |<L>_m|
            = L0/2 * (<|u|**2>_m - |<u>_m|**2)
            = L0*|P_m B|**2/8,
Lambda_87(v,Phi(m),S) = |Q_65| + DeltaLambda.
```

Retain `DeltaLambda` through `v**7 S**2`. The canonical reduced circular
model uses `L_c = Lambda_87 K`, whereas the source vector average is `Q_65`.
NRPy's sampled `L` is `Q_65/nu`; it does not silently replace this with
`Lambda_87 K/nu`. Their common direction through the retained orders does
not make their magnitudes or finite-spin vectors equal.

For the circular binding energy `E_c(v,K,S)` obtained from the same
Hamiltonian and mean-axis conversion of Eq. (67), the first law gives the
canonical phase frequency and spin torque. The `v` derivatives hold `K` and
physical spins fixed:

```text
omega_c = (partial E_c/partial v)/(partial Lambda_87/partial v),
Omega_A = (partial E_c/partial S_A)_v,K
          - omega_c*(partial Lambda_87/partial S_A)_v,K,
S_A_dot = Omega_A cross S_A.
```

Use matching nonspinning PN orders in the ratio. At retained quadratic-spin
order, Eqs. (64), (67), and (87) give
`omega_c - v**3 = -v**3*|P_K B|**2/4`, truncated through `v**11 S**2`.
The torque agrees with Eq. (86); the frequency difference first affects that
torque at cubic spin. Conserving the same circular scalar in conservative
motion requires `v_dot_cons = -D0(Lambda_87)/(partial Lambda_87/partial v)`,
where `D0` follows the spin and tangent-axis equations at fixed `v`.
This quadratic-spin frequency modulation is distinct from the flux-driven
chirp in Eq. (69).

Claim evidence:
- Claim: The specified phase average distinguishes `Q_65` from `Lambda_87 K` by the quadratic tilt variance; the circular first law uses `Lambda_87` and the consistently transformed energy, with a canonical phase-frequency shift from `v**3`. The generated sampler returns reduced `Q_65`, not the canonical reduced circular vector.
- Role: public/scientific contract
- Deciding authority: [Khalil et al. v2](https://arxiv.org/abs/2303.18143v2), Eqs. (64)-(65), (67), (86)-(87), and the circular Hamiltonian construction; [SEOBNRv5_quasi_precessing_spin_sample.py](../../../nrpy/infrastructures/BHaH/seobnr/dynamics/SEOBNRv5_quasi_precessing_spin_sample.py), `register_CFunction_SEOBNRv5_quasi_precessing_spin_sample`, calls the reduced Eq. (65) evaluator.
- Corroboration: [seobnr_spin_sampling_check.py](../../../nrpy/examples/tests/seobnr_spin_sampling_check.py), `reference_sample` in `DRIVER` and `measure_output`, compares sampled `L` with the generated Eq. (65) evaluator. This checks reconstruction and units, not the independent scalar first-law or variance coefficients.

### Frequency-Indexed Mean Model And Its Limits

The implemented decoupled model takes `m(omega_initial) = e_z` as its initial
mean axis and evolves the dimensionless spin vectors `chi_A`, with physical
spins `S_A = X_A**2 chi_A`, using the source rates:

```text
m_dot = P_m F_71,       chi_A_dot = Omega_A^66 cross chi_A,
omega_dot = 3*v**2*V_69,       v = omega**(1/3),
dm/domega = m_dot/omega_dot,   dchi_A/domega = chi_A_dot/omega_dot.
```

Frequency sampling assumes an invertible chirp and nonzero `omega_dot` for
the stored slopes. Eq. (69) supplies the decoupled flux clock; the
conservative frequency modulation above is not added. The explicit
radiation-reaction direction sector remains omitted, as in the PHM selection
following Eq. (77). The conservative map alone proves neither full physical
dissipative closure nor equality of PN time and EOB time. Strong-field and
numerical-relativity waveform accuracy are not established by this construction.

`enable_mean_axis=True` in the central dynamics registrar selects this model
and local four-knot Hermite sampling from retained ODE values and PN frequency
slopes. Sampling normalizes only the returned axis, recomputes reduced Eq. (65)
and both projection families from the same vectors, and retains spin-magnitude
interpolation error. The raw default keeps its independent natural-cubic
series. SEBOBv2 exposes no mean-axis waveform CLI configuration: `aligned`
is PN-free and `projected-attachment` uses the raw default. The mean option is
available through the registrars and scoped PN numerical calculation; the
planned P5 orbital coupling is not implemented. See [PN Evolution And
Frequency Sampling](../../infrastructures/bhah/seobnr-bob-generated-library.md#pn-evolution-and-frequency-sampling)
for storage, domain assumptions, and cleanup.

Claim evidence:
- Claim: Mean-axis generation combines tangent Eq. (71), source Eq. (66) spins, and the Eq. (69) flux clock with consistent Hermite state reconstruction. It omits the direction radiation-reaction sector and conservative frequency modulation; it establishes neither full dissipative closure nor instantaneous-trajectory or strong-field accuracy. SEBOBv2 keeps raw projected sampling and PN-free aligned generation, without P5 orbital coupling.
- Role: descriptive behavior
- Deciding authority: [SEOBNRv5_quasi_precessing_spin_equations.py](../../../nrpy/infrastructures/BHaH/seobnr/dynamics/SEOBNRv5_quasi_precessing_spin_equations.py), `register_CFunction_SEOBNRv5_quasi_precessing_spin_equations`; [SEOBNRv5_quasi_precessing_spin_dynamics.py](../../../nrpy/infrastructures/BHaH/seobnr/dynamics/SEOBNRv5_quasi_precessing_spin_dynamics.py), `register_CFunction_SEOBNRv5_quasi_precessing_spin_dynamics`; [SEOBNRv5_quasi_precessing_spin_sample.py](../../../nrpy/infrastructures/BHaH/seobnr/dynamics/SEOBNRv5_quasi_precessing_spin_sample.py), `register_CFunction_SEOBNRv5_quasi_precessing_spin_sample`; [sebobv2.py](../../../nrpy/examples/sebobv2.py), `generate_project`
- Corroboration: [Khalil et al. v2](https://arxiv.org/abs/2303.18143v2), Eqs. (66), (69), (71), and the omission following Eq. (77); [seobnr_spin_sampling_check.py](../../../nrpy/examples/tests/seobnr_spin_sampling_check.py), `PROFILES`, `generate`, and `measure_output`, check the generated mean model and raw control numerically without independent PN-coefficient or waveform validation.

### Expression Checks

The Hamiltonian constructor checks exact circular restrictions of the
noncircular Hessian, high-precision finite differences at the nonspinning
`q = 2`, `r = 12`, `prstar = -0.02`, `pphi = sqrt(12)`, `a6 = dSO = 0`
input, and the opposite-in-plane-spin potential reduction above.

The PN constructor's doctests use normalized symbolic masses and generic spins
to check `S_A dot S_A_dot = 0`, the exact longitudinal polynomial including
its off-unit term, tangency of `ln_mean_dot` for any nonzero axis, equality
of the raw and mean tangent components, and simultaneous body exchange.
Both `delta` and `T` reverse sign under body exchange, leaving their product
invariant. An unequal-mass unit-direction input requires a nonzero raw
longitudinal rate, so replacing the raw outputs with projected outputs would
fail the check. A rational proper rotation with determinant one checks the
spin rates, both direction rates, and angular momentum as vectors and
`omega_dot` as a scalar at the selected input.

Both modules' script entry points run doctests and then compare processed
object expressions with their sibling `trusted_dict`. These sampled regression
comparisons are separate from the exact identities and physical-input checks.
The compiled `seobnr_spin_sampling_check.py` additionally compares the actual
time-integrated and sampled state with independently stepped RKF45 evolution
in frequency using the same RHS, including first-interval and refinement
checks. This tests integration and interpolation, not independent PN
coefficients, a global error supremum, agreement with pySEOBNR trajectories,
or full waveform accuracy. The checks and configured execution routes are
described in [Generated Project CI](../../validation/generated-project-ci.md).

Claim evidence:
- Claim: PN doctests check spin-norm identities, the raw longitudinal polynomial and nonzero example, mean tangency and common tangent components, body exchange, and rotation. The separate compiled comparison tests numerical integration and sampling of the same RHS, without independent coefficient or global-error proof.
- Role: descriptive behavior
- Deciding authority: [SEOBNRv5_spin_evolution_equations.py](../../../nrpy/equations/seobnr/SEOBNRv5_spin_evolution_equations.py), `SEOBNRv5_spin_evolution_equations.__init__` doctests and `__main__`; [seobnr_spin_sampling_check.py](../../../nrpy/examples/tests/seobnr_spin_sampling_check.py), `DRIVER`, `point_metrics`, `measure_output`, `bounds`, and `refinement_metrics`
- Corroboration: [Khalil et al. v2](https://arxiv.org/abs/2303.18143v2), Eqs. (66), (71), and (72), supply the spin and raw-direction identities; their projections give the stated mean tangency.

## Sources

- [SEOBNRv5_quasi_precessing_spin_Hamiltonian.py](../../../nrpy/equations/seobnr/SEOBNRv5_quasi_precessing_spin_Hamiltonian.py) - `SEOBNRv5_quasi_precessing_spin_Hamiltonian_quantities.__init__`, `AinplaneSS_avg`, canonical derivatives, and doctests
- [SEOBNRv5_spin_evolution_equations.py](../../../nrpy/equations/seobnr/SEOBNRv5_spin_evolution_equations.py) - `SEOBNRv5_spin_evolution_equations.__init__`, component outputs, normalized units, and exact-identity doctests
- [SEOBNRv5_quasi_precessing_spin_Hamiltonian.py](../../../nrpy/equations/seobnr/tests/SEOBNRv5_quasi_precessing_spin_Hamiltonian.py) - `trusted_dict`
- [SEOBNRv5_spin_evolution_equations.py](../../../nrpy/equations/seobnr/tests/SEOBNRv5_spin_evolution_equations.py) - `trusted_dict`
- [sebobv2.py](../../../nrpy/examples/sebobv2.py) - `generate_project`, aligned-spin orbital registrations in both configurations
- [SEOBNRv5_aligned_spin_radial_momentum_condition.py](../../../nrpy/infrastructures/BHaH/seobnr/initial_conditions/SEOBNRv5_aligned_spin_radial_momentum_condition.py) - `register_CFunction_SEOBNRv5_aligned_spin_radial_momentum_condition`
- [SEOBNRv5_quasi_precessing_spin_equations.py](../../../nrpy/infrastructures/BHaH/seobnr/dynamics/SEOBNRv5_quasi_precessing_spin_equations.py) - `register_CFunction_SEOBNRv5_quasi_precessing_spin_equations`, raw default and locally normalized mean-axis RHS
- [SEOBNRv5_quasi_precessing_spin_dynamics.py](../../../nrpy/infrastructures/BHaH/seobnr/dynamics/SEOBNRv5_quasi_precessing_spin_dynamics.py) - `register_CFunction_SEOBNRv5_quasi_precessing_spin_dynamics`, common generation selection, retained knots, PN frequency slopes, and cleanup
- [SEOBNRv5_quasi_precessing_spin_sample.py](../../../nrpy/infrastructures/BHaH/seobnr/dynamics/SEOBNRv5_quasi_precessing_spin_sample.py) - `register_CFunction_SEOBNRv5_quasi_precessing_spin_sample`, raw spline values and mean-axis Hermite reconstruction
- [SEOBNRv5_quasi_precessing_spin_angular_momentum.py](../../../nrpy/infrastructures/BHaH/seobnr/dynamics/SEOBNRv5_quasi_precessing_spin_angular_momentum.py) - `register_CFunction_SEOBNRv5_quasi_precessing_spin_angular_momentum`, reduced Eq. (65) evaluated on the supplied state
- [seobnr_spin_sampling_check.py](../../../nrpy/examples/tests/seobnr_spin_sampling_check.py) - `PROFILES`, `generate`, `DRIVER`, `point_metrics`, `measure_output`, `bounds`, and `refinement_metrics`
- [Khalil et al., arXiv:2303.18143v2](https://arxiv.org/abs/2303.18143v2) - Eqs. (4)-(7), (42), (44), (49a), (51)-(54), (60), (64)-(67), (69), (71)-(72), (86)-(88), and the PHM selection following Eq. (77)
- [Hamiltonian.m](https://arxiv.org/src/2303.18143v2/anc/Hamiltonian.m) - `ASSplane` and orbit averaging under `Hamiltonian with partial precessing-spin dynamics (Sec. III.A)`
- [PNexp_EOMs.m](https://arxiv.org/src/2303.18143v2/anc/PNexp_EOMs.m) - `Notation`, `L`, spin-precession frequencies, `lNdotS1S2`, `lNdotRR`, `lNdot`, and `vdot`
- [SEOBNRv5 dynamics paper landing page](https://arxiv.org/abs/2303.18143) - unversioned background; the equation citations above use the separately registered v2 paper and supplements

## See Also

- Parent: [SEOBNR And BOB](index.md)
- See also: [Aligned-Spin Hamiltonian](aligned-spin-hamiltonian.md)
- See also: [Precessing Rotations And Ringdown](precessing-rotations-and-ringdown.md)
- See also: [BOB Waveforms](bob-waveforms.md)
- See also: [SEOBNR BOB Generated Library](../../infrastructures/bhah/seobnr-bob-generated-library.md)
- Validated by: [Trusted Expression Pipeline](../trusted-expression-pipeline.md)
- Validated by: [Generated Project CI](../../validation/generated-project-ci.md)
