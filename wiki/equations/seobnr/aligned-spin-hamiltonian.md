# Aligned-Spin Hamiltonian

> Map the conservative SEOBNRv5 aligned-spin Hamiltonian quantities and derivative outputs. · Status: confirmed
> Up: [SEOBNR And BOB](index.md)

## Summary

The aligned-spin Hamiltonian page owns the conservative Effective-One-Body
dynamics implemented for SEOBNRv5 aligned-spin binaries. The source builds
symbolic expressions for the tortoise map, effective and real Hamiltonian
pieces, Hamiltonian derivatives, circular-orbit derivatives, and frequency-like
quantities used by waveform and orbital-evolution functions.

`Hreal` is the EOB energy divided by total mass; all `dHreal_*` outputs
differentiate `Hreal/nu` with a single normalization by the symmetric mass
ratio. The energy and tortoise-momentum conventions below refer to
[Khalil et al., arXiv:2303.18143v2](https://arxiv.org/abs/2303.18143v2).
The unversioned SEOBNRv5HM landing page remains model background. The implemented
scope is aligned-spin binary black holes.

## Detail

`SEOBNRv5_aligned_spin_Hamiltonian_quantities` declares the mass, aligned-spin,
radius, tortoise radial momentum, angular momentum, and calibration symbols
`m1`, `m2`, `chi1`, `chi2`, `r`, `prstar`, `pphi`, `a6`, and `dSO`. It stores
the symmetric mass ratio as `nu`, constructs the aligned-spin nonspinning,
spin-spin, and spin-orbit pieces, and exposes stable object outputs including
`xi`, `Aalign`, `Balignnp`, `Heven`, and `Hreal`.

### Canonical Derivatives

With `M = m1 + m2` and `nu = m1*m2/M**2`, the stored energy is
`Hreal = H_EOB/M`; the differentiated energy is `Hreal/nu = H_EOB/(M*nu)`.
The independent orbital variables `r`, `prstar`, and `pphi` are dimensionless.
The radial momentum substitution is `pr = prstar/xi`, following Eq. (42),
with `xi` from Eq. (44). Each partial derivative holds the other independent
orbital variables, masses, aligned spins, `a6`, and `dSO` fixed. In particular,
an `r` derivative holds `prstar` fixed while differentiating the `r` dependence
of `xi` inside `pr`.

| Public outputs | Differentiated expression |
| --- | --- |
| `dHreal_dr`, `dHreal_dprstar`, `dHreal_dpphi` | First partial derivatives of `Hreal/nu`. |
| `dHreal_dr_dr`, `dHreal_dr_dpphi` | Noncircular `rr` and mixed `r,pphi` second partial derivatives of `Hreal/nu`; differentiating the normalized first derivative introduces no further division by `nu`. |
| `dHreal_dr_circ`, `dHreal_dpphi_circ` | First derivatives after setting `prstar = 0` in `Hreal/nu`. |
| `dHreal_dr_dr_circ`, `dHreal_dr_dpphi_circ`, `dHreal_dpphi_dpphi_circ` | Second derivatives of that circular energy, again without another division by `nu`. |
| `dQalign_dprstar`, `dHoddbar_dr` | Auxiliary derivatives of `Qalign` and `Hodd/pphi`, respectively; these are separate from the `dHreal_*` energy derivatives. |

The class exposes no separate `r_dot` member.

Claim evidence:
- Claim: The listed aligned-spin `dHreal_*` outputs are partial derivatives of `Hreal/nu`, normalized once, with independent orbital variables, masses, spins, and calibration parameters held fixed as appropriate to each partial. `pr = prstar/xi`; `dQalign_dprstar` and `dHoddbar_dr` differentiate their auxiliary potentials, and there is no `r_dot` member.
- Role: descriptive behavior
- Deciding authority: [SEOBNRv5_aligned_spin_Hamiltonian.py](../../../nrpy/equations/seobnr/SEOBNRv5_aligned_spin_Hamiltonian.py), `SEOBNRv5_aligned_spin_Hamiltonian_quantities.__init__`
- Corroboration: [Khalil et al. v2](https://arxiv.org/abs/2303.18143v2), Eqs. (7), (42), and (44), supplies the energy and tortoise conventions; the constructor's doctests compare the noncircular Hessian with finite differences of `Hreal/nu` and its zero-radial-momentum restriction with circular derivatives.

The circular first derivatives, with the input orbital frequency subtracted
from `dHreal_dpphi_circ`, form the circular-orbit root residual. The circular
second derivatives supply its Jacobian when the derivative-based solver is
registered. The dissipative initial-condition function uses the noncircular
class attributes in `dLdr = -dHreal_dr_dr/dHreal_dr_dpphi`, and computes
`rdot_dyn = xi*dHreal_dprstar`.

Claim evidence:
- Claim: The circular residual and optional Jacobian use the listed circular derivatives; `SEOBNRv5_aligned_spin_radial_momentum_condition` uses the class's noncircular Hessian attributes through `-dHreal_dr_dr/dHreal_dr_dpphi` and the radial velocity `xi*dHreal_dprstar`.
- Role: descriptive behavior
- Deciding authority: [SEOBNRv5_aligned_spin_Hamiltonian_circular_orbit.py](../../../nrpy/infrastructures/BHaH/seobnr/initial_conditions/SEOBNRv5_aligned_spin_Hamiltonian_circular_orbit.py), `register_CFunction_SEOBNRv5_aligned_spin_Hamiltonian_circular_orbit`; [SEOBNRv5_aligned_spin_Hamiltonian_circular_orbit_dRHS.py](../../../nrpy/infrastructures/BHaH/seobnr/initial_conditions/SEOBNRv5_aligned_spin_Hamiltonian_circular_orbit_dRHS.py), `register_CFunction_SEOBNRv5_aligned_spin_Hamiltonian_circular_orbit_dRHS`; [SEOBNRv5_aligned_spin_radial_momentum_condition.py](../../../nrpy/infrastructures/BHaH/seobnr/initial_conditions/SEOBNRv5_aligned_spin_radial_momentum_condition.py), `register_CFunction_SEOBNRv5_aligned_spin_radial_momentum_condition`
- Corroboration: [SEOBNRv5_aligned_spin_Hamiltonian.py](../../../nrpy/equations/seobnr/SEOBNRv5_aligned_spin_Hamiltonian.py), `SEOBNRv5_aligned_spin_Hamiltonian_quantities.__init__`, defines the expressions passed to C generation; its Hessian doctests do not execute these generated callers.

### Expression Checks

The constructor's doctests require exact equality between the noncircular
`rr` and `r,pphi` derivatives at `prstar = 0` and the independently restricted
circular derivatives. A nonspinning `q = 2`, `r = 12`, `prstar = -0.02`,
`pphi = sqrt(12)`, `a6 = dSO = 0` input compares both noncircular second
derivatives with high-precision finite differences of `Hreal/nu`.

Running the module as a script executes those doctests, then processes the
class `__dict__` through the trusted-expression helper and compares it with the
sibling `trusted_dict`. That sampled regression comparison is distinct from
the derivative checks. Neither route integrates an orbit or establishes
waveform accuracy. [Generated Project CI](../../validation/generated-project-ci.md)
describes the configured generated-C comparisons.

## Sources

- [SEOBNRv5_aligned_spin_Hamiltonian.py](../../../nrpy/equations/seobnr/SEOBNRv5_aligned_spin_Hamiltonian.py) - `SEOBNRv5_aligned_spin_Hamiltonian_quantities`
- [validate_expressions.py](../../../nrpy/validate_expressions/validate_expressions.py) - `process_dictionary_of_expressions`, `compare_or_generate_trusted_results`
- [SEOBNRv5_aligned_spin_Hamiltonian.py](../../../nrpy/equations/seobnr/tests/SEOBNRv5_aligned_spin_Hamiltonian.py) - `trusted_dict`
- [SEOBNRv5_aligned_spin_Hamiltonian_circular_orbit.py](../../../nrpy/infrastructures/BHaH/seobnr/initial_conditions/SEOBNRv5_aligned_spin_Hamiltonian_circular_orbit.py) - `register_CFunction_SEOBNRv5_aligned_spin_Hamiltonian_circular_orbit`
- [SEOBNRv5_aligned_spin_Hamiltonian_circular_orbit_dRHS.py](../../../nrpy/infrastructures/BHaH/seobnr/initial_conditions/SEOBNRv5_aligned_spin_Hamiltonian_circular_orbit_dRHS.py) - `register_CFunction_SEOBNRv5_aligned_spin_Hamiltonian_circular_orbit_dRHS`
- [SEOBNRv5_aligned_spin_radial_momentum_condition.py](../../../nrpy/infrastructures/BHaH/seobnr/initial_conditions/SEOBNRv5_aligned_spin_radial_momentum_condition.py) - `register_CFunction_SEOBNRv5_aligned_spin_radial_momentum_condition`
- [Khalil et al., arXiv:2303.18143v2](https://arxiv.org/abs/2303.18143v2) - Eqs. (7), (42), and (44), energy and tortoise-momentum conventions
- [SEOBNRv5HM paper landing page](https://arxiv.org/abs/2303.18039) - aligned-spin waveform-model background; the energy and tortoise conventions use the separately registered dynamics paper above

## See Also

- Parent: [SEOBNR And BOB](index.md)
- See also: [Aligned-Spin Calibration And Remnant](aligned-spin-calibration-and-remnant.md)
- See also: [Aligned-Spin Waveforms](aligned-spin-waveforms.md)
- See also: [Precessing Dynamics](precessing-dynamics.md)
- See also: [SEOBNR BOB Generated Library](../../infrastructures/bhah/seobnr-bob-generated-library.md)
- Validated by: [Trusted Expression Pipeline](../trusted-expression-pipeline.md)
- Validated by: [Generated Project CI](../../validation/generated-project-ci.md)
