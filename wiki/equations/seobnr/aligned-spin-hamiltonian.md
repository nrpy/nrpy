# Aligned-Spin Hamiltonian

> Map the conservative SEOBNRv5 aligned-spin Hamiltonian quantities and derivative outputs. · Status: confirmed
> Up: [SEOBNR And BOB](index.md)

## Summary

The aligned-spin Hamiltonian constructs conservative Effective-One-Body (EOB)
quantities for binary black holes. `Hreal` is the total EOB energy divided by
total mass; every `dHreal_*` output differentiates `Hreal/nu`, including the
Hessians, with only one normalization by the symmetric mass ratio. The energy
and tortoise conventions follow Khalil et al., arXiv:2303.18143v2.

## Detail

### Energy And Canonical Derivatives

`SEOBNRv5_aligned_spin_Hamiltonian_quantities` declares the mass, aligned-spin,
radius, tortoise radial momentum, angular momentum, and calibration symbols
`m1`, `m2`, `chi1`, `chi2`, `r`, `prstar`, `pphi`, `a6`, and `dSO`. It stores
the symmetric mass ratio as `nu`, constructs the aligned-spin nonspinning,
spin-spin, and spin-orbit pieces, and exposes stable object outputs including
`xi`, `Aalign`, `Balignnp`, `Heven`, and `Hreal`.

With `M = m1 + m2` and `nu = m1*m2/M**2`, `Hreal = H_EOB/M` and the
differentiated energy is `Hreal/nu = H_EOB/(M*nu)`. The independent orbital
variables `r`, `prstar`, and `pphi` are dimensionless. The tortoise substitution
is `prstar = xi*pr`, or `pr = prstar/xi`, from Eqs. (42) and (44). Each
canonical partial holds the other independent orbital variables, masses,
aligned spins, `a6`, and `dSO` fixed. An `r` derivative holds `prstar` fixed
and includes the radial dependence of `xi` inside `pr`.

Evidence (descriptive behavior): `seobnr/SEOBNRv5_aligned_spin_Hamiltonian.py::SEOBNRv5_aligned_spin_Hamiltonian_quantities.__init__`; corroboration: arXiv:2303.18143v2, Eqs. (7), (42), (44).

| Outputs | Differentiated expression |
| --- | --- |
| `dHreal_dr`, `dHreal_dprstar`, `dHreal_dpphi` | First partials of `Hreal/nu`. |
| `dHreal_dr_dr`, `dHreal_dr_dpphi` | Noncircular `rr` and mixed `r,pphi` second partials of `Hreal/nu`, without another division by `nu`. |
| `dHreal_dr_circ`, `dHreal_dpphi_circ` | First partials after setting `prstar = 0` in `Hreal/nu`. |
| `dHreal_dr_dr_circ`, `dHreal_dr_dpphi_circ`, `dHreal_dpphi_dpphi_circ` | Second partials of that circular energy, without another division by `nu`. |
| `dQalign_dprstar`, `dHoddbar_dr` | Auxiliary derivatives of `Qalign` and `Hodd/pphi`, respectively. |

Evidence (descriptive behavior): `seobnr/SEOBNRv5_aligned_spin_Hamiltonian.py::SEOBNRv5_aligned_spin_Hamiltonian_quantities.__init__`.

The class exposes no separate `r_dot` member. Its generated initial-condition
callers are described in [SEOBNR BOB Generated Library](../../infrastructures/bhah/seobnr-bob-generated-library.md#initial-conditions-and-post-adiabaticode-dynamics).

### Expression Checks

Constructor doctests require exact equality of the noncircular `rr` and
`r,pphi` derivatives at `prstar = 0` with the independently restricted circular
derivatives. High-precision finite differences of `Hreal/nu` check both Hessian
components at nonspinning `q = 2`, `r = 12`, `prstar = -0.02`,
`pphi = sqrt(12)`, `a6 = dSO = 0`.

Evidence (descriptive behavior): `seobnr/SEOBNRv5_aligned_spin_Hamiltonian.py::SEOBNRv5_aligned_spin_Hamiltonian_quantities.__init__` doctests.

The script entry point runs those doctests and then compares processed object
expressions with the sibling `trusted_dict`. This sampled regression is
separate from the derivative identities and finite-difference checks;
[Generated Project CI](../../validation/generated-project-ci.md) describes the
generated-C comparisons.

## Sources

- [SEOBNRv5_aligned_spin_Hamiltonian.py](../../../nrpy/equations/seobnr/SEOBNRv5_aligned_spin_Hamiltonian.py) - `SEOBNRv5_aligned_spin_Hamiltonian_quantities`
- [SEOBNRv5_aligned_spin_Hamiltonian.py](../../../nrpy/equations/seobnr/tests/SEOBNRv5_aligned_spin_Hamiltonian.py) - `trusted_dict`
- [Khalil et al., arXiv:2303.18143v2](https://arxiv.org/pdf/2303.18143v2) - Eqs. (7), (42), (44), energy and tortoise-momentum conventions
- [SEOBNRv5HM paper landing page](https://arxiv.org/abs/2303.18039) - aligned-spin waveform-model background

## See Also

- See also: [Aligned-Spin Calibration And Remnant](aligned-spin-calibration-and-remnant.md)
- See also: [Aligned-Spin Waveforms](aligned-spin-waveforms.md)
- Validated by: [Expression Validation Helpers](../../validation/expression-validation-helpers.md)
