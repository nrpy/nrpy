# Initial Data

> Map Cartesian and spherical ADM initial-data modules used by GR equation builders and infrastructure generators. · Status: confirmed
> Up: [General Relativity](index.md)

## Summary

NRPy's general-relativity initial-data modules construct ADM quantities, not
evolved BSSN RHSs. Both providers expose `gammaDD`, `KDD`, `alpha`, `betaU`,
and `BU`, plus the coordinate symbols used by the data. Callers pass
these ADM fields into `ADM_to_BSSN` or generated application setup code.

The Cartesian provider supports `BrillLindquist` and `Kasner`. The spherical
provider supports `UIUCBlackHole`, `StaticTrumpet`, `OffsetKerrSchild`, and the
linearized Teukolsky-wave modes `TeukolskyWave`, `TeukolskyWave21`, and
`TeukolskyWave22`.

## Detail

### `InitialData_Cartesian`: `BrillLindquist` And `Kasner`

`InitialData_Cartesian` initializes `gammaDD`, `KDD`, `alpha`, `betaU`, `BU`,
and the Cartesian symbols `x`, `y`, and `z`. `BrillLindquist` registers two
black-hole positions and masses, builds a conformally flat spatial metric, and
sets zero extrinsic curvature. `Kasner` delegates to
`kasner_adm_quantities`, which constructs diagonal Kasner-form ADM fields from
`KASNER_t0`, `KASNER_p1`, `KASNER_p2`, and `KASNER_p3`. The usual nonstatic
vacuum Kasner solution requires `sum_i p_i = sum_i p_i^2 = 1`; generic real
powers require positive time. The helper does not enforce these conditions.
For arbitrary exponents its vacuum Hamiltonian residual is
`((sum_i p_i)^2-sum_i p_i^2)/t^2`.

Evidence (descriptive behavior): `general_relativity/InitialData_Cartesian.py::kasner_adm_quantities`; corroboration: direct contraction of the returned diagonal `gammaDD` and `KDD` gives the displayed Hamiltonian residual; trusted expression samples do not enforce physical parameter conditions.

### `InitialData_Spherical`: `UIUCBlackHole`, `StaticTrumpet`, And `OffsetKerrSchild`

`InitialData_Spherical` initializes the same ADM outputs with spherical symbols
`r`, `th`, and `ph`. `UIUCBlackHole` registers `M` and `chi` and returns the
spinning-black-hole spatial metric and extrinsic curvature in the UIUC slicing.
Its `a=M*chi` and `sqrt(M^2-a^2)` require `M^2-a^2>=0` for real horizon radii,
or `abs(chi)<=1` for positive mass; the provider does not validate this input.

Evidence (descriptive behavior): `general_relativity/InitialData_Spherical.py::UIUCBlackHole`.

`StaticTrumpet` returns spherical trumpet data with its own lapse and radial
shift. `OffsetKerrSchild` registers `M`, `a`, and `r0`, uses the offset
Kerr-Schild radius `r + r0`, and returns ADM metric, extrinsic curvature,
lapse, radial shift, and zero `BU`.

For the `R0=M` StaticTrumpet solution, the lapse is
`alpha=r/(r+M)=exp(-2*phi)=W`. Ruchlin, Etienne, and Baumgarte pair these data
with `partial_0(alpha)=-alpha*(1-alpha)*K`, a lapse condition they describe
as consistent with staticity. [BSSN Family](bssn-family.md) documents the current
NRPy option-name mapping and its distinction from `BHSHarmonicSlicing`.

Evidence (scientific/interface requirement): `arXiv:1712.07658v2`, Eqs. (65), (67), and (69); corroboration: `general_relativity/InitialData_Spherical.py::StaticTrumpet`, for the lapse/conformal-factor identity only; none separate for the paper-defined evolution pairing.

### Gauge Handling And `TeukolskyWave`

Gauge handling is explicit. If an initial-data family does not define gauge
quantities, or if `override_gauge_with_standard=True`, the provider sets
`betaU` and `BU` to zero and computes the standard lapse from
`ADM_to_BSSN(..., compute_cf_only=True)`. The lapse branch follows
`EvolvedConformalFactor_cf`: `phi` uses `exp(-2*cf)`, `chi` uses `sqrt(cf)`,
and `W` uses `cf`.

The Teukolsky-wave families (`TeukolskyWave`, `TeukolskyWave21`, and
`TeukolskyWave22`) are the exception: they define their own gauge, with unit
lapse, zero shift, and zero `BU`, and reject
`override_gauge_with_standard=True` with a `ValueError`.

Evidence (descriptive behavior): `general_relativity/InitialData_Spherical.py::__init__` and `TeukolskyWave` (the deciding module's `__main__` checks the gauge values and the override rejection for all three modes).

The default `branch="regular"` wave is outgoing plus ingoing; its closed form
cancels `1/r^5` through `1/r` terms and loses floating-point precision as
`r -> 0`. `TeukolskyWave` therefore uses the Taylor series in `r` through
`r^24` for `r < 1/(2*sqrt(TW_lambda))` and the closed form exactly beyond it,
combined without branches, so the returned regular-branch expressions are
finite at `r = 0`. The `outgoing` and `ingoing` branches remain singular at
`r = 0`.

Evidence (descriptive behavior): `general_relativity/InitialData_Spherical.py::TeukolskyWave` (the deciding module's `__main__` checks finiteness at `r = 0`, exact agreement with the closed form beyond the switch radius, and agreement to `1e-13` just inside it).

### Trusted Files And Binary-Puncture Paths

The trusted files validate the public object state for each supported family:
Cartesian Brill-Lindquist and Kasner, plus spherical UIUCBlackHole,
StaticTrumpet, OffsetKerrSchild, and the three Teukolsky-wave modes. For the
Teukolsky-wave modes, each trusted file records only the default
`branch="regular"` object state at fixed numerical inputs, which fall inside
the near-origin series region; it covers neither
the `outgoing` and `ingoing` branches nor the `override_gauge_with_standard`
rejection. The separate `ADM_to_BSSN_StaticTrumpet` trusted file covers the
handoff from spherical ADM initial data into BSSN variables.

Evidence (descriptive behavior): `general_relativity/InitialData_Spherical.py::__main__` (its `compare_or_generate_trusted_results` loop over each `IDtype`); corroboration: `InitialData_Spherical_TeukolskyWave.py::trusted_dict`.

Two similarly named binary-puncture paths are outside these two provider
classes. [Conformally Flat Elliptic](../conformally-flat-elliptic.md) documents the
equation-side NRPyElliptic Bowen-York source and hyperbolic-relaxation
expressions. BHaH `TwoPunctures` is an external compact-object initial-data
library integration, not a subpackage of `nrpy/equations`; its generated-C
registration, persistent structure, interpolation, and cleanup belong to
[BHaH GR Initial Data And Psi4](../../infrastructures/bhah/gr-initial-data-and-psi4.md).
Neither path is evidence that these `InitialData_*` classes produce
TwoPunctures data.

## Sources

- [Ruchlin, Etienne, and Baumgarte, arXiv:1712.07658v2](https://arxiv.org/pdf/1712.07658v2) - Eqs. (65), (67), and (69), StaticTrumpet conformal factor, staticity-compatible lapse evolution, lapse, and shift
- [InitialData_Cartesian.py](../../../nrpy/equations/general_relativity/InitialData_Cartesian.py) - `InitialData_Cartesian`, `BrillLindquist`, `Kasner`, `kasner_adm_quantities`
- [InitialData_Spherical.py](../../../nrpy/equations/general_relativity/InitialData_Spherical.py) - `InitialData_Spherical`, `UIUCBlackHole`, `StaticTrumpet`, `OffsetKerrSchild`, `TeukolskyWave`
- [ADM_to_BSSN.py](../../../nrpy/equations/general_relativity/ADM_to_BSSN.py) - `ADM_to_BSSN`, `compute_cf_only`
- [InitialData_Cartesian_BrillLindquist.py](../../../nrpy/equations/general_relativity/tests/InitialData_Cartesian_BrillLindquist.py) - `trusted_dict`
- [InitialData_Cartesian_Kasner.py](../../../nrpy/equations/general_relativity/tests/InitialData_Cartesian_Kasner.py) - `trusted_dict`
- [InitialData_Spherical_UIUCBlackHole.py](../../../nrpy/equations/general_relativity/tests/InitialData_Spherical_UIUCBlackHole.py) - `trusted_dict`
- [InitialData_Spherical_StaticTrumpet.py](../../../nrpy/equations/general_relativity/tests/InitialData_Spherical_StaticTrumpet.py) - `trusted_dict`
- [InitialData_Spherical_OffsetKerrSchild.py](../../../nrpy/equations/general_relativity/tests/InitialData_Spherical_OffsetKerrSchild.py) - `trusted_dict`
- [InitialData_Spherical_TeukolskyWave.py](../../../nrpy/equations/general_relativity/tests/InitialData_Spherical_TeukolskyWave.py) - `trusted_dict`
- [InitialData_Spherical_TeukolskyWave21.py](../../../nrpy/equations/general_relativity/tests/InitialData_Spherical_TeukolskyWave21.py) - `trusted_dict`
- [InitialData_Spherical_TeukolskyWave22.py](../../../nrpy/equations/general_relativity/tests/InitialData_Spherical_TeukolskyWave22.py) - `trusted_dict`
- [ADM_to_BSSN_StaticTrumpet.py](../../../nrpy/equations/general_relativity/tests/ADM_to_BSSN_StaticTrumpet.py) - `trusted_dict`

## See Also

- See also: [Metric Conversions And Matter](metric-conversions-and-matter.md)
- See also: [BSSN Family](bssn-family.md)
- Validated by: [Expression Validation Helpers](../../validation/expression-validation-helpers.md)
