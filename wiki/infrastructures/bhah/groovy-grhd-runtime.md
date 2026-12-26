# GRoovy GRHD Runtime

> Explain how BHaH GRoovy registers and orchestrates generated GRHD runtime kernels. · Status: confirmed
> Up: [BHaH](index.md)

## Summary

GRoovy is the BHaH runtime leaf for general relativistic hydrodynamics. It
registers the metric, primitive, conserved, reconstructed, face-centered, flux,
temperature, entropy, and optional neutrino gridfunctions needed by generated
GRHD applications, then emits C kernels that connect NRPy's symbolic GRHD
expressions to GRHayL primitive recovery, EOS calls, reconstruction, and
interface flux routines.

Symbolic Valencia equations, characteristic speeds, and HLL flux formulas live
in `nrpy.equations.grhd`; GRoovy evaluates them to register BHaH C kernels.
GRHayL and EOS algorithms are an external dependency boundary: GRoovy passes
`ghl_parameters`, `ghl_eos_parameters`, `ghl_primitive_quantities`,
`ghl_conservative_quantities`, and `ghl_metric_quantities` to `ghl_*` calls but
does not define GRHayL recovery or EOS internals.

## Detail

### Gridfunctions, Source Terms, Reconstruction, And HLL Fluxes

`register_all_grhd_gridfunctions` is the usual first GRoovy registration call.
When `evolving_spacetime=True`, it imports the full BSSN set through
`BSSN_quantities[CoordSystem]`; otherwise it registers fixed-metric lapse,
conformal factor, trace curvature, conformal metric, traceless curvature, and
shift in `auxevol_gfs`. It always registers face-centered metric fields
`alpha_face`, `cf_face`, `h_faceDD`, and `vet_faceU`, velocity fields
`u4Ut`, reconstructed `u4rUt/u4lUt`, `rescaledvU`, and reconstructed
`rescaledvrU/rescaledvlU`.

The evolved hydrodynamic variables are `rho_star`, `tau_tilde`, and
`rescaledstildeD`. GRoovy also registers HLL flux storage
`rho_star_HLL_flux`, `tau_tilde_HLL_flux`, and
`rescaledStilde_flux_HLLD`, primitive storage `rhob`, `P`, and their right/left
reconstructed states. Temperature mode adds `Ye`, `temperature`, their
right/left states, `Ye_star`, and `Ye_star_HLL_flux`; entropy mode adds `S`,
right/left entropy states, `S_star`, and `S_star_HLL_flux`; neutrino mode adds
the NRPyLeakage optical depths, opacities and luminosities `lum_nue`,
`lum_anue` and `lum_nux`. GRoovy uses scalar double-precision CPU kernels,
orthogonal reference metrics and nonsingular cell centers. Register the
fields in their required storage groups before generating dependent kernels.
The scalar GRoovy registrars have no SIMD switch. The spacetime kernels
can still use SIMD. Supply `ghl.h` when writing `BHaH_defines.h` so the inline
`groovy_rescaled_metric` definition can initialize a `ghl_metric_quantities`
for face and cell calculations.

Evidence (descriptive behavior): `fluid.py::register_rescaled_metric`; corroboration: `calculate_HLL_flux_dirn_i.py::register_CFunction_calculate_HLL_flux_dirn_i`

`grhd_rhs_eval` first calls `calculate_all_source_terms` to initialize the
interior RHS by assignment, including the reference-metric connection terms.
For each flux direction it then interpolates the metric, reconstructs optional
entropy followed by the other primitives, evaluates HLL fluxes and adds
their divergence to the RHS.

Evidence (descriptive behavior): `grhd_rhs_eval.py::register_CFunction_grhd_rhs_eval` and `reconstruction_loop.py::_register_reconstruction_loops`

`interpolate_metric_gfs_to_cell_faces` uses a four-point cubic interpolant
for `hDD`, `vetU`, `alpha` and `cf` at the half step. This gives fourth-order
accuracy for smooth point values. Each thread keeps its own face data. The
kernel retries with a linear interpolant if the lapse, conformal factor,
shift or spatial metric fails validation. A second failure stops the run.

Evidence (descriptive behavior): `interpolate_metric_gfs_to_cell_faces.py::register_CFunction_interpolate_metric_gfs_to_cell_faces`

`reconstruction_loop` uses WENO-Z or MC, requiring at least three or two ghost
layers respectively. The metric interpolant needs two layers. GRHayL limits
each face state and computes its velocity and `u^0`. If necessary, the kernel
retries with the adjacent cell state. Only temperature evolution uses table
bounds on reconstructed density, electron fraction and entropy. Hybrid
entropy must be nonnegative.

Evidence (descriptive behavior): `reconstruction_loop.py::_register_reconstruction_loops` and `reconstruction_loop.py::_scheme_settings`

`calculate_HLL_flux_dirn_i` registers `calculate_HLL_fluxes_direction_0`,
`calculate_HLL_fluxes_direction_1` and `calculate_HLL_fluxes_direction_2`.
Each kernel checks the EOS results on both sides, computes the characteristic
speeds and supplies normalized weights and dissipation to `calculate_HLL_fluxes`.
For a speed sum below `1e-100` it uses equal speeds of `1e-100`, except when
exactly one speed is positive and the flux is purely upwind.

Evidence (descriptive behavior): `calculate_HLL_flux_dirn_i.py::register_CFunction_calculate_HLL_flux_dirn_i`

`calculate_flux_divergences` adds the flux-difference contribution back to the
RHS. It computes the reference-metric rescaling factors and their derivatives,
uses equation-side `GRHD_Equations` to build the rescaled physical flux
expressions needed for the divergence formula, then combines those with
neighboring HLL flux gridfunctions at `index` and `indexp1`. Momentum RHSs are
rescaled back into the evolved `rescaledstildeD` basis.

### Primitive/Conservative Conversions, Basis Transforms, And Boundaries

`primitives_to_conservatives_routine`, `compute_stress_energy_tensor` and
`calculate_all_source_terms` check the result of `ghl_compute_h_and_cs2`.
Temperature evolution evaluates the table at the supplied temperature and
stores bounded inputs and the resulting pressure before evaluating the
symbolic expressions. The stress kernel fills the symmetric `T4UU` fields
for BSSN. See [GRHD](../../equations/grhd.md#conserved-variables-fluxes-and-geometric-source-terms)
for the hybrid and tabulated definitions of `S_star`.

Evidence (descriptive behavior): `fluid.py::cell_thermodynamics`

`conservatives_to_primitives_routine` selects `Hybrid`, `HybridEntropy`,
`Tabulated` or `TabulatedEntropy`. Tabulated guesses use the transported
electron fraction. Robust tabulated entropy recovery ranks admissible
Palenzuela and Newman energy and entropy solutions by the mismatch in
recomputed conservatives after limiting. Fixed-temperature recovery uses
Palenzuela. Failed local recoveries can retry with valid interior neighbor
data or reset to atmosphere. Recovery finishes before a separate pass
rewrites the conservatives, so all neighbors see the same input.

Evidence (descriptive behavior): `conservatives_to_primitives_routine.py::_build_conservatives_to_primitives_routine_body` and `conservatives_to_primitives_routine.py::register_CFunction_conservatives_to_primitives_routine`

The spherical robust recovery reference checks generated C text. It does
not run GRHayL or measure recovery errors.

`basis_transform_rfm_basis_to_Cartesian` reads primitives, conservatives
and the metric for GRHayL. The neighbor reader
`basis_transform_rfm_basis_to_Cartesian__read_cons_only` omits primitives.
Each row of `Q = rfm.UnitVectors` gives a reference unit vector in Cartesian
components. Both readers apply `Q^T` to rescaled momentum and shift and
form the Cartesian spatial metric as `exp(4 phi) (I + Q^T h Q)`.
The full reader also rotates velocity. The first recovery pass and
`basis_transform_Cartesian_to_rfm_basis` use `Q` for the inverse rotation.

Evidence (descriptive behavior): `basis_transform_rfm_basis_to_Cartesian.py::register_CFunction_basis_transform_rfm_basis_to_Cartesian`; corroboration: `conservatives_to_primitives_routine.py::_build_store_recovered_primitives_code`

`compute_up_index_velocity_time_component_pointwise` uses GRHayL to limit
the Lorentz factor and update the velocity and `u4Ut`. Its registrar takes
no arguments. The same C function serves every orthogonal coordinate system.

Evidence (descriptive behavior): `compute_up_index_velocity_time_component_pointwise.py::register_CFunction_compute_up_index_velocity_time_component_pointwise`

`adjust_hydrodynamic_data` limits imported primitives and rebuilds the
conservatives from the limited state. It accepts zero density only for a
hybrid EOS with zero pressure and a positive density floor.
`compute_entropy` uses tabulated temperature or hybrid density and pressure.

Evidence (descriptive behavior): `adjust_hydrodynamic_data.py::register_CFunction_adjust_hydrodynamic_data` and `compute_entropy.py::register_CFunction_compute_entropy`

`apply_copy_and_outflow_bcs` copies scalar primitives from the nearest
interior point, zeros optional optical depths and opacities and removes inward transport
through each outer face using the metric dual of its normal covector.
If limiting the shifted velocity restores inflow, the kernel fixes
`v^k = 0` for the face direction `k`. It reduces only the tangential part
of `v + beta` and recomputes `u4Ut` with GRHayL. If even the minimum speed
exceeds the Lorentz limit, the kernel reports the incompatible conditions.
Inner boundaries require `set_parity_on_auxevol=True` to fill primitive fields
including `u4Ut` and optional optical depths and opacities through the parity map.

Evidence (descriptive behavior): `apply_copy_and_outflow_bcs.py::register_CFunction_apply_copy_and_outflow_bcs`

`diagnostics_nearest` writes `out0d-hydro` samples of primitives and
conservatives nearest the grid center, including the enabled temperature,
entropy and leakage columns. The header occupies its own line.

Evidence (descriptive behavior): `diagnostics_nearest.py::register_CFunction_diagnostics_nearest`

`hybrid_EoS_TOV_initial_data` registers BHaH `initial_data` for a hybrid-EOS
TOV run. It executes caller-provided GRHayL setup code, solves the TOV model
with `TOVola_solve`, converts spherical ADM data to BSSN through
`initial_data_reader__convert_ADM_Spherical_to_BSSN`, interpolates pointwise
TOV data through `TOVola_interp`, recovers pressure and baryon density with
`ghl_hybrid_compute_rho_cold_from_P_cold`, applies primitive limiting, stores
the data back in the rfm basis, writes `u4Ut`, and frees the TOV persistent
arrays.

## Sources

- [diagnostics_nearest.py](../../../nrpy/infrastructures/BHaH/GRoovy/diagnostics_nearest.py) - `register_CFunction_diagnostics_nearest`
- [compute_stress_energy_tensor.py](../../../nrpy/infrastructures/BHaH/GRoovy/compute_stress_energy_tensor.py) - `register_CFunction_compute_stress_energy_tensor`
- [fluid.py](../../../nrpy/infrastructures/BHaH/GRoovy/fluid.py) - `check_config`, `register_rescaled_metric`, `read_face_metric`, `cell_thermodynamics`, `normalize_velocity`
- [register_all_grhd_gridfunctions.py](../../../nrpy/infrastructures/BHaH/GRoovy/register_all_grhd_gridfunctions.py) - `register_all_grhd_gridfunctions`
- [grhd_rhs_eval.py](../../../nrpy/infrastructures/BHaH/GRoovy/grhd_rhs_eval.py) - `register_CFunction_grhd_rhs_eval`, `grhd_rhs_eval`
- [calculate_all_source_terms.py](../../../nrpy/infrastructures/BHaH/GRoovy/calculate_all_source_terms.py) - `register_CFunction_calculate_all_source_terms`, `calculate_all_source_terms`
- [interpolate_metric_gfs_to_cell_faces.py](../../../nrpy/infrastructures/BHaH/GRoovy/interpolate_metric_gfs_to_cell_faces.py) - `register_CFunction_interpolate_metric_gfs_to_cell_faces`, `interpolate_metric_gfs_to_cell_faces`
- [reconstruction_loop.py](../../../nrpy/infrastructures/BHaH/GRoovy/reconstruction_loop.py) - `_scheme_settings`, `_build_reconstruction_body`, `_register_reconstruction_loops`, `reconstruction_loop`, `reconstruction_entropy_loop`
- [calculate_HLL_flux_dirn_i.py](../../../nrpy/infrastructures/BHaH/GRoovy/calculate_HLL_flux_dirn_i.py) - `register_CFunction_calculate_HLL_flux_dirn_i`, `calculate_HLL_fluxes`
- [calculate_flux_divergences.py](../../../nrpy/infrastructures/BHaH/GRoovy/calculate_flux_divergences.py) - `register_CFunction_calculate_flux_divergences`, `calculate_flux_divergences`
- [primitives_to_conservatives_routine.py](../../../nrpy/infrastructures/BHaH/GRoovy/primitives_to_conservatives_routine.py) - `register_CFunction_primitives_to_conservatives_routine`, `primitives_to_conservatives_routine`
- [conservatives_to_primitives_routine.py](../../../nrpy/infrastructures/BHaH/GRoovy/conservatives_to_primitives_routine.py) - `_select_recovery_mode`, `_build_conservatives_to_primitives_routine_body`, `register_CFunction_conservatives_to_primitives_routine`, `conservatives_to_primitives_routine`
- [basis_transform_rfm_basis_to_Cartesian.py](../../../nrpy/infrastructures/BHaH/GRoovy/basis_transform_rfm_basis_to_Cartesian.py) - `register_CFunction_basis_transform_rfm_basis_to_Cartesian`, `basis_transform_rfm_basis_to_Cartesian`
- [basis_transform_rfm_basis_to_Cartesian__read_cons_only.py](../../../nrpy/infrastructures/BHaH/GRoovy/basis_transform_rfm_basis_to_Cartesian__read_cons_only.py) - `register_CFunction_basis_transform_rfm_basis_to_Cartesian__read_cons_only`, `basis_transform_rfm_basis_to_Cartesian__read_cons_only`
- [basis_transform_Cartesian_to_rfm_basis.py](../../../nrpy/infrastructures/BHaH/GRoovy/basis_transform_Cartesian_to_rfm_basis.py) - `register_CFunction_basis_transform_Cartesian_to_rfm_basis`, `basis_transform_Cartesian_to_rfm_basis`
- [compute_up_index_velocity_time_component_pointwise.py](../../../nrpy/infrastructures/BHaH/GRoovy/compute_up_index_velocity_time_component_pointwise.py) - `register_CFunction_compute_up_index_velocity_time_component_pointwise`, `compute_up_index_velocity_time_component_pointwise`
- [adjust_hydrodynamic_data.py](../../../nrpy/infrastructures/BHaH/GRoovy/adjust_hydrodynamic_data.py) - `register_CFunction_adjust_hydrodynamic_data`, `adjust_hydrodynamic_data`
- [compute_entropy.py](../../../nrpy/infrastructures/BHaH/GRoovy/compute_entropy.py) - `register_CFunction_compute_entropy`, `compute_entropy`
- [apply_copy_and_outflow_bcs.py](../../../nrpy/infrastructures/BHaH/GRoovy/apply_copy_and_outflow_bcs.py) - `register_CFunction_apply_copy_and_outflow_bcs`, `apply_copy_and_outflow_bcs`
- [hybrid_EoS_TOV_initial_data.py](../../../nrpy/infrastructures/BHaH/GRoovy/hybrid_EoS_TOV_initial_data.py) - `register_CFunction_hybrid_EoS_TOV_initial_data`, `initial_data`
- [GRHD_equations.py](../../../nrpy/equations/grhd/GRHD_equations.py) - `GRHD_Equations`, `construct_all_equations`
- [HLL_fluxes.py](../../../nrpy/equations/grhd/HLL_fluxes.py) - `calculate_HLL_fluxes`

## See Also

- See also: [GR Evolution And Constraints](gr-evolution-and-constraints.md)
- Depends on: [GRHD](../../equations/grhd.md)
- Depends on: [Metric Conversions And Matter](../../equations/general-relativity/metric-conversions-and-matter.md)
