# Grids, Coordinates, And Reference Metrics

> BHaH CFunction registration for numerical grid parameters, CFL timesteps, `rfm_precompute`, `GeneralRFM` fisheye maps, coordinate converters, and `CoordSystem_hash` wrappers. · Status: confirmed
> Up: [BHaH](index.md)

## Summary

BHaH grid initialization registers per-grid coordinate parameters, allocates cell-centered `xx[3]` arrays for independent or multipatch grids, computes CFL-limited timesteps, populates ordinary `rfm_struct` or `GeneralRFM` `AUXEVOL` reference-metric data, and registers `xx_to_Cart` / `Cart_to_xx` converters with runtime `CoordSystem_hash` dispatchers.

## Detail

### Grid Parameters, Multi-Grid Topologies, And CFL Timestep

`numerical_grids_and_timestep.py::register_CFunctions` registers per-grid parameters `Nxx*`, `Nxx_plus_2NGHOSTS*`, `xxmin*`, `xxmax*`, `dxx*`, `invdxx*`, `convergence_factor`, `CoordSystem_hash`, `grid_idx`, and `gridname`. `numerical_grid_params_Nxx_dxx_xx()` initializes default `Nxx` from `Nxx_dict`, applies optional runtime `Nx[]` overrides, multiplies counts by `commondata->convergence_factor` except along symmetry axes with `Nxx == 2`, evaluates `xxmin*`/`xxmax*` from reference-metric parameters, computes `dxx*` and `invdxx*`, and allocates cell-centered `xx[3]` arrays (allocating device `xx` and copying `d_params` on CUDA).

`numerical_grids_and_timestep()` handles `"independent grid(s)"` directly (setting `gridname`, `CoordSystem_hash`, `grid_physical_size`, per-coordinate initializers, `NUMGRIDS`, `grid_idx`, and initial `nn`, `nn_0`, `t_0`, `time`) and delegates `"multipatch"` to `multipatch_grids_set_up()`.

Grid setup checks scaled dimensions and index ranges before allocating the coordinate arrays. Unsplit grids use signed `int` offsets for points and fields. See [superB grid decomposition](../superb/grids-boundaries-mol-and-initial-data.md#chare-grid-decomposition-ghost-exchange-and-nonlocal-curvibcs) for distributed grids. With curvilinear boundary conditions, quadratic extrapolation requires at least three interior cells along outer-boundary directions. Wedges have outer faces in all directions. `RingHoleySinhSpherical` has radial and polar outer faces and needs at least `2 NGHOSTS` polar cells. Full spherical grids can retain two cells in each angular direction. See [Curvilinear Boundaries And Stencils](curvilinear-boundaries-and-stencils.md) for the angular grid requirements. The standard CFL routine checks that the Courant factor and candidate timestep are finite and positive.

Evidence (descriptive behavior): `numerical_grids_and_timestep.py::register_CFunction_numerical_grid_params_Nxx_dxx_xx`, `numerical_grids_and_timestep.py::_gridfunction_index_checks` and `numerical_grids_and_timestep.py::register_CFunction_cfl_limited_timestep`

When CFL calculation is enabled, `cfl_limited_timestep()` sets `commondata->dt = min(commondata->dt, ds_min * commondata->CFL_FACTOR)` across active grids by evaluating `ds_min_single_pt()` from reference-metric scale factors on standard coordinate systems, from the metric diagonal on forward `GeneralRFM` fisheye providers, or from inverse-map coordinate-line spacing on `GeneralRFM_inverse_fisheyeN*`. Multipatch setups (`gridding_approach == "multipatch"`) also register `ds_min_single_pt()` alongside `ds_min_radial_like_dirns_single_pt()` (`register_CFunction_ds_min_radial_like_dirns_single_pt`), which evaluates minimum spacing across `rfm.radial_like_dirns` (non-angular coordinate axes: `[0]` spherical/wedge, `[0, 1]` SymTP/prolate-spheroidal, `[0, 2]` cylindrical, `[0, 1, 2]` Cartesian and supported `GeneralRFM` fisheye providers) for regrid and masking support.

Evidence (descriptive behavior): `numerical_grids_and_timestep.py::register_CFunctions`; `numerical_grids_and_timestep.py::register_CFunction_cfl_limited_timestep`; `numerical_grids_and_timestep.py::register_CFunction_ds_min_radial_like_dirns_single_pt`.

### Reference-Metric Precompute And Fisheye Parameters

Standard non-`GeneralRFM` precompute (`rfm_precompute.py`) identifies coordinate-dependent reference-metric subexpressions, defines `rfm_struct`, and registers host/CUDA `rfm_precompute_malloc`, `rfm_precompute_defines`, and `rfm_precompute_free`. For AVX-512, `READ_SIMD_RFM` masks lanes beyond the allocated radial or first-coordinate row of a precomputed array. Gridfunction accesses use separate SIMD operations.

Evidence (descriptive behavior): `rfm_precompute.py::ReferenceMetricPrecompute` and `simd_intrinsics.h::READ_SIMD_RFM`

For `GeneralRFM_fisheyeN*` and `GeneralRFM_spheroidal_fisheyeN*`, `generalrfm_precompute.py` stores `ghatDD`, `ghatUU`, `detgammahat`, `ghatDDdD`, and `ghatDDdDD` in `AUXEVOL` gridfunctions, rejecting CUDA and unsupported providers. `generalrfm_cart_to_xx.py` registers a coordinate-specialized `generalrfm_Cart_to_xx` solver returning nonzero on non-convergence. The radial provider inverts one physical radius; the spheroidal provider solves for one raw radius and recovers the xy and z raw coordinates with separate scale factors. `fisheye/phys_params_to_fisheye.py` registers physical fisheye `CodeParameter` entries in `commondata_struct` and emits post-`params_struct_set_to_default()` conversion hooks. The radial conversion computes `fisheye_a*`, `fisheye_R*`, `fisheye_s*`, and `fisheye_c`; the spheroidal conversion computes separate `fisheye_xy_*` and `fisheye_z_*` parameters.

Evidence (descriptive behavior): `generalrfm_precompute.py`; `generalrfm_cart_to_xx.py`; `fisheye/phys_params_to_fisheye.py`.

For `GeneralRFM_inverse_fisheyeN*`, grid initialization copies physical layer
parameters into `params_struct`. `inverse_fisheye_phys_Rj` sets the equatorial
center and `inverse_fisheye_phys_Rzj` sets the polar center; a zero polar center
selects the equatorial center, giving the spherical map with default polar
centers. Grid initialization normalizes the coordinate scale. `generalrfm_precompute.py`
stores the reference metric and its first two derivatives in `AUXEVOL`.

Evidence (descriptive behavior): `numerical_grids_and_timestep.py::register_CFunction_numerical_grid_params_Nxx_dxx_xx`; `generalrfm_precompute.py::register_CFunction_generalrfm_precompute`.

`generalrfm_cart_to_xx.py` evaluates the explicit physical-to-computational map;
the computational-to-physical map uses a numerical inverse along each ray.

Evidence (descriptive behavior): `generalrfm_cart_to_xx.py::register_CFunction_generalrfm_Cart_to_xx`; `inverse_fisheye.py::register_CFunctions`.

### Coordinate Converters And Hash Dispatch Wrappers

`xx_tofrom_Cart.py` registers `register_CFunction_xx_to_Cart` and `register_CFunction_Cart_to_xx_and_nearest_i0i1i2_assume_valid` (`GeneralRFM` CUDA is unsupported). On independent grids, the inverse subtracts `Cart_origin*` and computes `xx`; if `Cart_to_i0i1i2 == NULL` it returns before float-to-int conversion, otherwise it computes nearest indices from `xxmin`, `dxx`, and `NGHOSTS` assuming an in-domain point without coordinate bounds checks (which remain prohibited unless explicitly requested; see [Contribution Style And Static Analysis](../../architecture/contribution-style-and-static-analysis.md)). On multipatch grids with `params->grid_rotates`, inverse conversion applies cumulative transpose `R^T` before origin/coordinate inversion and forward `xx_to_Cart` applies `R` afterward; each multipatch registrar registers only its duplicate-safe SO(3) matrix/`R` or `R^T` helper closure, while independent grids register none.

Full-source doctest baselines in `xx_tofrom_Cart.py` cover the independent-grid inverse for every non-`GeneralRFM` coordinate system, the independent-grid forward `xx_to_Cart` for every coordinate system except `LWedgeHSinhSph`, `UWedgeHSinhSph`, and `GeneralRFM_fisheyeN2` (whose printed C term order differs between SymPy 1.14 and SymPy 1.15), and the Cartesian multipatch OpenMP/CUDA variants; the `SinhSphericalv2n2`, `SinhCylindricalv2n2`, and `SinhSymTP` inverse comparisons use `__sympy_1_15` trusted files under SymPy 1.15 and later. OpenMP `GeneralRFM` fisheye inverse (`_run_generalrfm_fisheye_inverse_roundtrip_check`) compiles `REAL=float` and `REAL=double` C checks for finite round-trips and non-finite input failure. `rfm_wrapper_functions.py` emits unsuffixed dispatchers switching on `params->CoordSystem_hash` and writes uppercase coordinate hash macros to `BHaH_defines.h`.

The separate [Generated Project CI](../../validation/generated-project-ci.md) check compiles BHaH N1 and N8 spheroidal converters and checks their numerical round trips.

Evidence (generated evidence): `xx_tofrom_Cart.py::register_CFunction_xx_to_Cart`; `xx_tofrom_Cart.py::register_CFunction_Cart_to_xx_and_nearest_i0i1i2_assume_valid`; `xx_tofrom_Cart.py::_run_generalrfm_fisheye_inverse_roundtrip_check`; `rfm_wrapper_functions.py`.

## Sources

- [simd_intrinsics.h](../../../nrpy/helpers/simd_intrinsics.h) - `READ_SIMD_RFM`
- [coding_style.md](../../../coding_style.md) - `## Coordinate Bounds-Check Prohibition`
- [reference_metric.py](../../../nrpy/reference_metric.py) - `ReferenceMetric.radial_like_dirns`
- [numerical_grids_and_timestep.py](../../../nrpy/infrastructures/BHaH/numerical_grids_and_timestep.py) - `register_CFunctions`, `_gridfunction_index_checks`, `register_CFunction_numerical_grid_params_Nxx_dxx_xx`, `register_CFunction_numerical_grids_and_timestep`, `register_CFunction_cfl_limited_timestep`, `register_CFunction_ds_min_single_pt`, `register_CFunction_ds_min_radial_like_dirns_single_pt`
- [rfm_precompute.py](../../../nrpy/infrastructures/BHaH/rfm_precompute.py) - `ReferenceMetricPrecompute`, `register_CFunctions_rfm_precompute`
- [generalrfm_precompute.py](../../../nrpy/infrastructures/BHaH/generalrfm_precompute.py) - `register_CFunction_generalrfm_precompute`, `register_CFunctions_generalrfm_support`
- [generalrfm_cart_to_xx.py](../../../nrpy/infrastructures/BHaH/generalrfm_cart_to_xx.py) - `register_CFunction_generalrfm_Cart_to_xx`
- [inverse_fisheye.py](../../../nrpy/infrastructures/BHaH/inverse_fisheye.py) - `register_CFunctions`, `spacing_body`
- [phys_params_to_fisheye.py](../../../nrpy/infrastructures/BHaH/fisheye/phys_params_to_fisheye.py) - radial and spheroidal physical-parameter conversion functions and post-default hooks
- [xx_tofrom_Cart.py](../../../nrpy/infrastructures/BHaH/xx_tofrom_Cart.py) - `register_CFunction_Cart_to_xx_and_nearest_i0i1i2_assume_valid`, `register_CFunction_xx_to_Cart`, `_run_generalrfm_fisheye_inverse_roundtrip_check`
- [rfm_wrapper_functions.py](../../../nrpy/infrastructures/BHaH/rfm_wrapper_functions.py) - `get_CoordSystem_hash`, `register_CFunctions_CoordSystem_wrapper_funcs`

## See Also

- Depends on: [Reference Metrics](../../core/reference-metrics.md)
- Depends on: [Contribution Style And Static Analysis](../../architecture/contribution-style-and-static-analysis.md)
- See also: [Curvilinear Boundaries And Stencils](curvilinear-boundaries-and-stencils.md)
