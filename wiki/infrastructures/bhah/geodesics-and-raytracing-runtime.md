# Geodesics And Raytracing Runtime

> Explain BHaH geodesic integration, numerical spacetime interpolation, and photon diagnostics. · Status: confirmed
> Up: [BHaH](index.md)

## Summary

BHaH generates standalone massive and photon geodesic integrators. Massive particles use GSL. The photon integrators use split RKF45 kernels with analytic or numerical metrics. Numerical photon builds select Lagrange or Hermite interpolation of combined spacetime slices at generation time.

## Detail

### Observer And Photon Evolution

The shared photon initializer constructs a metric-orthonormal observer tetrad and sets the initial camera-frame energy magnitude to one. It converts the resulting direct four-momentum to normalized variables when requested. The [geodesic equations](../../equations/general-relativity/geodesics.md) define both state vectors and null constraints.

Numerical batches group active photons into coordinate-time slots. OpenMP uses one RKF45 workspace sized to the smaller of the tile's photon count and `BUNDLE_CAPACITY`, with one array segment per state component. The RKF45 controller accepts or rejects each photon individually. On acceptance, the direct EOM refreshes the metric with the attempt's interpolation selection and evaluates `ln|alpha p^0|`. The normalized EOM reads the same quantity from `u`. The evolution-measure stop uses an upper bound on this quantity. A separate `rkf45_max_consecutive_min_steps` limit counts attempts at the configured minimum step, including accepted attempts. The retry limit counts consecutive rejections.

Photon trajectory diagnostics use the dimensionless null residual. Direct evolution evaluates `g_mu_nu p^mu p^nu / (alpha p^0)^2`. Normalized evolution evaluates `gamma^ij Pi_i Pi_j - 1`. The numerical batch summary and both optional norm files use the magnitude at the final state or refined crossing. Interpolation failures during delayed diagnostics skip the affected measurement.

Evidence (descriptive behavior): `set_initial_conditions_kernel.py::set_initial_conditions_kernel`, `batch_integrator_numerical.py::batch_integrator_numerical`, and `rkf45_finalize_and_control_kernel.py::rkf45_finalize_and_control_kernel`.

The analytical and numerical batch dashboards report a smoothed wall-clock rate of RKF45 attempts on OpenMP and CUDA. Each update counts retryable rejections in the completed chunk and divides by the number of attempts in that chunk. Numerical runs distinguish spatial and temporal interpolation failures from RKF45 error-control rejections. Analytical runs report RKF45 error-control rejections.

Evidence (descriptive behavior): `batch_integrator_analytical.py::batch_integrator_analytical` and `batch_integrator_numerical.py::batch_integrator_numerical`.

The generated massive-particle GSL wrapper evaluates the Christoffels at the current state before calling the eight-component RHS.

Evidence (descriptive behavior): `ode_gsl_wrapper_massive.py`; corroboration: `calculate_ode_rhs_massive.py`.

### Numerical-Spacetime Interpolation

The time-window manager maps combined spacetime slices for the current scheduling slot, including the interpolation halo and backward lookahead. Stored times specify the actual temporal nodes. The nominal spacing contributes to the spacing of synthetic endpoint nodes. See [Raytracing Export](diagnostics-output-and-checkpointing.md#raytracing-export-and-progress-indicator) for the three stored data formats.

With `--cuda --interpolation-family hermite`, both CUDA streams share the retained slices. After both streams finish, the host keeps overlapping slices on the device. For each entering slice it encodes the ADM factors on the first interior azimuthal plane and uploads only those factors and any stored time derivatives or Christoffels. Fast light reuses the window containing `t_start`. The device evaluates Hermite geometry and RKF45 stages. The host controls the step size, checks events, and refines plane crossings.

Evidence (descriptive behavior): `numerical_rkf45_cuda.py::numerical_cuda_map_window` and `batch_integrator_numerical.py::batch_integrator_numerical`.

The reader uses the numerical file's ghost-zone count to index the stored grid. Startup checks that the grid supports the requested interpolation. The batch startup also checks the observer and escape-radius probes against the stored grid.

Spatial Lagrange interpolation uses the native radial and vertical coordinates of a `SinhCylindricalv2n2` grid with two stored azimuthal planes separated by pi. The stencil can include ghost cells. The interpolator rotates the reconstructed tensors from the reference plane to the target azimuth.

Evidence (descriptive behavior): `azimuthal_symmetry_spatial_lagrange_interpolation.py::register_CFunction_azimuthal_symmetry_spatial_lagrange_interpolation`; corroboration: `time_window_manager_numerical.py::time_window_manager_numerical`.

For `g4DD` and `g4DD_d0`, Lagrange factors out the signed native radius $u$ from $g_{0x}, g_{0y}, g_{xz}, g_{yz}$ and $u^2$ from $g_{xy}$ and $g_{yy}-g_{xx}$ at cell centers. Hermite factors the corresponding ADM variables. Both methods restore the radial powers by the product rule and combine $\partial_\phi g/u$ with the angular row of the inverse Jacobian scaled by $u$. This gives finite Cartesian derivatives on the axis without dividing by the query radius.

Evidence (descriptive behavior): `time_window_manager_numerical.py::restore_axisymmetric_sample`, `numerical_interpolation_hermite.py::hermite_cartesian_geometry`, and `geodesic_codegen.py::cylindrical_derivative_jacobian`.

Lagrange then interpolates in time. For `g4DD`, it differentiates the temporal metric polynomial. For `g4DD_d0`, it interpolates the stored coordinate-time derivatives. For `GammaUDD`, it interpolates the stored Christoffels. Outside the retained time range it samples the nearest endpoint. The `g4DD_d0` path sets the coordinate-time derivative slots to zero for frozen endpoint evaluations and synthetic endpoint nodes. The `GammaUDD` path reuses the stored endpoint Christoffels.

Evidence (descriptive behavior): `temporal_lagrange_interpolation.py::register_CFunction_temporal_lagrange_interpolation` and `photon_single_geodesic_integrator_numerical.py`.

With `perform_synthetic_slice_check` enabled, the numerical integrators record the first RKF45 geometry request that uses a synthetic Lagrange node or queries Hermite geometry beyond the first or last retained slice. The batch output is `light_blueprint_synthetic_slice_usage_XX_YY.bin`.

Evidence (descriptive behavior): `photon_batch_geodesic_integrator_numerical.py` and `main_batch.py::main`.

### Piecewise Hermite Interpolation

Hermite selects a spatial cell and time interval at each geometry query. It estimates shared knot derivatives from stencils with two more samples than the polynomial degree. The minimum retained time-slice count equals that stencil width. Spatial interpolation uses the two nonazimuthal coordinates on the first stored azimuthal plane and rotates the result to the query azimuth. Temporal interpolation uses the exact retained `.bin` times, including uneven gaps and any selected stride. Near the file limits, derivative stencils use the available real slices. At the first and last retained knots, the matched derivatives of the ADM factors are zero for the join to constant geometry.

The wrapper interpolates the log lapse, orthonormal shift, and spatial-metric Cholesky factors, then reconstructs the Cartesian metric. In `g4DD` mode it differentiates that metric. In `g4DD_d0` mode it interpolates stored coordinate-time derivatives on interior intervals. On the intervals adjoining frozen geometry, it differentiates the reconstructed metric in time. In `GammaUDD` mode it interpolates the stored Christoffels. Hermite skips the spatial mask. Its runtime spatial and temporal polynomial degrees are selected independently.

Evidence (descriptive behavior): `numerical_interpolation_hermite.py::hermite_geometry_at_point`; corroboration: `temporal_hermite_interpolation.py::temporal_hermite_interpolation_weights` and `time_window_manager_numerical.py::time_window_manager_numerical_init`.

### Fixed Stencils And The Temporal Step Limit

Lagrange chooses the native spatial center at the start of an attempt. It chooses the retained temporal node nearest the predicted midpoint, `t + h/2` in normalized evolution or `t + h*p^0/2` in direct evolution. The stages evaluate geometry at their own coordinates using those centers. A retry chooses the centers again after changing the step size. Hermite keeps the mapped-window step limit and chooses each stage's interpolation interval independently.

For temporal half-width `n > 0`, the runtime coordinate-time cap `H_t` is just below `(2*n-1)*delta_safe`, where `delta_safe` is the minimum spacing used by the retained and synthetic nodes. Normalized evolution caps `|h|` by `H_t`. Direct evolution caps it by `0.9*H_t/|p^0|` using the accepted start momentum. This predicts the time span when `p^0` varies. The initial and subsequent steps also obey `rkf45_h_max` and the mapped-window limit. A required cap below `rkf45_h_min` stops the photon after diagnostics for the last accepted step. Temporal half-width zero uses one node and disables the temporal travel cap.

Evidence (descriptive behavior): `time_window_manager_numerical.py::time_window_manager_numerical_temporal_step_limit` and `rkf45_finalize_and_control_kernel.py::rkf45_cap_numerical_step`.

### Spatial Node Exclusion For Numerical Photons

On the stored azimuthal plane selected at the start of an RKF45 attempt, the mask compares each spatial metric's Frobenius norm with the median norm of its neighboring stencil nodes multiplied by `numerical_spacetime_spatial_mask_threshold`. A norm strictly above this product on any selected time slice excludes that spatial node across the temporal stencil. Synthetic time nodes use the corresponding endpoint slice. Spatial half-width zero leaves the mask empty.

Evidence (descriptive behavior): `time_window_manager_numerical.py::time_window_manager_numerical_build_spatial_mask`.

With any exclusions, the spatial interpolator forms Lagrange weights along rho within each retained row, then along z across rows. Each row needs at least two retained nodes, and the z interpolation needs at least two usable rows. The derivatives come from that same reconstruction. An empty mask selects ordinary spatial interpolation. The temporal interpolation method stays the same for either reconstruction.

Evidence (descriptive behavior): `azimuthal_symmetry_spatial_lagrange_interpolation.py::spatial_lagrange_masked_weights`.

For positive spatial half-width, the numerical batch integrator prepares outlier flags for selected time slices as it maps them and reuses flags for slices shared by consecutive mappings. Each node on the two stored azimuthal planes has a flag for each possible stencil position at that node, such as a corner, an edge, or the interior. During an attempt, the mask reads the flag for each node's stencil position and combines the exclusions across the selected slices. The single-photon integrator computes the norms and medians directly on its selected stencil.

Evidence (descriptive behavior): `time_window_manager_numerical.py::time_window_manager_numerical_prepare_slice_outlier_flags`, `time_window_manager_numerical.py::time_window_manager_numerical_mmap_for_slot`, and `time_window_manager_numerical.py::time_window_manager_numerical_build_spatial_mask`.

Single and batch integrations retain the mask through the stages and accepted-step metric evaluations. The batch integrator rebuilds the mask for delayed diagnostics from the saved accepted stencil selection or the saved plane-crossing candidate. Numerical Brent refinement uses one selection for the full crossing bracket. A change of stencil or mask between attempts can change the reconstructed metric.

Evidence (descriptive behavior): `single_integrator_numerical.py::single_integrator_numerical`, `batch_integrator_numerical.py::batch_integrator_numerical`, and `find_plane_crossings_brent.py::plane_crossing_brent_refine_candidate`.

### Fixed-Time Geometry Sampling

With fast light, the numerical integrators map geometry at `t_start` while coordinate time and the integration parameter continue to evolve. Interior metric derivatives or Christoffels are evaluated at that sampling time. The same sampling time is used for refinement and diagnostics. The temporal travel cap is disabled.

Evidence (descriptive behavior): `batch_integrator_numerical.py::batch_integrator_numerical` and `single_integrator_numerical.py::single_integrator_numerical`.

### Metric-Gradient Tolerances

The `g4DD` and `g4DD_d0` modes can scale the absolute and relative RKF45 tolerances. Let `G` be the maximum absolute Cartesian metric derivative over successful stages of the attempted step. The multiplier is `max(tol_scale_min, 1/(1+L_sense*G))`. This measures coordinate-dependent variation. The normalized log-energy tolerance and the Brent tolerances are separate. With `tol_scale_min = 1` or `L_sense = 0`, the integrators skip the derivative scan.

Evidence (descriptive behavior): `rkf45_finalize_and_control_kernel.py::rkf45_finalize_and_control_kernel`, `batch_integrator_numerical.py::batch_integrator_numerical`, and `single_integrator_numerical.py::single_integrator_numerical`.

### Planes And Apparent Horizons

Plane side changes on accepted steps save the starting state and integration-parameter interval. After evolution, Brent refinement evaluates fifth-order RKF45 trials from that saved state. The first refined terminal crossing inside the specified radial bounds supplies the reported terminal event. A nonterminal crossing is kept if it precedes the selected terminal event.

Evidence (descriptive behavior): `event_detection_manager_kernel.py::event_detection_manager_kernel` and `find_plane_crossings_brent.py::find_plane_crossings_brent`.

If an apparent-horizon `.bin` is supplied, the numerical program validates its slice table against the spacetime data. It checks the observer state and accepted photon states using the photon coordinate time or `t_start` in fast light. A nonfinite lookup time returns `HORIZON_NOT_CHECKED`. Finite lookup times outside the retained slice times use the matching frozen geometry endpoint. At the upper endpoint, if the active horizon has no surface on that slice, the check uses its last saved surface at or before the endpoint.

Evidence (descriptive behavior): `puncture_diagnostics.py::apparent_horizons_open`, `puncture_diagnostics.py::apparent_horizons_classify`, and `event_detection_manager_kernel.py::event_detection_manager_kernel`.

The lookup checks the individual horizons before common-horizon detection and the common horizon afterward. For each active horizon, it subtracts the angularly interpolated surface radius from the photon radius measured from the saved surface origin. Between retained slices, it interpolates the signed radial gap and containment tolerance linearly in coordinate time. An exact slice match uses that slice alone. A horizon check with missing bracketing data is unavailable. A containing surface sets `STOP_CONDITION_INSIDE_APPARENT_HORIZON`. A refined earlier terminal plane can still supply the reported terminal event.

Evidence (descriptive behavior): `puncture_diagnostics.py::apparent_horizons_classify` and `event_detection_manager_kernel.py::event_detection_manager_kernel`.

With a combined apparent-horizon input file, the numerical integrators write the saved horizon checks from integration. The single integrator writes `horizon_diagnostics.txt`. The batch integrator writes a puncture ID byte, a horizon status byte, and a double-precision radial gap for each photon.

Evidence (descriptive behavior): `puncture_diagnostics.py::write_puncture_diagnostics`, `single_integrator_numerical.py::single_integrator_numerical`, and `batch_integrator_numerical.py::batch_integrator_numerical`.

## Sources

- [g4DD_metric.py](../../../nrpy/infrastructures/BHaH/general_relativity/geodesics/g4DD_metric.py) - g4DD_metric
- [ode_gsl_wrapper_massive.py](../../../nrpy/infrastructures/BHaH/general_relativity/geodesics/massive/ode_gsl_wrapper_massive.py) - ode_gsl_wrapper_massive
- [calculate_ode_rhs_massive.py](../../../nrpy/infrastructures/BHaH/general_relativity/geodesics/massive/calculate_ode_rhs_massive.py) - calculate_ode_rhs_massive
- [time_window_manager_numerical.py](../../../nrpy/infrastructures/BHaH/general_relativity/geodesics/interpolation/time_window_manager_numerical.py) - time_window_manager_numerical and its temporal cap and mask helpers
- [azimuthal_symmetry_spatial_lagrange_interpolation.py](../../../nrpy/infrastructures/BHaH/general_relativity/geodesics/interpolation/azimuthal_symmetry_spatial_lagrange_interpolation.py) - spatial Lagrange interpolation
- [numerical_interpolation_lagrange.py](../../../nrpy/infrastructures/BHaH/general_relativity/geodesics/interpolation/numerical_interpolation_lagrange.py) - Lagrange metric and geometry wrapper
- [numerical_interpolation_hermite.py](../../../nrpy/infrastructures/BHaH/general_relativity/geodesics/interpolation/numerical_interpolation_hermite.py) - Hermite metric and geometry wrapper
- [geodesic_codegen.py](../../../nrpy/infrastructures/BHaH/general_relativity/geodesics/geodesic_codegen.py) - scaled cylindrical inverse Jacobian
- [numerical_rkf45_cuda.py](../../../nrpy/infrastructures/BHaH/general_relativity/geodesics/photon/numerical_rkf45_cuda.py) - shared CUDA slice window and RKF45 stages
- [temporal_hermite_interpolation.py](../../../nrpy/infrastructures/BHaH/general_relativity/geodesics/interpolation/temporal_hermite_interpolation.py) - retained time-slice weights and knot derivatives
- [temporal_lagrange_interpolation.py](../../../nrpy/infrastructures/BHaH/general_relativity/geodesics/interpolation/temporal_lagrange_interpolation.py) - register_CFunction_temporal_lagrange_interpolation
- [set_initial_conditions_kernel.py](../../../nrpy/infrastructures/BHaH/general_relativity/geodesics/photon/set_initial_conditions_kernel.py) - set_initial_conditions_kernel
- [main_batch.py](../../../nrpy/infrastructures/BHaH/general_relativity/geodesics/photon/main_batch.py) - `main`, optional batch output files
- [batch_integrator_numerical.py](../../../nrpy/infrastructures/BHaH/general_relativity/geodesics/photon/batch_integrator_numerical.py) - batch_integrator_numerical
- [single_integrator_numerical.py](../../../nrpy/infrastructures/BHaH/general_relativity/geodesics/photon/single_integrator_numerical.py) - single_integrator_numerical
- [rkf45_finalize_and_control_kernel.py](../../../nrpy/infrastructures/BHaH/general_relativity/geodesics/photon/rkf45_finalize_and_control_kernel.py) - rkf45_finalize_and_control_kernel
- [event_detection_manager_kernel.py](../../../nrpy/infrastructures/BHaH/general_relativity/geodesics/photon/event_detection_manager_kernel.py) - event_detection_manager_kernel
- [find_plane_crossings_brent.py](../../../nrpy/infrastructures/BHaH/general_relativity/geodesics/photon/find_plane_crossings_brent.py) - find_plane_crossings_brent
- [puncture_diagnostics.py](../../../nrpy/infrastructures/BHaH/general_relativity/geodesics/photon/puncture_diagnostics.py) - horizon lookup, containment checks, and `write_puncture_diagnostics`

## See Also

- Depends on: [Geodesic Equations](../../equations/general-relativity/geodesics.md)
- Example: [Geodesic Raytracing](../../examples/geodesic-raytracing.md)
- See also: [Diagnostics Output And Checkpointing](diagnostics-output-and-checkpointing.md)
