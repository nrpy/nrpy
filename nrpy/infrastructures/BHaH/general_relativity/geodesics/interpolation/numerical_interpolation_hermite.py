"""
Generate the Hermite geometry wrapper for numerical photon evolution.

Author: Dalton J. Moone
        daltonmoone **at** gmail **dot** com
"""

from nrpy import c_function as cfc
from nrpy.infrastructures.BHaH import BHaH_defines_h as Bdefines_h
from nrpy.infrastructures.BHaH.general_relativity.geodesics.geodesic_codegen import (
    cylindrical_derivative_jacobian,
)
from nrpy.infrastructures.BHaH.general_relativity.geodesics.interpolation import (
    azimuthal_symmetry_spatial_hermite_interpolation as spatial,
)
from nrpy.infrastructures.BHaH.general_relativity.geodesics.interpolation import (
    temporal_hermite_interpolation as temporal,
)
from nrpy.infrastructures.BHaH.general_relativity.geodesics.photon.numerical_rkf45_cuda import (
    register_numerical_cuda_stage,
)
from nrpy.infrastructures.BHaH.general_relativity.geodesics.photon.rkf45_stage_update import (
    RKF45_STAGE_TIME_FRACTIONS,
)

_RECONSTRUCT_METRIC = r"""
// Reconstruct the metric and differentiate the same ADM factorization.
// Derivative rows contain coordinate time, native rho, and native z.
/**
 * Reconstruct the four-metric and differentiate the ADM factorization.
 *
 * @param[in] a Interpolated log lapse, shift, and Cholesky factors.
 * @param[in] d ADM derivatives with rows for time, native rho, and native z.
 * @param[in] l Lower triangular Cholesky factor of the spatial metric.
 * @param[out] g Cartesian metric on the stored azimuthal plane.
 * @param[out] dg Metric derivatives with rows for time, native rho, and native z.
 * @return Whether the lapse and Cholesky diagonal are positive.
 */
static inline NUMERICAL_GEOMETRY_HD bool hermite_decode_adm(const double a[10], const double d[3][10],
                               const double l[3][3], double g[4][4], double dg[3][4][4]) {
  const double lapse_squared = exp(2.0*a[0]);
  if (!(lapse_squared > 0.0 && l[0][0] > 0.0 && l[1][1] > 0.0 && l[2][2] > 0.0))
    return false;
  g[0][0] = -lapse_squared;
  for (int q = 0; q < 3; ++q)
    dg[q][0][0] = -2.0*lapse_squared*d[q][0];
  for (int j = 0; j < 3; ++j) {
    g[0][0] += a[1+j]*a[1+j];
    for (int q = 0; q < 3; ++q)
      dg[q][0][0] += 2.0*a[1+j]*d[q][1+j];
  } // END LOOP: shift magnitude
  double dl[3][3][3];
  for (int q = 0; q < 3; ++q) {
    const double derivative[3][3] = {
      {l[0][0]*d[q][4],0,0}, {d[q][5],l[1][1]*d[q][7],0}, {d[q][6],d[q][8],l[2][2]*d[q][9]}
    };
    memcpy(dl[q], derivative, sizeof(derivative));
  } // END LOOP: derivatives of L
  for (int i = 0; i < 3; ++i) {
    double shift = 0.0;
    for (int k = 0; k <= i; ++k)
      shift += l[i][k]*a[1+k];
    g[0][i+1] = g[i+1][0] = shift;
    for (int q = 0; q < 3; ++q) {
      double derivative = 0.0;
      for (int k = 0; k <= i; ++k)
        derivative += dl[q][i][k]*a[1+k] + l[i][k]*d[q][1+k];
      dg[q][0][i+1] = dg[q][i+1][0] = derivative;
    } // END LOOP: shift derivatives
    for (int j = 0; j < 3; ++j) {
      double component = 0.0;
      for (int k = 0; k < 3; ++k)
        component += l[i][k]*l[j][k];
      g[i+1][j+1] = component;
      for (int q = 0; q < 3; ++q) {
        double derivative = 0.0;
        for (int k = 0; k < 3; ++k)
          derivative += dl[q][i][k]*l[j][k] + l[i][k]*dl[q][j][k];
        dg[q][i+1][j+1] = derivative;
      } // END LOOP: spatial metric derivatives
    } // END LOOP: second spatial metric index
  } // END LOOP: first spatial metric index
  return true;
} // END FUNCTION: hermite_decode_adm

/**
 * Rotate Cartesian Christoffels from the stored plane to the query azimuth.
 *
 * @param[in] r Cartesian rotation matrix.
 * @param[in] ref Independent Christoffels on the stored azimuthal plane.
 * @param[out] out Independent Christoffels at the query azimuth.
 */
static inline NUMERICAL_GEOMETRY_HD void hermite_rotate_christoffels(const double r[4][4], const double ref[40], double out[40]) {
  double gamma[4][4][4];
  int n = 0;
  for (int a = 0; a < 4; ++a)
    for (int b = 0; b < 4; ++b)
      for (int c = b; c < 4; ++c)
        gamma[a][b][c] = gamma[a][c][b] = ref[n++];
  n = 0;
  for (int i = 0; i < 4; ++i)
    for (int j = 0; j < 4; ++j)
      for (int k = j; k < 4; ++k) {
        double value = 0.0;
        for (int a = 0; a < 4; ++a)
          for (int b = 0; b < 4; ++b) {
            const double weight = r[i][a] * r[j][b];
            if (weight == 0.0)
              continue;
            for (int c = 0; c < 4; ++c)
              value += weight * r[k][c] * gamma[a][b][c];
          } // END LOOP: rotate the first two indices
        out[n++] = value;
      } // END LOOP: independent Cartesian Christoffel components
} // END FUNCTION: hermite_rotate_christoffels

/**
 * Rotate the reconstructed metric and transform its derivatives to Cartesian coordinates.
 *
 * @param[in] params Reference-metric parameters.
 * @param[in] native Native coordinates of the query.
 * @param phi_ref Azimuth of the stored plane.
 * @param[in,out] adm Interpolated ADM factors restored to their physical values.
 * @param[in,out] d_adm Interpolated time and native spatial ADM derivatives.
 * @param[in] extra Interpolated stored time derivatives or Christoffels.
 * @param use_stored_d0 Whether to use the stored metric time derivatives.
 * @param[out] metric Independent Cartesian metric components.
 * @param[out] geometry Cartesian metric derivatives or Christoffels, when requested.
 * @return Whether the Cartesian metric and requested geometry are finite.
 */
static inline NUMERICAL_GEOMETRY_HD bool hermite_cartesian_geometry(
    const params_struct *params, const REAL native[3], double phi_ref,
    double adm[10], double d_adm[3][10], const double extra[40], bool use_stored_d0,
    double metric[10], double *geometry) {
  double angular[10] = {0};
  if (HERMITE_EXTRA_COMPONENTS != 40)
    restore_axisymmetric_sample(native[0], adm, d_adm[1], d_adm[2], d_adm[0], angular);
  const double l[3][3] = {
    {exp(adm[4]),0,0}, {adm[5],exp(adm[7]),0}, {adm[6],adm[8],exp(adm[9])}
  };
  double g[4][4], dg[3][4][4];
  if (!hermite_decode_adm(adm, d_adm, l, g, dg))
    return false;
  if (use_stored_d0) {
    int n = 0;
    for (int i = 0; i < 4; ++i)
      for (int j = i; j < 4; ++j)
        dg[0][i][j] = dg[0][j][i] = extra[n++];
  } // END IF: use saved metric time derivatives

  const double phi = native[1];
  const double c = cos(phi - phi_ref), s = sin(phi - phi_ref);
  const double rotation[4][4] = {{1,0,0,0}, {0,c,-s,0}, {0,s,c,0}, {0,0,0,1}};
  const double d_rotation[4][4] = {{0}, {0,-s,-c,0}, {0,c,-s,0}, {0}};
  const bool metric_derivatives = geometry != NULL && HERMITE_EXTRA_COMPONENTS != 40;
  double inverse_jacobian[3][3], angular_metric[4][4] = {{0}};
  if (metric_derivatives) {
    const REAL xx0 = native[0], xx1 = native[1], xx2 = native[2];
@INVERSE_JACOBIAN@
    // Form the rotation-dependent part of g/xx0 before rotating. The
    // transverse trace has zero angular derivative. Use expm1 to retain
    // (L_yy^2-L_xx^2)/xx0 even when L_yy rounds to L_xx.
    const double l00 = l[0][0], l11 = l[1][1];
    const double delta = 2.0*xx0*angular[7];
    const double exprel = delta == 0.0 ? 1.0 : expm1(delta)/delta;
    angular_metric[0][1] = angular_metric[1][0] = l00*angular[1];
    angular_metric[0][2] = angular_metric[2][0] = adm[5]*angular[1] + l11*angular[2];
    angular_metric[1][3] = angular_metric[3][1] = l00*angular[6];
    angular_metric[2][3] = angular_metric[3][2] = adm[5]*angular[6] + l11*angular[8];
    angular_metric[1][2] = angular_metric[2][1] = l00*angular[5];
    angular_metric[2][2] = adm[5]*angular[5] + 2.0*g[1][1]*angular[7]*exprel;
  } // END IF: Cartesian derivative transformation
  int n = 0;
  for (int i = 0; i < 4; ++i)
    for (int j = i; j < 4; ++j, ++n) {
      double value = 0.0, gradient[3] = {0}, d_phi = 0.0;
      for (int a = 0; a < 4; ++a)
        for (int b = 0; b < 4; ++b) {
          const double weight = rotation[i][a]*rotation[j][b];
          value += weight*g[a][b];
          if (metric_derivatives) {
            for (int q = 0; q < 3; ++q)
              gradient[q] += weight*dg[q][a][b];
            d_phi += (d_rotation[i][a]*rotation[j][b] + rotation[i][a]*d_rotation[j][b])*angular_metric[a][b];
          } // END IF: compute the rotated derivatives
        } // END LOOP: reference-plane metric components
      if (!isfinite(value))
        return false;
      metric[n] = value;
      if (metric_derivatives) {
        geometry[4*n] = gradient[0];
        for (int j_cart = 0; j_cart < 3; ++j_cart)
          geometry[4*n+1+j_cart] = inverse_jacobian[0][j_cart] * gradient[1] +
                                   inverse_jacobian[1][j_cart] * d_phi +
                                   inverse_jacobian[2][j_cart] * gradient[2];
      } // END IF: transform derivatives to Cartesian
    } // END LOOP: independent Cartesian metric components
  if (geometry != NULL) {
    if (HERMITE_EXTRA_COMPONENTS == 40)
      hermite_rotate_christoffels(rotation, extra, geometry);
    for (int j = 0; j < 40; ++j)
      if (!isfinite(geometry[j]))
        return false;
  } // END IF: check finite Cartesian geometry
  return true;
} // END FUNCTION: hermite_cartesian_geometry

/**
 * Interpolate a numerical metric and geodesic RHS geometry at one event.
 *
 * @param[in] commondata Photon evolution and interpolation parameters.
 * @param[in] params Numerical grid parameters.
 * @param[in] spatial_context Azimuth of the stored reference plane.
 * @param[in] window Numerical time window.
 * @param[in] cart Cartesian query coordinates.
 * @param time Query coordinate time.
 * @param[out] metric Independent Cartesian metric components.
 * @param[out] geometry Cartesian metric derivatives or Christoffels, when requested.
 * @return ACTIVE on success or the interpolation failure status.
 */
static inline NUMERICAL_GEOMETRY_HD termination_type_t hermite_geometry_at_point(
    const commondata_struct *commondata, const params_struct *params,
    const NumericalSpatialContext *spatial_context,
    const NumericalTimeWindowManager *window, const REAL cart[3], double time,
    double metric[10], double *geometry) {
  NumericalHermiteWeights temporal;
  uint64_t first_slice;
  if (!temporal_hermite_interpolation_weights(window, commondata->hermite_temporal_degree,
                                              time, &first_slice, &temporal))
    return FAILURE_TEMPORAL_INTERPOLATION;
  NumericalHermiteSpatialStencil spatial;
  if (!spatial_hermite_stencil(params, cart, commondata->hermite_spatial_degree, &spatial))
    return FAILURE_SPATIAL_INTERPOLATION;

  const uint64_t final_slice = time_window_manager_numerical_final_selected_slice(window);
  const uint64_t stride = window->time_slice_stride;
  const bool use_stored_d0 = HERMITE_EXTRA_COMPONENTS == 10 &&
      time >= window->slice_times[stride] && time <= window->slice_times[final_slice - stride];
  const bool need_metric_derivatives = geometry != NULL && HERMITE_EXTRA_COMPONENTS != 40;
  double adm[10] = {0}, d_adm[3][10] = {{0}}, extra[40] = {0};
  for (int j = 0; j < temporal.count; ++j) {
    const double weight = temporal.value[j];
    const double derivative = need_metric_derivatives && !use_stored_d0 ? temporal.derivative[j] : 0.0;
    if (weight == 0.0 && derivative == 0.0)
      continue;
    const uint64_t slice = first_slice + (uint64_t)j * window->time_slice_stride;
    const double *grid = time_window_manager_numerical_grid_ptr(window, slice);
    if (grid == NULL)
      return FAILURE_TEMPORAL_INTERPOLATION;
    const bool need_extra = geometry != NULL && weight != 0.0 &&
        (HERMITE_EXTRA_COMPONENTS == 40 || use_stored_d0);
    NumericalHermiteSlice result;
    const double *plane = NULL;
#if !NUMERICAL_CUDA_HERMITE
    if (window->adm_planes != NULL)
      plane = window->adm_planes[slice];
#endif
    if (!spatial_hermite_interpolate_slice(&spatial, grid, plane, need_metric_derivatives && weight != 0.0,
                                           need_extra, &result))
      return FAILURE_SPATIAL_INTERPOLATION;
    for (int n = 0; n < 10; ++n) {
      adm[n] += weight * result.adm[n];
      d_adm[0][n] += derivative * result.adm[n];
      d_adm[1][n] += weight * result.d_rho[n];
      d_adm[2][n] += weight * result.d_z[n];
    } // END LOOP: interpolate ADM factors in time
    if (need_extra)
      for (int n = 0; n < HERMITE_EXTRA_COMPONENTS; ++n)
        extra[n] += weight * result.extra[n];
  } // END LOOP: retained slices
  return hermite_cartesian_geometry(params, spatial.native, spatial_context->stored_phi_samples[0],
                                     adm, d_adm, extra, use_stored_d0, metric, geometry) ? ACTIVE : FAILURE_TEMPORAL_INTERPOLATION;
} // END FUNCTION: hermite_geometry_at_point
"""


def register_CFunction_numerical_interpolation_hermite(
    normalized_eom: bool = False,
    fast_light: bool = False,
    track_synthetic_slice_usage: bool = False,
    cuda_hermite: bool = False,
) -> None:
    """
    Register the Hermite interpolation wrapper for a photon chunk.

    :param normalized_eom: Whether the RKF45 stage time comes from the step.
    :param fast_light: Whether to evaluate geometry at the observer time.
    :param track_synthetic_slice_usage: Whether to record frozen-endpoint requests.
    :param cuda_hermite: Whether to register the Hermite CUDA stage launcher.
    """
    temporal.register_temporal_hermite_interpolation()
    spatial.register_azimuthal_symmetry_spatial_hermite_interpolation(cuda_hermite)
    inverse_jacobian = cylindrical_derivative_jacobian()
    Bdefines_h.register_BHaH_defines(
        "time_window_manager_numerical_spatial_hermite_wrapper",
        _RECONSTRUCT_METRIC.replace("@INVERSE_JACOBIAN@", inverse_jacobian),
    )
    time_params = (
        "const double *restrict d_integration_param_bundle, "
        "const double *restrict d_h, const int stage, "
        if normalized_eom
        else ""
    )
    time_expression = "d_f_bundle[i]"
    stage_weights = ""
    if fast_light:
        time_expression = "commondata->t_start"
    elif normalized_eom:
        stage_weights = f"const double stage_weights[6] = {RKF45_STAGE_TIME_FRACTIONS};"
        time_expression = (
            "d_integration_param_bundle[i] + d_h[i] * "
            "(stage >= 1 && stage <= 6 ? "
            "stage_weights[stage-1] : NAN)"
        )
    diagnostics_params = (
        "const long int *restrict d_photon_indices, "
        "synthetic_slice_usage_t *restrict diagnostic_by_photon, "
        if track_synthetic_slice_usage
        else ""
    )
    diagnostics = (
        r"""
    if (status == ACTIVE && commondata->perform_synthetic_slice_check &&
        d_photon_indices != NULL && diagnostic_by_photon != NULL) {
      synthetic_slice_usage_t *record = &diagnostic_by_photon[d_photon_indices[i]];
      const uint64_t final = time_window_manager_numerical_final_selected_slice(numerical_window);
      if (time < numerical_window->slice_times[0] && !record->used_lower_endpoint) {
        record->used_lower_endpoint = true;
        record->lower_request_time = time;
      } // END IF: first lower frozen-endpoint request
      if (time > numerical_window->slice_times[final] && !record->used_upper_endpoint) {
        record->used_upper_endpoint = true;
        record->upper_request_time = time;
      } // END IF: first upper frozen-endpoint request
    } // END IF: record frozen-endpoint requests
"""
        if track_synthetic_slice_usage
        else ""
    )
    interpolate_ray = r"""
    if (d_status[i] != ACTIVE)
      @SKIP_RAY@;
    const REAL cart[3] = {d_f_bundle[bundle_stride+i],
                         d_f_bundle[2*bundle_stride+i], d_f_bundle[3*bundle_stride+i]};
    @STAGE_WEIGHTS@
    const double time = @TIME@;
    double metric[10], geometry[40];
    const termination_type_t status = hermite_geometry_at_point(
        commondata, params, spatial_context, numerical_window, cart, time, metric,
        d_rhs_geometry_bundle != NULL ? geometry : NULL);
    if (status != ACTIVE)
      d_status[i] = status;
    for (int j = 0; j < 10; ++j)
      d_metric_bundle[j*bundle_stride+i] = status == ACTIVE ? metric[j] : NAN;
    if (d_rhs_geometry_bundle != NULL)
      for (int j = 0; j < 40; ++j)
        d_rhs_geometry_bundle[j*bundle_stride+i] = status == ACTIVE ? geometry[j] : NAN;
""".replace("@TIME@", time_expression).replace("@STAGE_WEIGHTS@", stage_weights)
    if cuda_hermite:
        arguments = {
            "commondata": "const commondata_struct *",
            "params": "const params_struct *",
            "spatial": "NumericalSpatialContext",
            "window": "NumericalTimeWindowManager",
            "d_f_bundle": "const double *",
            "d_status": "termination_type_t *",
        }
        if normalized_eom:
            arguments.update(
                {
                    "d_integration_param_bundle": "const double *restrict",
                    "d_h": "const double *restrict",
                    "stage": "const int",
                }
            )
        arguments.update(
            {
                "diagnostic_by_photon": "synthetic_slice_usage_t *",
                "d_metric_bundle": "double *",
                "d_rhs_geometry_bundle": "double *",
                "gradient_max": "double *",
                "rk_stage": "const int",
                "chunk_size": "const long int",
                "bundle_stride": "const long int",
            }
        )
        cuda_diagnostics = diagnostics.replace(
            "d_photon_indices != NULL && ", ""
        ).replace(
            "diagnostic_by_photon[d_photon_indices[i]]", "diagnostic_by_photon[i]"
        )
        register_numerical_cuda_stage(
            "numerical_hermite_stage_cuda",
            arguments,
            rf"""
    const NumericalSpatialContext *spatial_context = &spatial;
    const NumericalTimeWindowManager *numerical_window = &window;
    {interpolate_ray.replace("@SKIP_RAY@", "return")}
    {cuda_diagnostics}
    if (gradient_max != NULL && d_rhs_geometry_bundle != NULL && status == ACTIVE) {{
        double stage_max = 0.0;
        for (int k = 0; k < 40; ++k)
            stage_max = fmax(stage_max, fabs(geometry[k]));
        gradient_max[i] = rk_stage == 1 ? stage_max : fmax(gradient_max[i], stage_max);
    }} // END IF: accumulate metric derivative maximum
""",
            """Evaluate Hermite geometry on a CUDA photon chunk.
@param[in] commondata Photon integration parameters.
@param[in] params Numerical grid parameters.
@param spatial Stored azimuthal planes.
@param window Retained spacetime slices in device memory.
@param[in] d_f_bundle Intermediate photon state.
@param[in,out] d_status Per-photon interpolation status.
"""
            + (
                "@param[in] d_integration_param_bundle Coordinate times at the start of the attempt.\n"
                "@param[in] d_h Per-photon step sizes.\n"
                "@param stage Current stage for coordinate-time evaluation.\n"
                if normalized_eom
                else ""
            )
            + """@param[in,out] diagnostic_by_photon First frozen endpoint queries, if requested.
@param[out] d_metric_bundle Interpolated Cartesian metric.
@param[out] d_rhs_geometry_bundle Interpolated metric derivatives or Christoffels.
@param[in,out] gradient_max Maximum metric derivative over the attempted step.
@param rk_stage Current RKF45 stage for derivative diagnostics.
@param chunk_size Number of photons.
@param bundle_stride Distance between state components.
""",
            threads_per_block=64,
            subdirectory="interpolation",
        )
    cfc.register_CFunction(
        subdirectory="interpolation",
        includes=["BHaH_defines.h", "BHaH_function_prototypes.h"],
        desc="""Interpolate the numerical metric and geometry at each active photon state.

@param[in] commondata Photon integration parameters.
@param[in] params Numerical grid parameters.
@param[in] spatial_context Azimuth of the stored plane.
@param[in] numerical_window Retained spacetime slices.
@param[in] d_f_bundle Intermediate photon state.
@param[in,out] d_status Per-photon interpolation status.
@param[out] d_metric_bundle Interpolated Cartesian metric.
@param[out] d_rhs_geometry_bundle Interpolated metric derivatives or Christoffels, when requested.
@param chunk_size Number of photons in the current chunk.
@param bundle_stride Distance between state components.
"""
        + (
            "@param[in] d_integration_param_bundle Coordinate times at the start of the attempt.\n"
            "@param[in] d_h Per-photon step sizes.\n"
            "@param stage Current stage for coordinate-time evaluation.\n"
            if normalized_eom
            else ""
        )
        + (
            "@param[in] d_photon_indices Photon indices within the tile.\n"
            "@param[in,out] diagnostic_by_photon First frozen endpoint queries.\n"
            if track_synthetic_slice_usage
            else ""
        ),
        cfunc_type="void",
        name="numerical_interpolation_hermite",
        params=(
            "const commondata_struct *restrict commondata, "
            "const params_struct *restrict params, "
            "const NumericalSpatialContext *restrict spatial_context, "
            "const NumericalTimeWindowManager *restrict numerical_window, "
            "const double *restrict d_f_bundle, termination_type_t *restrict d_status, "
            f"{time_params}{diagnostics_params}double *restrict d_metric_bundle, "
            "double *restrict d_rhs_geometry_bundle, const long int chunk_size, const long int bundle_stride"
        ),
        body=r"""
  @UNUSED_STAGE@
  #pragma omp parallel for if(chunk_size > 1)
  for (long int i = 0; i < chunk_size; ++i) {
@INTERPOLATE_RAY@
@DIAGNOSTICS@
  } // END LOOP: active photons
""".replace("@INTERPOLATE_RAY@", interpolate_ray.replace("@SKIP_RAY@", "continue"))
        .replace("@DIAGNOSTICS@", diagnostics)
        .replace(
            "@UNUSED_STAGE@",
            (
                "(void)d_integration_param_bundle; (void)d_h; (void)stage;"
                if normalized_eom and fast_light
                else ""
            ),
        ),
        include_CodeParameters_h=False,
    )
