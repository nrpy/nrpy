"""Generate the Hermite geometry wrapper for numerical photon evolution."""

from nrpy import c_function as cfc
from nrpy.helpers.generic import copy_files
from nrpy.infrastructures.BHaH.general_relativity.geodesics.interpolation import (
    azimuthal_symmetry_spatial_hermite_interpolation as spatial,
)
from nrpy.infrastructures.BHaH.general_relativity.geodesics.interpolation import (
    temporal_hermite_interpolation as temporal,
)

_RECONSTRUCT_METRIC = r"""
// Reconstruct the metric and differentiate the same ADM factorization.
// Derivative rows contain coordinate time, native rho, and native z.
static NUMERICAL_GEOMETRY_HD bool hermite_decode_adm(const double a[10], const double d[3][10],
                               double g[4][4], double dg[3][4][4]) {
  const double lapse_squared = exp(2.0*a[0]);
  const double l[3][3] = {
    {exp(a[4]),0,0}, {a[5],exp(a[7]),0}, {a[6],a[8],exp(a[9])}
  };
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

// d/dx of the SinhCylindricalv2n2 rho or z map in native coordinate x.
static NUMERICAL_GEOMETRY_HD double hermite_sinh_jacobian(double x, double width, double amplitude, double slope) {
  return slope + (amplitude-slope)/sinh(1.0/width) *
      (2.0*x*sinh(x/width) + x*x*cosh(x/width)/width);
} // END FUNCTION: hermite_sinh_jacobian

static NUMERICAL_GEOMETRY_HD void hermite_rotate_christoffels(const double r[4][4], const double ref[40], double out[40]) {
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

static NUMERICAL_GEOMETRY_HD bool hermite_cartesian_geometry(
    const params_struct *params, const REAL native[3], double phi_ref, double rho,
    const double adm[10], const double d_adm[3][10], const double extra[40],
    double metric[10], double *geometry) {
  double g[4][4], dg[3][4][4];
  if (!hermite_decode_adm(adm, d_adm, g, dg))
    return false;
  if (HERMITE_EXTRA_COMPONENTS == 10) {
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
  const double c_phi = cos(phi), s_phi = sin(phi);
  const double rho_jacobian = hermite_sinh_jacobian(native[0], params->SINHWRHO, params->AMPLRHO, params->rho_slope);
  const double z_jacobian = hermite_sinh_jacobian(native[2], params->SINHWZ, params->AMPLZ, params->z_slope);
  if (metric_derivatives && !(rho_jacobian > 0.0 && z_jacobian > 0.0))
    return false;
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
            d_phi += (d_rotation[i][a]*rotation[j][b] + rotation[i][a]*d_rotation[j][b])*g[a][b];
          } // END IF: compute the rotated derivatives
        } // END LOOP: reference-plane metric components
      if (!isfinite(value))
        return false;
      metric[n] = value;
      if (metric_derivatives) {
        const double radial = gradient[1]/rho_jacobian;
        const double angular = d_phi/rho;
        geometry[4*n] = gradient[0];
        geometry[4*n+1] = c_phi*radial - s_phi*angular;
        geometry[4*n+2] = s_phi*radial + c_phi*angular;
        geometry[4*n+3] = gradient[2]/z_jacobian;
      } // END IF: transform native derivatives to Cartesian derivatives
    } // END LOOP: independent Cartesian metric components
  if (geometry != NULL) {
    if (HERMITE_EXTRA_COMPONENTS == 40)
      hermite_rotate_christoffels(rotation, extra, geometry);
    for (int j = 0; j < 40; ++j)
      if (!isfinite(geometry[j]))
        return false;
  } // END IF: verify the Cartesian metric derivatives or Christoffels
  return true;
} // END FUNCTION: hermite_cartesian_geometry

static NUMERICAL_GEOMETRY_HD termination_type_t hermite_geometry_at_point(
    const commondata_struct *commondata, const params_struct *params,
    const azimuthal_symmetry_spatial_lagrange_context_struct *spatial_context,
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
  const bool need_metric_derivatives = geometry != NULL && HERMITE_EXTRA_COMPONENTS != 40;
  const double rho = hypot((double)cart[0] - params->Cart_originx,
                           (double)cart[1] - params->Cart_originy);
  if (need_metric_derivatives && !(rho > 1.0e-14))
    return FAILURE_SPATIAL_INTERPOLATION;
  double adm[10] = {0}, d_adm[3][10] = {{0}}, extra[40] = {0};
  for (int j = 0; j < temporal.count; ++j) {
    const double weight = temporal.value[j];
    const double derivative = need_metric_derivatives && HERMITE_EXTRA_COMPONENTS == 0 ? temporal.derivative[j] : 0.0;
    if (weight == 0.0 && derivative == 0.0)
      continue;
    const uint64_t slice = first_slice + (uint64_t)j * window->time_slice_stride;
    const double *grid = time_window_manager_numerical_grid_ptr(window, slice);
    if (grid == NULL)
      return FAILURE_TEMPORAL_INTERPOLATION;
    const bool need_extra = geometry != NULL && weight != 0.0 &&
        (HERMITE_EXTRA_COMPONENTS == 40 || (HERMITE_EXTRA_COMPONENTS == 10 && slice != 0 && slice != final_slice));
    NumericalHermiteSlice result;
    if (!spatial_hermite_interpolate_slice(&spatial, grid, need_metric_derivatives && weight != 0.0,
                                           need_extra, &result))
      return FAILURE_SPATIAL_INTERPOLATION;
    for (int n = 0; n < 10; ++n) {
      adm[n] += weight * result.adm[n];
      d_adm[0][n] += derivative * result.adm[n];
      d_adm[1][n] += weight * result.d_rho[n];
      d_adm[2][n] += weight * result.d_z[n];
    } // END LOOP: interpolate ADM factors in coordinate time
    if (need_extra)
      for (int n = 0; n < HERMITE_EXTRA_COMPONENTS; ++n)
        extra[n] += weight * result.extra[n];
  } // END LOOP: retained slices
  return hermite_cartesian_geometry(params, spatial.native, spatial_context->stored_phi_samples[0], rho,
                                     adm, d_adm, extra, metric, geometry) ? ACTIVE : FAILURE_TEMPORAL_INTERPOLATION;
} // END FUNCTION: hermite_geometry_at_point
"""


def register_CFunction_numerical_interpolation_hermite(
    project_dir: str,
    normalized_eom: bool = False,
    fast_light: bool = False,
    track_synthetic_slice_usage: bool = False,
    cuda_hermite: bool = False,
) -> None:
    """
    Register the Hermite interpolation wrapper for a photon chunk.

    :param project_dir: Generated project directory for the horizon angular interpolation header.
    :param normalized_eom: Whether the RKF45 stage time comes from the step.
    :param fast_light: Whether to evaluate geometry at the observer time.
    :param track_synthetic_slice_usage: Whether to record frozen-endpoint requests.
    :param cuda_hermite: Whether to register the Hermite CUDA stage launcher.
    """
    copy_files(
        package="nrpy.infrastructures.BHaH.interpolation",
        filenames_list=["interpolation_lagrange_uniform_scalar.h"],
        project_dir=project_dir,
        subdirectory="interpolation",
    )
    temporal.register_temporal_hermite_interpolation()
    spatial.register_azimuthal_symmetry_spatial_hermite_interpolation(cuda_hermite)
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
        stage_weights = "const double stage_weights[6] = {0, 1.0/4.0, 3.0/8.0, 12.0/13.0, 1, 1.0/2.0};"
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
        _register_cuda_hermite(
            interpolate_ray, diagnostics, time_params, normalized_eom
        )
    cfc.register_CFunction(
        subdirectory="interpolation",
        includes=["BHaH_defines.h", "BHaH_function_prototypes.h"],
        prefunc=_RECONSTRUCT_METRIC,
        desc="Interpolate the numerical metric and geometry at each active photon state.",
        cfunc_type="void",
        name="numerical_interpolation_hermite",
        params=(
            "const commondata_struct *restrict commondata, "
            "const params_struct *restrict params, "
            "const azimuthal_symmetry_spatial_lagrange_context_struct *restrict spatial_context, "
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


def _register_cuda_hermite(
    interpolate_ray: str, diagnostics: str, time_params: str, normalized_eom: bool
) -> None:
    """
    Register a CUDA launcher that evaluates the Hermite geometry at each stage.

    :param interpolate_ray: Per-photon interpolation and output code.
    :param diagnostics: Frozen-endpoint sampling code.
    :param time_params: Optional normalized RKF45 time parameters.
    :param normalized_eom: Whether to pass the normalized RKF45 time parameters.
    """
    args = (
        "const commondata_struct *commondata, const params_struct *params, "
        "azimuthal_symmetry_spatial_lagrange_context_struct spatial, NumericalTimeWindowManager window, "
        "const double *d_f_bundle, termination_type_t *d_status, "
        f"{time_params}synthetic_slice_usage_t *diagnostic_by_photon, "
        "double *d_metric_bundle, double *d_rhs_geometry_bundle, double *gradient_max, "
        "const int rk_stage, const long int chunk_size, const long int bundle_stride"
    )
    diagnostics = diagnostics.replace("d_photon_indices != NULL && ", "").replace(
        "diagnostic_by_photon[d_photon_indices[i]]", "diagnostic_by_photon[i]"
    )
    cfc.register_CFunction(
        subdirectory="interpolation",
        includes=["BHaH_defines.h", "BHaH_function_prototypes.h"],
        prefunc=_RECONSTRUCT_METRIC + rf"""
static __global__ void numerical_hermite_stage({args}) {{
    const long int i = (long int)blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= chunk_size) return;
    const azimuthal_symmetry_spatial_lagrange_context_struct *spatial_context = &spatial;
    const NumericalTimeWindowManager *numerical_window = &window;
    {interpolate_ray.replace("@SKIP_RAY@", "return")}
    {diagnostics}
    if (gradient_max != NULL && status == ACTIVE) {{
        double stage_max = 0.0;
        for (int k = 0; k < 40; ++k)
            stage_max = fmax(stage_max, fabs(geometry[k]));
        gradient_max[i] = rk_stage == 1 ? stage_max : fmax(gradient_max[i], stage_max);
    }} // END IF: accumulate the largest metric derivative over this attempt
}} // END FUNCTION: numerical_hermite_stage
""",
        desc="Evaluate the numerical geometry for a CUDA photon chunk.",
        cfunc_type="void",
        name="numerical_hermite_stage_cuda",
        params=f"{args}, const int stream_idx",
        body=rf"""
    numerical_hermite_stage<<<(chunk_size + 63) / 64, 64, 0, streams[stream_idx]>>>(
        commondata, params, spatial, window, d_f_bundle, d_status,
        {"d_integration_param_bundle, d_h, stage, " if normalized_eom else ""}
        diagnostic_by_photon, d_metric_bundle, d_rhs_geometry_bundle, gradient_max,
        rk_stage, chunk_size, bundle_stride);
    numerical_cuda_check(cudaGetLastError(), "Hermite stage launch");
""",
    )
