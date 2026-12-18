"""
Interpolate numerical ADM factors on the axisymmetric spatial grid.

Author: Dalton J. Moone
        daltonmoone **at** gmail **dot** com
"""

from nrpy.infrastructures.BHaH import BHaH_defines_h as Bdefines_h
from nrpy.infrastructures.BHaH.xx_tofrom_Cart import (
    register_CFunction_Cart_to_xx_and_nearest_i0i1i2_assume_valid,
)


def register_azimuthal_symmetry_spatial_hermite_interpolation(
    cuda_hermite: bool = False,
) -> None:
    """
    Register spatial Hermite interpolation on a SinhCylindricalv2n2 grid.

    :param cuda_hermite: Whether the spatial inverse is also compiled for CUDA.
    """
    register_CFunction_Cart_to_xx_and_nearest_i0i1i2_assume_valid(
        "SinhCylindricalv2n2",
        use_numerical_spacetime_nghosts=True,
        device_callable=cuda_hermite,
    )
    Bdefines_h.register_BHaH_defines(
        "time_window_manager_numerical_spatial_hermite",
        r"""
#define HERMITE_ADM_COMPONENTS 10
#define HERMITE_PACKED_COMPONENTS (HERMITE_ADM_COMPONENTS + HERMITE_EXTRA_COMPONENTS)
#define HERMITE_EXTRA_COMPONENTS (TIME_WINDOW_MANAGER_NUMERICAL_RT_POINT_RECORD_REAL_COUNT - 13)

typedef struct {
  NumericalHermiteWeights rho, z;
  uint64_t first_point, z_stride;
  REAL native[3];
  double u[HERMITE_MAX_AXIS_SAMPLES];
} NumericalHermiteSpatialStencil;

typedef struct {
  double adm[HERMITE_ADM_COMPONENTS];
  double d_rho[HERMITE_ADM_COMPONENTS], d_z[HERMITE_ADM_COMPONENTS];
  double extra[40];
} NumericalHermiteSlice;

/**
 * Evaluate the Hermite weights along one cell-centered coordinate.
 *
 * @param target Query coordinate.
 * @param lower Lower physical grid boundary.
 * @param spacing Native grid spacing.
 * @param ghosts Number of ghost zones.
 * @param count Stored sample count.
 * @param degree Hermite polynomial degree.
 * @param[out] first_node Index of the first stencil sample.
 * @param[out] weights Value and native derivative weights.
 * @return Whether the stencil contains the target.
 */
static inline NUMERICAL_GEOMETRY_HD bool spatial_hermite_weights(
    double target, double lower, double spacing, int ghosts, int count,
    int degree, int *first_node, NumericalHermiteWeights *weights) {
  const double sample_index = (target - lower) / spacing + ghosts - 0.5;
  if (!(sample_index >= 0.0 && sample_index <= count-1))
    return false;
  const int left = sample_index < count-1 ? (int)floor(sample_index) : count-2;
  const int width = degree + 2;
  *first_node = (int)hermite_stencil_first(left, count, width);
  const int right_first = (int)hermite_stencil_first(left+1, count, width) - *first_node;
  double nodes[HERMITE_MAX_AXIS_SAMPLES];
  for (int j = 0; j < right_first + width; ++j)
    nodes[j] = j;
  if (!hermite_interval_weights(nodes, left - *first_node, 0, right_first, width,
                                degree, false, false, sample_index - *first_node, weights))
    return false;
  for (int j = 0; j < weights->count; ++j)
    weights->derivative[j] /= spacing;
  return true;
} // END FUNCTION: spatial_hermite_weights

/**
 * Select the rho and z stencils on the first stored azimuthal plane.
 *
 * @param[in] params Runtime grid parameters.
 * @param[in] cart Cartesian query coordinates.
 * @param degree Spatial Hermite degree.
 * @param[out] stencil Native coordinates, weights, and storage offsets.
 * @return Whether the spatial stencil can be evaluated.
 */
static inline NUMERICAL_GEOMETRY_HD bool spatial_hermite_stencil(
    const params_struct *params, const REAL cart[3], int degree,
    NumericalHermiteSpatialStencil *stencil) {
  int nearest[3], selected[3];
  if (time_window_manager_numerical_resolve_spatial_target_and_stencil(
          params, cart, NULL, stencil->native, nearest, selected) != TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS)
    return false;

  const int ghosts = params->numerical_spacetime_nghosts;
  int first_rho, first_z;
  if (!spatial_hermite_weights(stencil->native[0], params->xxmin0, params->dxx0,
                               ghosts, params->Nxx_plus_2NGHOSTS0, degree, &first_rho, &stencil->rho) ||
      !spatial_hermite_weights(stencil->native[2], params->xxmin2, params->dxx2,
                               ghosts, params->Nxx_plus_2NGHOSTS2, degree, &first_z, &stencil->z))
    return false;

  // Use the first stored phi plane for every query, then rotate the tensors
  // to the query's azimuth. The reference plane stays fixed across RKF45 stages.
#if defined(__CUDA_ARCH__)
  stencil->z_stride = (uint64_t)params->Nxx_plus_2NGHOSTS0;
  stencil->first_point = (uint64_t)first_z * stencil->z_stride + (uint64_t)first_rho;
#else
  for (int j = 0; j < stencil->rho.count; ++j)
    stencil->u[j] = params->xxmin0 + (first_rho+j-ghosts+0.5)*params->dxx0;
  stencil->z_stride = (uint64_t)params->Nxx_plus_2NGHOSTS0 * (uint64_t)params->Nxx_plus_2NGHOSTS1;
  stencil->first_point = (uint64_t)first_z * stencil->z_stride +
      (uint64_t)ghosts * (uint64_t)params->Nxx_plus_2NGHOSTS0 + (uint64_t)first_rho;
#endif
  return true;
} // END FUNCTION: spatial_hermite_stencil

// gamma = L L^T and g_0i = (L s)_i, where s is the shift in an
// orthonormal frame. Store log(alpha) and the logarithms of the diagonal L.
/**
 * Factor the spatial metric and encode the lapse and shift.
 *
 * @param[in] g Independent covariant metric components.
 * @param u Native radial coordinate of this cell center.
 * @param[out] adm Log lapse, orthonormal shift, and Cholesky factors.
 * @return Whether all ADM factors are finite.
 */
static inline bool hermite_encode_adm(const double g[10], double u, double adm[10]) {
  const double l00 = sqrt(g[4]);
  const double l10 = g[5]/l00, l20 = g[6]/l00;
  const double l11 = sqrt(g[7] - l10*l10);
  const double l21 = (g[8] - l20*l10)/l11;
  const double l22 = sqrt(g[9] - l20*l20 - l21*l21);
  const double s0 = g[1]/l00, s1 = (g[2] - l10*s0)/l11;
  const double s2 = (g[3] - l20*s0 - l21*s1)/l22;
  const double lapse_squared = s0*s0 + s1*s1 + s2*s2 - g[0];
  double factors[10] = {
      0.5*log(lapse_squared), s0, s1, s2, log(l00), l10, l20, log(l11), l21, log(l22)};
  if (HERMITE_EXTRA_COMPONENTS != 40)
    factor_axisymmetric_sample(u, factors);
  for (int n = 0; n < HERMITE_ADM_COMPONENTS; ++n) {
    if (!isfinite(factors[n]))
      return false;
    adm[n] = factors[n];
  } // END LOOP: finite ADM factors
  return true;
} // END FUNCTION: hermite_encode_adm

/**
 * Evaluate ADM factors and requested derivatives on one stored slice.
 *
 * @param[in] stencil Spatial weights and offsets.
 * @param[in] grid Stored slice records.
 * @param need_derivatives Whether to differentiate in rho and z.
 * @param need_extra Whether to interpolate saved time derivatives or Christoffels.
 * @param[out] result Interpolated ADM factors, derivatives, and saved fields.
 * @return Whether the requested fields are finite.
 */
static inline NUMERICAL_GEOMETRY_HD bool spatial_hermite_interpolate_slice(
    const NumericalHermiteSpatialStencil *stencil, const double *grid,
    bool need_derivatives, bool need_extra, NumericalHermiteSlice *result) {
  *result = (NumericalHermiteSlice){0};
  for (int k = 0; k < stencil->z.count; ++k) {
    const uint64_t row = stencil->first_point + (uint64_t)k * stencil->z_stride;
    for (int j = 0; j < stencil->rho.count; ++j) {
      const double value = stencil->rho.value[j] * stencil->z.value[k];
      const double d_rho = need_derivatives ? stencil->rho.derivative[j] * stencil->z.value[k] : 0.0;
      const double d_z = need_derivatives ? stencil->rho.value[j] * stencil->z.derivative[k] : 0.0;
      if (value == 0.0 && d_rho == 0.0 && d_z == 0.0)
        continue;
#if defined(__CUDA_ARCH__)
      const double *record = grid + (row + (uint64_t)j)*HERMITE_PACKED_COMPONENTS;
      const double *adm = record;
      if (!isfinite(adm[0]))
        return false;
#else
      const double *record = grid + (row + (uint64_t)j) *
          TIME_WINDOW_MANAGER_NUMERICAL_RT_POINT_RECORD_REAL_COUNT +
          TIME_WINDOW_MANAGER_NUMERICAL_RT_COORDINATE_COMPONENT_COUNT;
      double adm[HERMITE_ADM_COMPONENTS];
      if (!hermite_encode_adm(record, stencil->u[j], adm))
        return false;
#endif
      for (int n = 0; n < HERMITE_ADM_COMPONENTS; ++n) {
        result->adm[n] += value * adm[n];
        result->d_rho[n] += d_rho * adm[n];
        result->d_z[n] += d_z * adm[n];
      } // END LOOP: interpolate ADM factors and derivatives
      if (need_extra && value != 0.0) {
        for (int n = 0; n < HERMITE_EXTRA_COMPONENTS; ++n) {
          if (!isfinite(record[HERMITE_ADM_COMPONENTS+n]))
            return false;
          result->extra[n] += value * record[HERMITE_ADM_COMPONENTS+n];
        } // END LOOP: interpolate stored geometry
      } // END IF: separate stored fields contribute
    } // END LOOP: rho stencil
  } // END LOOP: z stencil
  return true;
} // END FUNCTION: spatial_hermite_interpolate_slice
""",
    )
