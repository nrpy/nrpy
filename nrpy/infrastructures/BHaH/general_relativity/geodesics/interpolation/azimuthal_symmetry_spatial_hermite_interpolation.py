"""
Interpolate numerical ADM factors on the axisymmetric spatial grid.

Author: Dalton J. Moone
        daltonmoone **at** gmail **dot** com
"""

import sympy as sp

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
    # Step 1: Match centered finite differences at both ends of a unit interval.
    # The two stencils overlap on all but their outermost samples.
    u = sp.Symbol("u")
    centered = ""
    for degree in (3, 5, 7):
        radius = (degree + 1) // 2
        powers = sp.Matrix([[u**k for k in range(degree + 1)]])
        constraints = sp.zeros(degree + 1)
        samples = sp.zeros(degree + 1, degree + 3)
        # Each endpoint supplies the value and successive centered derivatives.
        for order, stencil in enumerate(
            sp.finite_diff_weights(radius - 1, list(range(-radius, radius + 1)), 0)
        ):
            for side in (0, 1):
                row = 2 * order + side
                constraints[row, :] = powers.diff(u, order).subs(u, side)
                samples[row, side : side + degree + 2] = sp.Matrix([stencil[-1]])
        weights = powers * constraints.inv() * samples

        # Step 2: Evaluate both polynomials about the closer endpoint.
        centered += rf"""
    if (degree == {degree}) {{
      weights->count = {degree + 3};
"""
        for index, weight in enumerate(weights):
            dest = f"reflect ? {degree + 2 - index} : {index}"
            value = sp.ccode(sp.horner(weight, u))
            slope = sp.ccode(sp.horner(weight.diff(u), u))
            centered += rf"""
      weights->value[{dest}] = {value};
      weights->derivative[{dest}] = ({slope}) * orientation;
"""
        centered += r"""
      return true;
    } // END IF: centered spatial weights
"""
    # Step 3: Register the spatial weights and ADM interpolation routines.
    Bdefines_h.register_BHaH_defines(
        "time_window_manager_numerical_spatial_hermite",
        r"""
#define HERMITE_ADM_COMPONENTS 10
#if !NUMERICAL_CUDA_HERMITE && defined(__AVX2__) && defined(__GNUC__)
#define HERMITE_AVX2 1
#else
#define HERMITE_AVX2 0
#endif
#define HERMITE_PACKED_COMPONENTS (HERMITE_ADM_COMPONENTS + HERMITE_EXTRA_COMPONENTS)
#define HERMITE_EXTRA_COMPONENTS (TIME_WINDOW_MANAGER_NUMERICAL_RT_POINT_RECORD_REAL_COUNT - 13)

typedef struct {
  NumericalHermiteWeights rho, z;
  uint64_t first_point, z_stride;
  REAL native[3];
  double u[HERMITE_MAX_AXIS_SAMPLES];
#if !NUMERICAL_CUDA_HERMITE
  uint64_t plane_first, plane_stride;
#endif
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
#if !NUMERICAL_CUDA_HERMITE
  if (right_first == 1 && isfinite(spacing) && spacing > 0.0 && isfinite(1.0/spacing)) {
    const double offset = sample_index - left;
    const bool reflect = offset > 0.5;
    const double u = reflect ? 1.0 - offset : offset;
    const double orientation = (reflect ? -1.0 : 1.0) / spacing;
@CENTERED_WEIGHTS@
  } // END IF: both stencils centered
#endif
  double nodes[HERMITE_MAX_AXIS_SAMPLES];
  for (int j = 0; j < right_first + width; ++j)
    nodes[j] = j;
  if (!hermite_interval_weights(nodes, left - *first_node, NULL, right_first, width,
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
  // Hermite selects the bracketing knots directly from the native coordinates.
  if (time_window_manager_numerical_resolve_spatial_target(
          params, cart, stencil->native, NULL) != TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS)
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
#if !NUMERICAL_CUDA_HERMITE
  stencil->plane_stride = (uint64_t)params->Nxx_plus_2NGHOSTS0;
  stencil->plane_first = (uint64_t)first_z * stencil->plane_stride + (uint64_t)first_rho;
#endif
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

#if !NUMERICAL_CUDA_HERMITE
/**
 * Encode the first physical azimuthal plane for dense OpenMP metric queries.
 * Missing planes retain the original per-node calculation.
 *
 * @param[in,out] window Mapped slices and their ADM factors.
 * @param[in] params Stored grid dimensions and native coordinate spacing.
 * @param photons Active photons in the time slot.
 * @param degree Spatial Hermite polynomial degree.
 */
static inline void hermite_prepare_adm_planes(NumericalTimeWindowManager *window,
    const params_struct *params, long int photons, int degree) {
  const size_t nr = params->Nxx_plus_2NGHOSTS0, nz = params->Nxx_plus_2NGHOSTS2;
  const size_t nphi = params->Nxx_plus_2NGHOSTS1;
  const int ghosts = params->numerical_spacetime_nghosts;
  const size_t width = (size_t)degree + 3;
  // Cache only g4DD. For sparse slots, a direct pass touches fewer points
  // than encoding the entire reference plane.
  if (HERMITE_EXTRA_COMPONENTS != 0 || nr == 0 || nz > SIZE_MAX/nr/HERMITE_ADM_COMPONENTS/sizeof(double) ||
      photons <= 0 || (size_t)photons <= nr*nz/(width*width))
    return;
  if (window->adm_planes == NULL) {
    window->adm_planes = (double **)calloc(window->num_time_slices, sizeof(double *));
    if (window->adm_planes == NULL)
      return;
  } // END IF: allocate slice pointers
  for (uint64_t i = window->mapped_first_slice; i < window->mapped_last_slice_exclusive; ++i) {
    if (i % window->time_slice_stride != 0 || window->adm_planes[i] != NULL)
      continue;
    const double *grid = time_window_manager_numerical_grid_ptr(window, i);
    if (grid == NULL)
      continue;
    double *plane = (double *)malloc(nr*nz*HERMITE_ADM_COMPONENTS*sizeof(double));
    if (plane == NULL)
      return;
    #pragma omp parallel for schedule(static)
    for (size_t z = 0; z < nz; ++z) {
      const size_t row = nr*(ghosts + nphi*z);
      for (size_t r = 0; r < nr; ++r) {
        const double *record = grid + (row+r)*TIME_WINDOW_MANAGER_NUMERICAL_RT_POINT_RECORD_REAL_COUNT +
            TIME_WINDOW_MANAGER_NUMERICAL_RT_COORDINATE_COMPONENT_COUNT;
        double *point = plane + (z*nr+r)*HERMITE_ADM_COMPONENTS;
        const double u = params->xxmin0 + ((double)r-ghosts+0.5)*params->dxx0;
        if (!hermite_encode_adm(record, u, point))
          point[0] = NAN;
      } // END LOOP: encode radial ADM samples
    } // END LOOP: encode reference plane rows
    window->adm_planes[i] = plane;
  } // END LOOP: prepare entering slices
} // END FUNCTION: hermite_prepare_adm_planes
#endif

/**
 * Evaluate ADM factors and requested derivatives on one stored slice.
 *
 * @param[in] stencil Spatial weights and offsets.
 * @param[in] grid Stored slice records.
 * @param[in] plane Cached ADM factors or NULL for direct evaluation.
 * @param need_derivatives Whether to differentiate in rho and z.
 * @param need_extra Whether to interpolate saved time derivatives or Christoffels.
 * @param[out] result Interpolated ADM factors, derivatives, and saved fields.
 * @return Whether the requested fields are finite.
 */
static inline NUMERICAL_GEOMETRY_HD bool spatial_hermite_interpolate_slice(
    const NumericalHermiteSpatialStencil *stencil, const double *grid,
    const double *plane, bool need_derivatives, bool need_extra, NumericalHermiteSlice *result) {
  *result = (NumericalHermiteSlice){0};
#if HERMITE_AVX2
  // Pack ten ADM factors as 4 + 4 + 2 doubles. The rows can start at
  // unaligned addresses, so copy each group without casting the pointer.
  typedef double FourDoubles __attribute__((vector_size(32)));
  typedef double TwoDoubles __attribute__((vector_size(16)));
  FourDoubles v0 = {0}, v1 = {0}, r0 = {0}, r1 = {0}, z0 = {0}, z1 = {0};
  TwoDoubles v2 = {0}, r2 = {0}, z2 = {0};
  // Reuse each radially interpolated row for the value and z derivative.
  if (plane != NULL && !need_extra) {
    for (int k = 0; k < stencil->z.count; ++k) {
      const double wz = stencil->z.value[k];
      const double dz = need_derivatives ? stencil->z.derivative[k] : 0.0;
      if (wz == 0.0 && dz == 0.0)
        continue;
      const double *row = plane + (stencil->plane_first + (uint64_t)k * stencil->plane_stride) * HERMITE_ADM_COMPONENTS;
      FourDoubles f0 = {0}, f1 = {0}, dr0 = {0}, dr1 = {0};
      TwoDoubles f2 = {0}, dr2 = {0};
      for (int j = 0; j < stencil->rho.count; ++j) {
        const double wr = stencil->rho.value[j];
        const double dr = need_derivatives ? stencil->rho.derivative[j] : 0.0;
        const double *adm = row + j * HERMITE_ADM_COMPONENTS;
        if (!isfinite(adm[0])) {
          if (wr * wz == 0.0 && dr * wz == 0.0 && wr * dz == 0.0)
            continue;
          return false;
        } // END IF: invalid contributing sample
        FourDoubles a, b;
        TwoDoubles c;
        __builtin_memcpy(&a, adm, sizeof(a));
        __builtin_memcpy(&b, adm + 4, sizeof(b));
        __builtin_memcpy(&c, adm + 8, sizeof(c));
        f0 += wr * a;
        f1 += wr * b;
        f2 += wr * c;
        dr0 += dr * a;
        dr1 += dr * b;
        dr2 += dr * c;
      } // END LOOP: radial interpolation and derivative
      v0 += wz * f0;
      v1 += wz * f1;
      v2 += wz * f2;
      r0 += wz * dr0;
      r1 += wz * dr1;
      r2 += wz * dr2;
      z0 += dz * f0;
      z1 += dz * f1;
      z2 += dz * f2;
    } // END LOOP: vertical interpolation and derivative
  } else {
#endif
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
      double direct[HERMITE_ADM_COMPONENTS];
      const double *adm = direct;
#if !NUMERICAL_CUDA_HERMITE
      if (plane != NULL) {
        adm = plane + (stencil->plane_first + (uint64_t)k * stencil->plane_stride + (uint64_t)j)*HERMITE_ADM_COMPONENTS;
        if (!isfinite(adm[0]))
          return false;
      } else {
#endif
        if (!hermite_encode_adm(record, stencil->u[j], direct))
          return false;
#if !NUMERICAL_CUDA_HERMITE
      } // END ELSE: encode uncached ADM factors
#endif
#endif
#if HERMITE_AVX2
      FourDoubles a, b;
      TwoDoubles c;
      __builtin_memcpy(&a, adm, sizeof(a));
      __builtin_memcpy(&b, adm + 4, sizeof(b));
      __builtin_memcpy(&c, adm + 8, sizeof(c));
      v0 += value * a;
      v1 += value * b;
      v2 += value * c;
      r0 += d_rho * a;
      r1 += d_rho * b;
      r2 += d_rho * c;
      z0 += d_z * a;
      z1 += d_z * b;
      z2 += d_z * c;
#else
      for (int n = 0; n < HERMITE_ADM_COMPONENTS; ++n) {
        result->adm[n] += value * adm[n];
        result->d_rho[n] += d_rho * adm[n];
        result->d_z[n] += d_z * adm[n];
      } // END LOOP: interpolate ADM factors and derivatives
#endif
      if (need_extra && value != 0.0) {
        for (int n = 0; n < HERMITE_EXTRA_COMPONENTS; ++n) {
          if (!isfinite(record[HERMITE_ADM_COMPONENTS+n]))
            return false;
          result->extra[n] += value * record[HERMITE_ADM_COMPONENTS+n];
        } // END LOOP: interpolate stored geometry
      } // END IF: separate stored fields contribute
    } // END LOOP: rho stencil
  } // END LOOP: z stencil
#if HERMITE_AVX2
  } // END ELSE: direct tensor product
  __builtin_memcpy(result->adm, &v0, sizeof(v0));
  __builtin_memcpy(result->adm + 4, &v1, sizeof(v1));
  __builtin_memcpy(result->adm + 8, &v2, sizeof(v2));
  __builtin_memcpy(result->d_rho, &r0, sizeof(r0));
  __builtin_memcpy(result->d_rho + 4, &r1, sizeof(r1));
  __builtin_memcpy(result->d_rho + 8, &r2, sizeof(r2));
  __builtin_memcpy(result->d_z, &z0, sizeof(z0));
  __builtin_memcpy(result->d_z + 4, &z1, sizeof(z1));
  __builtin_memcpy(result->d_z + 8, &z2, sizeof(z2));
#endif
  return true;
} // END FUNCTION: spatial_hermite_interpolate_slice
""".replace("@CENTERED_WEIGHTS@", centered),
    )
