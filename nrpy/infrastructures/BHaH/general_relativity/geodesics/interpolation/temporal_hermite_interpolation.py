"""
Generate Hermite weights for spatial intervals and saved coordinate times.

Author: Dalton J. Moone
        daltonmoone **at** gmail **dot** com
"""

from nrpy.infrastructures.BHaH import BHaH_defines_h as Bdefines_h


def register_temporal_hermite_interpolation() -> None:
    """Register the shared Hermite weights and retained-time interval lookup."""
    Bdefines_h.register_BHaH_defines(
        "time_window_manager_numerical_hermite_weights",
        r"""
#define HERMITE_MAX_AXIS_SAMPLES 10

typedef struct {
  double value[HERMITE_MAX_AXIS_SAMPLES];
  double derivative[HERMITE_MAX_AXIS_SAMPLES];
  int count;
} NumericalHermiteWeights;

// The same interval can occur at different query times in many RKF45 stages.
// Cache the Taylor coefficients, which depend only on the stencil and degree.
typedef struct {
  int degree, left, right_first, width;
  bool freeze_left, freeze_right;
  double nodes[HERMITE_MAX_AXIS_SAMPLES];
  double coeff[2][HERMITE_MAX_AXIS_SAMPLES][4];
} NumericalHermiteInterval;

// Hold the polynomial interval fixed while shifting each knot's derivative
// stencil inward at the ends of the stored grid.
static inline NUMERICAL_GEOMETRY_HD long hermite_stencil_first(long knot, long count, int width) {
  const long centered = knot - width / 2;
  if (centered < 0)
    return 0;
  return centered <= count - width ? centered : count - width;
} // END FUNCTION: hermite_stencil_first

// Evaluate both endpoint expansions. In interval units, the basis for Taylor
// coefficient k is u^k (1-u)^m times the expansion of (1-u)^(-m)
// truncated at degree m-1-k, where m=(degree+1)/2.
/**
 * Evaluate one endpoint's Hermite basis in interval units.
 *
 * @param u Normalized distance from the endpoint.
 * @param m Number of matched Taylor coefficients.
 * @param[out] basis Coefficient weights.
 * @param[out] derivative Derivatives of the coefficient weights.
 */
static inline NUMERICAL_GEOMETRY_HD void hermite_endpoint_basis(double u, int m, double basis[4], double derivative[4]) {
  const double v = 1.0 - u;
  const double u_power[4] = {1.0, u, u*u, u*u*u};
  const double v_power[5] = {1.0, v, v*v, v*v*v, v*v*v*v};
  for (int k = 0; k < m; ++k) {
    double polynomial = 1.0, polynomial_derivative = 0.0, coefficient = 1.0;
    for (int j = 1; j < m-k; ++j) {
      coefficient *= (double)(m+j-1) / j;
      polynomial += coefficient * u_power[j];
      polynomial_derivative += j * coefficient * u_power[j-1];
    } // END LOOP: truncated reciprocal power
    const double term = u_power[k] * polynomial;
    const double term_derivative = u_power[k] * polynomial_derivative +
        (k == 0 ? 0.0 : k * u_power[k-1] * polynomial);
    basis[k] = v_power[m] * term;
    derivative[k] = v_power[m] * term_derivative - m * v_power[m-1] * term;
  } // END LOOP: endpoint Taylor coefficients
} // END FUNCTION: hermite_endpoint_basis

// Expand the nodal Lagrange basis about one knot to obtain its finite-difference
// Taylor coefficients. Use offsets in units of this Hermite interval's width.
/**
 * Store endpoint coefficients or apply them directly to the Hermite basis.
 *
 * @param[in] times Stencil node coordinates.
 * @param start Index of the first finite-difference node.
 * @param width Finite-difference sample count.
 * @param knot Index of the endpoint knot.
 * @param order Highest matched derivative order.
 * @param interval Width of the Hermite interval.
 * @param[in] basis Hermite endpoint weights for direct evaluation.
 * @param[in] derivative Hermite endpoint derivatives for direct evaluation.
 * @param[out] saved Optional Taylor coefficients for later queries of this interval.
 * @param[in,out] weights Nodal weights for direct evaluation, unused when saving coefficients.
 * @return Whether the finite-difference nodes are distinct and finite.
 */
static inline NUMERICAL_GEOMETRY_HD bool hermite_add_endpoint_weights(
    const double times[], int start, int width, int knot, int order,
    double interval, const double basis[4], const double derivative[4],
    double (*saved)[4], NumericalHermiteWeights *weights) {
  double offset[HERMITE_MAX_AXIS_SAMPLES];
  for (int j = start; j < start + width; ++j)
    offset[j] = (times[j] - times[knot]) / interval;
  for (int j = start; j < start + width; ++j) {
    double coeff[4] = {1.0, 0.0, 0.0, 0.0};
    for (int i = start; i < start + width; ++i) {
      if (i == j)
        continue;
      const double difference = offset[j] - offset[i];
      if (!isfinite(difference) || difference == 0.0)
        return false;
      for (int k = order; k > 0; --k)
        coeff[k] = (coeff[k-1] - offset[i] * coeff[k]) / difference;
      coeff[0] *= -offset[i] / difference;
    } // END LOOP: nodal polynomial factors
    for (int k = 1; k <= order; ++k) {
      if (saved != NULL) {
        saved[j][k] = coeff[k];
      } else {
        weights->value[j] += basis[k] * coeff[k];
        weights->derivative[j] += derivative[k] * coeff[k];
      } // END ELSE: direct endpoint evaluation
    } // END LOOP: endpoint derivative contributions
  } // END LOOP: nodal polynomials
  return true;
} // END FUNCTION: hermite_add_endpoint_weights

/**
 * Combine the left and right Hermite endpoint weights.
 *
 * @param[in] nodes Stencil node coordinates.
 * @param left Index of the interval's left knot.
 * @param[in,out] cache Per-thread time interval, or NULL for direct evaluation.
 * @param right_first First stencil index for the right knot.
 * @param width Samples in a knot stencil.
 * @param degree Hermite polynomial degree.
 * @param freeze_left Whether to zero the left knot derivatives.
 * @param freeze_right Whether to zero the right knot derivatives.
 * @param query Coordinate at which to evaluate Hermite weights.
 * @param[out] weights Value and derivative weights for the stencil.
 * @return Whether the interval and weights are valid.
 */
static inline NUMERICAL_GEOMETRY_HD bool hermite_interval_weights(
    const double nodes[], int left, NumericalHermiteInterval *cache, int right_first, int width,
    int degree, bool freeze_left, bool freeze_right, double query,
    NumericalHermiteWeights *weights) {
  *weights = (NumericalHermiteWeights){.count = right_first + width};
  const double interval = nodes[left+1] - nodes[left];
  const double u = (query - nodes[left]) / interval;
  if (!(interval > 0.0) || !(u >= 0.0 && u <= 1.0))
    return false;
  const int m = (degree+1)/2;
#if !NUMERICAL_CUDA_HERMITE
  // Compare the actual knots across time strides and spacetime files.
  // Finish filling the table before summing, so a repeated query uses
  // the same floating-point operations on every OpenMP thread.
  const size_t bytes = weights->count * sizeof(double);
  if (cache != NULL && (cache->degree != degree || cache->left != left ||
      cache->right_first != right_first || cache->width != width ||
      cache->freeze_left != freeze_left || cache->freeze_right != freeze_right ||
      memcmp(cache->nodes, nodes, bytes) != 0)) {
    cache->degree = 0;
    for (int side = 0; side < 2; ++side) {
      if (side == 0 ? freeze_left : freeze_right)
        continue;
      if (!hermite_add_endpoint_weights(nodes, side == 0 ? 0 : right_first, width, left+side,
                                        m-1, interval, NULL, NULL, cache->coeff[side], NULL))
        return false;
    } // END LOOP: compute endpoint coefficients
    memcpy(cache->nodes, nodes, bytes);
    cache->left = left;
    cache->right_first = right_first;
    cache->width = width;
    cache->freeze_left = freeze_left;
    cache->freeze_right = freeze_right;
    cache->degree = degree;
  } // END IF: retain interval coefficients
#endif
  for (int side = 0; side < 2; ++side) {
    double basis[4] = {0}, derivative[4] = {0};
    hermite_endpoint_basis(side == 0 ? u : 1.0-u, m, basis, derivative);
    if (side == 1) {
      for (int k = 0; k < m; ++k) {
        basis[k] *= k % 2 == 0 ? 1.0 : -1.0;
        derivative[k] *= k % 2 == 0 ? -1.0 : 1.0;
      } // END LOOP: orient right endpoint derivatives
    } // END IF: right endpoint
    weights->value[left+side] += basis[0];
    weights->derivative[left+side] += derivative[0];
    const int start = side == 0 ? 0 : right_first;
    const bool frozen = side == 0 ? freeze_left : freeze_right;
    if (frozen)
      continue;
    if (cache != NULL) {
      for (int j = start; j < start + width; ++j) {
        for (int k = 1; k < m; ++k) {
          weights->value[j] += basis[k] * cache->coeff[side][j][k];
          weights->derivative[j] += derivative[k] * cache->coeff[side][j][k];
        } // END LOOP: matched endpoint derivatives
      } // END LOOP: cached nodal contributions
    } else if (!hermite_add_endpoint_weights(nodes, start, width, left+side, m-1, interval,
                                             basis, derivative, NULL, weights)) {
      return false;
    } // END ELSE IF: invalid endpoint stencil
  } // END LOOP: interval endpoints
  for (int j = 0; j < weights->count; ++j) {
    weights->derivative[j] /= interval;
    if (!isfinite(weights->value[j]) || !isfinite(weights->derivative[j]))
      return false;
  } // END LOOP: convert derivatives to coordinate units
  return true;
} // END FUNCTION: hermite_interval_weights

/**
 * Select retained time samples and compute their Hermite weights.
 *
 * @param[in] window Saved coordinate times and slice selection.
 * @param degree Temporal Hermite polynomial degree.
 * @param query Photon coordinate time.
 * @param[out] first_slice First stored slice index in the stencil.
 * @param[out] weights Value and coordinate-time derivative weights.
 * @return Whether time interpolation weights were found.
 */
static inline NUMERICAL_GEOMETRY_HD bool temporal_hermite_interpolation_weights(
    const NumericalTimeWindowManager *window, int degree, double query,
    uint64_t *first_slice, NumericalHermiteWeights *weights) {
  if (!isfinite(query))
    return false;
  const uint64_t final_slice = time_window_manager_numerical_final_selected_slice(window);
  const double *times = window->slice_times;
  if (query <= times[0] || query >= times[final_slice]) {
    *first_slice = query <= times[0] ? 0 : final_slice;
    *weights = (NumericalHermiteWeights){.value = {1.0}, .count = 1};
    return true;
  } // END IF: evaluate the frozen endpoint

  const uint64_t stride = window->time_slice_stride;
  const uint64_t nearest = time_window_manager_numerical_nearest_selected_slice_for_time(window, query);
  const long left = (long)(nearest / stride) - (query < times[nearest]);
  const long count = (long)(final_slice / stride) + 1;
  const int width = window->temporal_interp_num_points;
  const long first = hermite_stencil_first(left, count, width);
  const int right_first = (int)(hermite_stencil_first(left+1, count, width) - first);
  *first_slice = (uint64_t)first * stride;
  double nodes[HERMITE_MAX_AXIS_SAMPLES];
  for (int j = 0; j < right_first + width; ++j)
    nodes[j] = times[*first_slice + (uint64_t)j * stride];
  NumericalHermiteInterval *cache = NULL;
#if !NUMERICAL_CUDA_HERMITE && defined(__GNUC__)
  // A collision only replaces an interval on this thread.
  enum { interval_count = 32 };
  static __thread NumericalHermiteInterval intervals[interval_count];
  cache = &intervals[left % interval_count];
#endif
  return hermite_interval_weights(nodes, (int)(left-first), cache, right_first, width,
                                  degree, left == 0, left+1 == count-1, query, weights);
} // END FUNCTION: temporal_hermite_interpolation_weights
""",
    )
