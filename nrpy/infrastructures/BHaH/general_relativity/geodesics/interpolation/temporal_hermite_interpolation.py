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
 * Accumulate nodal finite-difference weights for one Hermite endpoint.
 *
 * @param[in] times Stencil node coordinates.
 * @param start Index of the first finite-difference node.
 * @param width Finite-difference sample count.
 * @param knot Index of the endpoint knot.
 * @param order Highest matched derivative order.
 * @param interval Width of the Hermite interval.
 * @param[in] basis Hermite endpoint weights.
 * @param[in] derivative Hermite endpoint derivative weights.
 * @param[in,out] weights Accumulated nodal weights.
 * @return Whether the finite-difference nodes are distinct and finite.
 */
static inline NUMERICAL_GEOMETRY_HD bool hermite_add_endpoint_weights(
    const double times[], int start, int width, int knot, int order,
    double interval, const double basis[4], const double derivative[4],
    NumericalHermiteWeights *weights) {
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
      weights->value[j] += basis[k] * coeff[k];
      weights->derivative[j] += derivative[k] * coeff[k];
    } // END LOOP: add the endpoint derivative contributions
  } // END LOOP: nodal polynomials
  return true;
} // END FUNCTION: hermite_add_endpoint_weights

/**
 * Combine the left and right Hermite endpoint weights.
 *
 * @param[in] nodes Stencil node coordinates.
 * @param left Index of the interval's left knot.
 * @param left_first First stencil index for the left knot.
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
    const double nodes[], int left, int left_first, int right_first, int width,
    int degree, bool freeze_left, bool freeze_right, double query,
    NumericalHermiteWeights *weights) {
  *weights = (NumericalHermiteWeights){.count = right_first + width};
  const double interval = nodes[left+1] - nodes[left];
  const double u = (query - nodes[left]) / interval;
  if (!(interval > 0.0) || !(u >= 0.0 && u <= 1.0))
    return false;
  const int m = (degree+1)/2;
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
    if (!(side == 0 ? freeze_left : freeze_right) &&
        !hermite_add_endpoint_weights(nodes, side == 0 ? left_first : right_first,
                                     width, left+side, m-1, interval, basis, derivative, weights))
      return false;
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
  return hermite_interval_weights(nodes, (int)(left-first), 0, right_first, width,
                                  degree, left == 0, left+1 == count-1, query, weights);
} // END FUNCTION: temporal_hermite_interpolation_weights
""",
    )
