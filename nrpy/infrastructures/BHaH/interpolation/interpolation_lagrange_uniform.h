/**
 * @file interpolation_lagrange_uniform.h
 * Lagrange interpolation helpers on a uniform source grid.
 */

#ifndef INTERPOLATION_LAGRANGE_UNIFORM_H_
#define INTERPOLATION_LAGRANGE_UNIFORM_H_

#include "intrinsics/simd_intrinsics.h"
#include "interpolation_lagrange_uniform_scalar.h"

/**
 * Compute normalized 1D uniform-grid Lagrange basis coefficients directly from dimensionless offset u = (dst_xi - src_xi[base]) / dx.
 *
 * Uses O(INTERP_ORDER) prefix/suffix products with zero divisions and no memory loads from coordinate arrays.
 * The resulting weights sum to 1 (up to floating-point roundoff), eliminating the need for a post-hoc dx^(-(INTERP_ORDER-1)) rescaling factor.
 *
 * @param INTERP_ORDER The order of the interpolation.
 * @param[in] inv_denom Array of precomputed inverse denominators.
 * @param u Dimensionless coordinate offset (dst_xi - src_xi[base_idx]) * inv_dx.
 * @param[out] lagrange_basis_coeffs_xi Output normalized Lagrange weights of length INTERP_ORDER.
 *
 * @pre inv_denom and lagrange_basis_coeffs_xi each contain at least INTERP_ORDER elements.
 */
static inline void compute_lagrange_basis_coeffs_uniform_unit(const int INTERP_ORDER, const REAL *RESTRICT inv_denom, const REAL u,
                                                              REAL *RESTRICT lagrange_basis_coeffs_xi) {
  REAL prefix = 1.0;
  for (int i = 0; i < INTERP_ORDER; i++) {
    lagrange_basis_coeffs_xi[i] = prefix;
    prefix *= (u - (REAL)i);
  } // END LOOP: for i over prefix products
  REAL suffix = 1.0;
  for (int i = INTERP_ORDER - 1; i >= 0; i--) {
    lagrange_basis_coeffs_xi[i] *= suffix * inv_denom[i];
    suffix *= (u - (REAL)i);
  } // END LOOP: for i over suffix products
} // END FUNCTION: compute_lagrange_basis_coeffs_uniform_unit

/**
 * Compute the weighted sum of Lagrange basis coefficients and source data using SIMD instructions where possible.
 *
 * This function computes the weighted sum of the Lagrange basis coefficients and the corresponding source data values.  It leverages SIMD
 * instructions for improved performance when the interpolation order allows.  The code handles cases where the interpolation order is not a multiple
 * of the SIMD vector width.
 *
 * @param INTERP_ORDER The order of the interpolation.
 * @param src_gf_base_idx Pointer to the array of source data values.
 * @param lagrange_basis_coeffs_x0_base_idx Pointer to the array of Lagrange basis coefficients.
 * @return The weighted sum of the Lagrange interpolation.
 */
static inline REAL sum_lagrange_x0_simd(const int INTERP_ORDER, const REAL *RESTRICT src_gf_base_idx,
                                        const REAL *RESTRICT lagrange_basis_coeffs_x0_base_idx) {
  REAL sum = 0;

  // Vectorized loop over ix0 using SIMD with FMA, if available
  int ix0 = 0;
  REAL_SIMD_ARRAY vec_sum = SetZeroSIMD;
  for (; ix0 <= INTERP_ORDER - SIMD_WIDTH; ix0 += SIMD_WIDTH) {
    vec_sum = FusedMulAddSIMD(ReadSIMD(&src_gf_base_idx[ix0]), ReadSIMD(&lagrange_basis_coeffs_x0_base_idx[ix0]), vec_sum);
  } // END LOOP x0 direction up to integer number of SIMD widths
  // Accumulate SIMD result
  sum += HorizAddSIMD(vec_sum);

  // Handle remaining elements that don't fit into a full SIMD register
  for (; ix0 < INTERP_ORDER; ix0++) {
    sum += src_gf_base_idx[ix0] * lagrange_basis_coeffs_x0_base_idx[ix0];
  } // END LOOP remainder of x0 direction
  return sum;
} // END FUNCTION: lagrange_sum_x0()

#endif // INTERPOLATION_LAGRANGE_UNIFORM_H_
