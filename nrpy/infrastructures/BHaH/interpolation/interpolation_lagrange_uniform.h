/**
 * @file interpolation_lagrange_uniform.h
 * Lagrange interpolation helpers on a uniform source grid.
 */

#ifndef INTERPOLATION_LAGRANGE_UNIFORM_H_
#define INTERPOLATION_LAGRANGE_UNIFORM_H_

#include "intrinsics/simd_intrinsics.h"
#include "interpolation_lagrange_uniform_scalar.h"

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
