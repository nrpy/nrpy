/**
 * @file interpolation_lagrange_uniform_scalar.h
 * Lagrange basis coefficients on a uniform source grid.
 */

#ifndef INTERPOLATION_LAGRANGE_UNIFORM_SCALAR_H_
#define INTERPOLATION_LAGRANGE_UNIFORM_SCALAR_H_

/**
 * Define REAL data type. Defaults to double.
 */
#ifndef REAL
#define REAL double
#endif

#ifndef RESTRICT
#if defined(_MSC_VER)
/* MSVC */
#define RESTRICT __restrict
#elif defined(__cplusplus)
/* GNU/Clang C++ */
#define RESTRICT __restrict__
#else
/* C99 */
#define RESTRICT restrict
#endif
#endif

/**
 * Precompute inverse denominators for Lagrange interpolation coefficients.
 *
 * Precomputes inverse denominators to optimize performance by avoiding repeated divisions during interpolation.  This significantly speeds up the
 * computation of Lagrange basis coefficients.
 *
 * @param INTERP_ORDER The order of the interpolation.
 * @param inv_denom Array to store the precomputed inverse denominators.  Must be of size INTERP_ORDER.
 */
static inline void compute_inv_denom(const int INTERP_ORDER, REAL *RESTRICT inv_denom) {
  for (int i = 0; i < INTERP_ORDER; i++) {
    REAL denom = 1.0;
    for (int j = 0; j < i; j++)
      denom *= (REAL)(i - j);
    for (int j = i + 1; j < INTERP_ORDER; j++)
      denom *= (REAL)(i - j);
    inv_denom[i] = 1.0 / denom;
  } // END LOOP: Precompute inverse denominators.
} // END FUNCTION: compute_inv_denom

/**
 * Compute differences between a destination point and source stencil points.
 *
 * Calculates the differences between a destination coordinate and each coordinate in the source stencil.  These differences are crucial for computing
 * Lagrange basis coefficients.
 *
 * @param INTERP_ORDER The order of the interpolation.
 * @param dst_xi The destination coordinate.
 * @param src_xi_stencil Pointer to the array of source stencil coordinates.
 * @param diffs Array to store the computed differences. Must be of size INTERP_ORDER.
 */
static inline void compute_diffs_xi(const int INTERP_ORDER, const REAL dst_xi, const REAL *RESTRICT src_xi_stencil, REAL *RESTRICT diffs) {
#pragma omp simd
  for (int j = 0; j < INTERP_ORDER; j++) {
    diffs[j] = dst_xi - src_xi_stencil[j];
  } // END LOOP: stencil nodes
} // END FUNCTION: compute_diffs_xi

/**
 * Compute Lagrange basis coefficients.
 *
 * Computes the Lagrange basis coefficients using precomputed inverse denominators and the differences between the destination and source stencil
 * coordinates.
 *
 * @param INTERP_ORDER The order of the interpolation.
 * @param inv_denom Array of precomputed inverse denominators.
 * @param diffs Array of differences between destination and source stencil coordinates.
 * @param lagrange_basis_coeffs_xi Array to store the computed Lagrange basis coefficients. Must be of size INTERP_ORDER.
 */
static inline void compute_lagrange_basis_coeffs_xi(const int INTERP_ORDER, const REAL *RESTRICT inv_denom, const REAL *RESTRICT diffs,
                                                    REAL *RESTRICT lagrange_basis_coeffs_xi) {
#pragma omp simd
  for (int i = 0; i < INTERP_ORDER; i++) {
    REAL numer_i = 1.0;
    // Compute product for j < i (scalar loop).
    for (int j = 0; j < i; j++) {
      numer_i *= diffs[j];
    } // END LOOP: preceding stencil nodes
    // Compute product for j > i (scalar loop).
    for (int j = i + 1; j < INTERP_ORDER; j++) {
      numer_i *= diffs[j];
    } // END LOOP: following stencil nodes
    lagrange_basis_coeffs_xi[i] = numer_i * inv_denom[i];
  } // END LOOP: Lagrange basis coefficients
} // END FUNCTION: compute_lagrange_basis_coeffs_xi

#endif // INTERPOLATION_LAGRANGE_UNIFORM_SCALAR_H_
