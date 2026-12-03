"""
Register C function for 3D Lagrange interpolation at arbitrary sets of points.

Author: Zachariah B. Etienne
        zachetie **at** gmail **dot* com
"""

from inspect import currentframe as cfr
from types import FrameType as FT
from typing import Union, cast

import nrpy.c_function as cfc
import nrpy.helpers.parallel_codegen as pcg
from nrpy.helpers.generic import copy_files


def register_CFunction_interpolation_3d_general__uniform_src_grid(
    enable_simd: bool,
    project_dir: str,
    use_cpp: bool = False,
) -> Union[None, pcg.NRPyEnv_type]:
    """
    Register the C function for general-purpose 3D Lagrange interpolation.

    Even if `enable_simd` is False, `intrinsics/simd_intrinsics.h` is still required.

    :param enable_simd: Whether the rest of the code enables SIMD optimizations, as this code requires simd_intrinsics.h (which includes SIMD-disabled options).
    :param project_dir: Directory of the project, to set the destination for simd_intrinsics.h.
    :param use_cpp: If True, emit a C++-compatible variant: map 'restrict'→'__restrict__' under C++, and switch sized array params to unsized pointer params (src_x0x1x2[], src_gf_ptrs[], dst_data[]).

    :return: None if in registration phase, else the updated NRPy environment.
    """
    if pcg.pcg_registration_phase():
        pcg.register_func_call(f"{__name__}.{cast(FT, cfr()).f_code.co_name}", locals())
        return None

    if not enable_simd:
        copy_files(
            package="nrpy.helpers",
            filenames_list=["simd_intrinsics.h"],
            project_dir=project_dir,
            subdirectory="intrinsics",
        )
    copy_files(
        package="nrpy.infrastructures.BHaH.interpolation",
        filenames_list=["interpolation_lagrange_uniform.h"],
        project_dir=project_dir,
        subdirectory="interpolation",
    )

    includes = [
        "stdio.h",
        "stdlib.h",
        "stddef.h",
        "stdint.h",
        "string.h",
        "math.h",
        "interpolation/interpolation_lagrange_uniform.h",
    ]

    prefunc = r"""
#ifdef _OPENMP
#include <omp.h>
#endif

#ifndef REAL
#define REAL double
#endif

MAYBE_UNUSED static enum {
  INTERP_SUCCESS,
  INTERP3D_GENERAL_NULL_PTRS,
  INTERP3D_GENERAL_INTERP_ORDER_GT_NXX123,
  INTERP3D_GENERAL_HORIZON_OUT_OF_BOUNDS
} error_codes;
"""
    if use_cpp:
        prefunc += r"""
#ifndef restrict
#define restrict __restrict__
#endif
"""

    prefunc += r"""
static inline void interp3d_set_error_flag(int *flag, const int val) {
#if defined(__GNUC__) || defined(__clang__)
  __atomic_store_n(flag, val, __ATOMIC_RELAXED);
#else
#pragma omp critical
  {
    *flag = val;
  } // END OMP CRITICAL: update shared error flag
#endif
} // END FUNCTION: interp3d_set_error_flag

#define INTERP3D_STACK_MAX_ORDER 32

// AVX2+FMA fast paths assume REAL == double (matching intrinsics/simd_intrinsics.h).
#if defined(__AVX2__) && defined(__FMA__) && !defined(__CUDA_ARCH__)

#if defined(__GNUC__) || defined(__clang__)
#define INTERP3D_LIKELY(x) __builtin_expect(!!(x), 1)
#define INTERP3D_UNLIKELY(x) __builtin_expect(!!(x), 0)
#define INTERP3D_NOINLINE __attribute__((noinline))
#define INTERP3D_ALIGN32 __attribute__((aligned(32)))
#elif defined(_MSC_VER)
#define INTERP3D_LIKELY(x) (x)
#define INTERP3D_UNLIKELY(x) (x)
#define INTERP3D_NOINLINE __declspec(noinline)
#define INTERP3D_ALIGN32 __declspec(align(32))
#else
#define INTERP3D_LIKELY(x) (x)
#define INTERP3D_UNLIKELY(x) (x)
#define INTERP3D_NOINLINE
#if defined(__cplusplus) && __cplusplus >= 201103L
#define INTERP3D_ALIGN32 alignas(32)
#elif defined(__STDC_VERSION__) && __STDC_VERSION__ >= 201112L
#define INTERP3D_ALIGN32 _Alignas(32)
#else
#define INTERP3D_ALIGN32
#endif
#endif

#ifdef _OPENMP
static inline int interp3d_thread_num(void) { return omp_get_thread_num(); }
static inline int interp3d_num_threads(void) { return omp_get_num_threads(); }
#else
static inline int interp3d_thread_num(void) { return 0; }
static inline int interp3d_num_threads(void) { return 1; }
#endif

static inline void *interp3d_aligned_alloc_64(const size_t bytes, void **raw_out) {
  void *raw = malloc(bytes + 64u);
  *raw_out = raw;
  if (!raw)
    return NULL;
  return (void *)(((uintptr_t)raw + 63u) & ~(uintptr_t)63u);
} // END FUNCTION: interp3d_aligned_alloc_64

static inline double interp3d_hsum256_pd(__m256d v) {
  __m128d s = _mm_add_pd(_mm256_castpd256_pd128(v), _mm256_extractf128_pd(v, 1));
  return _mm_cvtsd_f64(_mm_add_sd(s, _mm_unpackhi_pd(s, s)));
} // END FUNCTION: interp3d_hsum256_pd

static inline void interp3d_store_4gf_1pt(__m256d v, REAL *restrict o0, REAL *restrict o1, REAL *restrict o2, REAL *restrict o3, const int pt) {
  INTERP3D_ALIGN32 double out4[4];
  _mm256_storeu_pd(out4, v);
  o0[pt] = out4[0];
  o1[pt] = out4[1];
  o2[pt] = out4[2];
  o3[pt] = out4[3];
} // END FUNCTION: interp3d_store_4gf_1pt

/**
 * Compute normalized uniform-grid Lagrange weights for all three axes using AVX2.
 *
 * @param INTERP_ORDER Interpolation stencil order.
 * @param[in] inv_denom Precomputed inverse Lagrange denominators of length INTERP_ORDER.
 * @param u0 Dimensionless offset along x0.
 * @param u1 Dimensionless offset along x1.
 * @param u2 Dimensionless offset along x2.
 * @param[out] c0 Output weights along x0 of length INTERP_ORDER.
 * @param[out] c1 Output weights along x1 of length INTERP_ORDER.
 * @param[out] c2 Output weights along x2 of length INTERP_ORDER.
 *
 * @pre REAL is double; falls back to scalar helper when INTERP_ORDER > INTERP3D_STACK_MAX_ORDER.
 */
static inline void interp3d_basis_coeffs_3axes_avx2(const int INTERP_ORDER, const REAL *restrict inv_denom, const REAL u0, const REAL u1,
                                                    const REAL u2, REAL *restrict c0, REAL *restrict c1, REAL *restrict c2) {
  if (INTERP_ORDER > INTERP3D_STACK_MAX_ORDER) {
    compute_lagrange_basis_coeffs_uniform_unit(INTERP_ORDER, inv_denom, u0, c0);
    compute_lagrange_basis_coeffs_uniform_unit(INTERP_ORDER, inv_denom, u1, c1);
    compute_lagrange_basis_coeffs_uniform_unit(INTERP_ORDER, inv_denom, u2, c2);
    return;
  } // END IF: order exceeds AVX2 stack capacity
  const __m256d vu = _mm256_set_pd(0.0, (double)u2, (double)u1, (double)u0);
  const __m256d one = _mm256_set1_pd(1.0);
  __m256d pref[INTERP3D_STACK_MAX_ORDER];
  __m256d p = one;
  __m256d vi = _mm256_setzero_pd();
  for (int i = 0; i < INTERP_ORDER; i++) {
    pref[i] = p;
    p = _mm256_mul_pd(p, _mm256_sub_pd(vu, vi));
    vi = _mm256_add_pd(vi, one);
  } // END LOOP: for i over prefix products
  __m256d s = one;
  vi = _mm256_set1_pd((double)(INTERP_ORDER - 1));
  double tmp[4];
  for (int i = INTERP_ORDER - 1; i >= 0; i--) {
    _mm256_storeu_pd(tmp, _mm256_mul_pd(_mm256_mul_pd(pref[i], s), _mm256_set1_pd((double)inv_denom[i])));
    c0[i] = (REAL)tmp[0];
    c1[i] = (REAL)tmp[1];
    c2[i] = (REAL)tmp[2];
    s = _mm256_mul_pd(s, _mm256_sub_pd(vu, vi));
    vi = _mm256_sub_pd(vi, one);
  } // END LOOP: for i over suffix products
} // END FUNCTION: interp3d_basis_coeffs_3axes_avx2

/**
 * Compute 1D normalized Lagrange weights for four destination points simultaneously into a strided buffer.
 *
 * @param INTERP_ORDER Interpolation stencil order.
 * @param[in] inv_denom Precomputed inverse Lagrange denominators of length INTERP_ORDER.
 * @param vu Four dimensionless offsets packed into an AVX2 vector.
 * @param[out] c_out Output weight buffer storing 4 doubles at offset i * stride for each stencil index i.
 * @param stride Element stride between successive stencil indices in c_out.
 *
 * @pre 1 <= INTERP_ORDER <= INTERP3D_STACK_MAX_ORDER and stride >= 4.
 */
static inline void interp3d_basis_coeffs_4pts_strided_avx2(const int INTERP_ORDER, const REAL *restrict inv_denom, const __m256d vu,
                                                           double *restrict c_out, const int stride) {
  if (INTERP_ORDER > INTERP3D_STACK_MAX_ORDER)
    return;
  const __m256d one = _mm256_set1_pd(1.0);
  __m256d pref[INTERP3D_STACK_MAX_ORDER];
  __m256d p = one;
  __m256d vi = _mm256_setzero_pd();
  for (int i = 0; i < INTERP_ORDER; i++) {
    pref[i] = p;
    p = _mm256_mul_pd(p, _mm256_sub_pd(vu, vi));
    vi = _mm256_add_pd(vi, one);
  } // END LOOP: for i over prefix products
  __m256d s = one;
  vi = _mm256_set1_pd((double)(INTERP_ORDER - 1));
  for (int i = INTERP_ORDER - 1; i >= 0; i--) {
    _mm256_storeu_pd(c_out + i * stride, _mm256_mul_pd(_mm256_mul_pd(pref[i], s), _mm256_set1_pd((double)inv_denom[i])));
    s = _mm256_mul_pd(s, _mm256_sub_pd(vu, vi));
    vi = _mm256_sub_pd(vi, one);
  } // END LOOP: for i over suffix products
} // END FUNCTION: interp3d_basis_coeffs_4pts_strided_avx2

/**
 * Transpose-pack an active 3D sub-grid of four SoA gridfunctions into AoS layout P[j2][j1][j0][4].
 *
 * @param b0_min Lower x0 index of the active source bounding box.
 * @param b1_min Lower x1 index of the active source bounding box.
 * @param b2_min Lower x2 index of the active source bounding box.
 * @param sub_N0 Number of source points along x0 in the active bounding box (including stencil width).
 * @param sub_N1 Number of source points along x1 in the active bounding box.
 * @param sub_N2 Number of source points along x2 in the active bounding box.
 * @param s1 Source grid stride along x1.
 * @param s2 Source grid stride along x2.
 * @param[in] g0 First source gridfunction.
 * @param[in] g1 Second source gridfunction.
 * @param[in] g2 Third source gridfunction.
 * @param[in] g3 Fourth source gridfunction.
 * @param[out] packed 32-byte-aligned output AoS buffer of length 4 * sub_N0 * sub_N1 * sub_N2.
 *
 * @pre REAL is double, packed is 32-byte aligned, and this function is called inside an active OpenMP parallel region.
 */
static void interp3d_pack_4gf_bbox_avx2(const int b0_min, const int b1_min, const int b2_min, const int sub_N0, const int sub_N1,
                                        const int sub_N2, const ptrdiff_t s1, const ptrdiff_t s2, const REAL *restrict g0,
                                        const REAL *restrict g1, const REAL *restrict g2, const REAL *restrict g3,
                                        double *restrict packed) {
  const ptrdiff_t n12 = (ptrdiff_t)sub_N1 * (ptrdiff_t)sub_N2;
  const int n0_4 = sub_N0 & ~3;
#pragma omp for schedule(static)
  for (ptrdiff_t k12 = 0; k12 < n12; ++k12) {
    const ptrdiff_t j2 = k12 / (ptrdiff_t)sub_N1;
    const ptrdiff_t j1 = k12 - j2 * (ptrdiff_t)sub_N1;
    const ptrdiff_t src_off = (ptrdiff_t)b0_min + ((ptrdiff_t)b1_min + j1) * s1 + ((ptrdiff_t)b2_min + j2) * s2;
    const REAL *restrict r0 = g0 + src_off;
    const REAL *restrict r1 = g1 + src_off;
    const REAL *restrict r2 = g2 + src_off;
    const REAL *restrict r3 = g3 + src_off;
    double *restrict dst_row = packed + k12 * (ptrdiff_t)sub_N0 * 4;
    for (int j0 = 0; j0 < n0_4; j0 += 4) {
      const __m256d v0 = _mm256_loadu_pd(r0 + j0), v1 = _mm256_loadu_pd(r1 + j0);
      const __m256d v2 = _mm256_loadu_pd(r2 + j0), v3 = _mm256_loadu_pd(r3 + j0);
      const __m256d t0 = _mm256_unpacklo_pd(v0, v1), t1 = _mm256_unpackhi_pd(v0, v1);
      const __m256d t2 = _mm256_unpacklo_pd(v2, v3), t3 = _mm256_unpackhi_pd(v2, v3);
      double *restrict d = dst_row + (ptrdiff_t)j0 * 4;
      _mm256_store_pd(d + 0, _mm256_permute2f128_pd(t0, t2, 0x20));
      _mm256_store_pd(d + 4, _mm256_permute2f128_pd(t1, t3, 0x20));
      _mm256_store_pd(d + 8, _mm256_permute2f128_pd(t0, t2, 0x31));
      _mm256_store_pd(d + 12, _mm256_permute2f128_pd(t1, t3, 0x31));
    } // END LOOP: for j0 packing 4-point blocks
    for (int j0 = n0_4; j0 < sub_N0; ++j0) {
      double *restrict d = dst_row + (ptrdiff_t)j0 * 4;
      d[0] = r0[j0];
      d[1] = r1[j0];
      d[2] = r2[j0];
      d[3] = r3[j0];
    } // END LOOP: for j0 packing row tail
  } // END LOOP: for k12 over active rows
} // END FUNCTION: interp3d_pack_4gf_bbox_avx2

/**
 * Evaluate a 3rd-order separable AVX2+FMA contraction on a packed 4-GF stencil.
 *
 * @param[in] p_z Pointer to the stencil base in the packed 4-GF array.
 * @param[in] p_pf Optional pointer to the next stencil base for prefetching, or NULL.
 * @param ps1 Packed array stride along x1 in doubles.
 * @param ps2 Packed array stride along x2 in doubles.
 * @param u0 Dimensionless offset along x0.
 * @param u1 Dimensionless offset along x1.
 * @param u2 Dimensionless offset along x2.
 * @return Vector of four interpolated gridfunction values.
 *
 * @pre p_z is 32-byte aligned and ps1, ps2 are multiples of 4 doubles.
 */
static inline __m256d interp3d_eval_packed4_order3(const double *restrict p_z, const double *restrict p_pf, const ptrdiff_t ps1,
                                                   const ptrdiff_t ps2, const double u0, const double u1, const double u2) {
  const double c0[3] = {0.5 * (u0 - 1.0) * (u0 - 2.0), -u0 * (u0 - 2.0), 0.5 * u0 * (u0 - 1.0)};
  const double c1[3] = {0.5 * (u1 - 1.0) * (u1 - 2.0), -u1 * (u1 - 2.0), 0.5 * u1 * (u1 - 1.0)};
  const double c2[3] = {0.5 * (u2 - 1.0) * (u2 - 2.0), -u2 * (u2 - 2.0), 0.5 * u2 * (u2 - 1.0)};
  if (p_pf) {
    _mm_prefetch((const char *)p_pf, _MM_HINT_T0);
    _mm_prefetch((const char *)(p_pf + ps1), _MM_HINT_T0);
    _mm_prefetch((const char *)(p_pf + 2 * ps1), _MM_HINT_T0);
  } // END IF: prefetch next stencil
  __m256d a0 = _mm256_setzero_pd(), a1 = _mm256_setzero_pd(), a2 = _mm256_setzero_pd();
  for (int ix2 = 0; ix2 < 3; ++ix2) {
    const double *restrict r = p_z;
    for (int ix1 = 0; ix1 < 3; ++ix1, r += ps1) {
      const __m256d w = _mm256_set1_pd(c1[ix1] * c2[ix2]);
      a0 = _mm256_fmadd_pd(_mm256_load_pd(r + 0), w, a0);
      a1 = _mm256_fmadd_pd(_mm256_load_pd(r + 4), w, a1);
      a2 = _mm256_fmadd_pd(_mm256_load_pd(r + 8), w, a2);
    } // END LOOP: for ix1 over x1 stencil
    p_z += ps2;
  } // END LOOP: for ix2 over x2 stencil
  return _mm256_fmadd_pd(a0, _mm256_set1_pd(c0[0]),
                         _mm256_fmadd_pd(a1, _mm256_set1_pd(c0[1]), _mm256_mul_pd(a2, _mm256_set1_pd(c0[2]))));
} // END FUNCTION: interp3d_eval_packed4_order3
"""
    for order in (5, 7):
        odd_tail = (
            f"  s0 = _mm256_fmadd_pd(acc[{order - 1}], _mm256_set1_pd(c0[{order - 1}]), s0);\n"
            if (order & 1)
            else ""
        )
        prefunc += f"""
/**
 * Evaluate an order-{order} single-point packed 4-GF AVX2+FMA separable contraction.
 *
 * @param[in] p_z Pointer to the stencil base in the packed 4-GF array.
 * @param ps1 Packed array stride along x1 in doubles.
 * @param ps2 Packed array stride along x2 in doubles.
 * @param[in] c0 Normalized Lagrange weights along x0 of length {order}.
 * @param[in] c1 Normalized Lagrange weights along x1 of length {order}.
 * @param[in] c2 Normalized Lagrange weights along x2 of length {order}.
 * @return Vector of four interpolated gridfunction values.
 *
 * @pre p_z is 32-byte aligned and ps1, ps2 are multiples of 4 doubles.
 */
static inline __m256d interp3d_eval_packed4_acc_{order}(const double *restrict p_z, const ptrdiff_t ps1, const ptrdiff_t ps2,
                                                        const REAL *restrict c0, const REAL *restrict c1, const REAL *restrict c2) {{
  __m256d acc[{order}];
  for (int k = 0; k < {order}; ++k)
    acc[k] = _mm256_setzero_pd();
  for (int ix2 = 0; ix2 < {order}; ++ix2, p_z += ps2) {{
    const double c2_i = c2[ix2];
    const double *restrict r = p_z;
    for (int ix1 = 0; ix1 < {order}; ++ix1, r += ps1) {{
      const __m256d w = _mm256_set1_pd(c1[ix1] * c2_i);
      for (int k = 0; k < {order}; ++k)
        acc[k] = _mm256_fmadd_pd(_mm256_load_pd(r + 4 * k), w, acc[k]);
    }} // END LOOP: for ix1 over x1 stencil
  }} // END LOOP: for ix2 over x2 stencil
  __m256d s0 = _mm256_mul_pd(acc[0], _mm256_set1_pd(c0[0]));
  __m256d s1 = _mm256_mul_pd(acc[1], _mm256_set1_pd(c0[1]));
  for (int k = 2; k + 1 < {order}; k += 2) {{
    s0 = _mm256_fmadd_pd(acc[k], _mm256_set1_pd(c0[k]), s0);
    s1 = _mm256_fmadd_pd(acc[k + 1], _mm256_set1_pd(c0[k + 1]), s1);
  }} // END LOOP: for k over x0 weights
{odd_tail}  return _mm256_add_pd(s0, s1);
}} // END FUNCTION: interp3d_eval_packed4_acc_{order}
"""

    prefunc += r"""
/**
 * Evaluate an arbitrary-order single-point packed 4-GF AVX2+FMA contraction in 8-element x0 blocks.
 *
 * @param N Interpolation stencil order.
 * @param[in] p_z Pointer to the stencil base in the packed 4-GF array.
 * @param ps1 Packed array stride along x1 in doubles.
 * @param ps2 Packed array stride along x2 in doubles.
 * @param[in] c0 Normalized Lagrange weights along x0 of length N.
 * @param[in] c1 Normalized Lagrange weights along x1 of length N.
 * @param[in] c2 Normalized Lagrange weights along x2 of length N.
 * @return Vector of four interpolated gridfunction values.
 *
 * @pre p_z is 32-byte aligned and ps1, ps2 are multiples of 4 doubles.
 */
static INTERP3D_NOINLINE __m256d interp3d_eval_packed4_blocked8(const int N, const double *restrict p_z, const ptrdiff_t ps1,
                                                                const ptrdiff_t ps2, const REAL *restrict c0, const REAL *restrict c1,
                                                                const REAL *restrict c2) {
  __m256d sum = _mm256_setzero_pd();
  int k0 = 0;
  for (; k0 + 7 < N; k0 += 8) {
    __m256d a[8];
    for (int k = 0; k < 8; ++k)
      a[k] = _mm256_setzero_pd();
    const double *restrict pz = p_z + (ptrdiff_t)k0 * 4;
    for (int ix2 = 0; ix2 < N; ++ix2, pz += ps2) {
      const double c2_i = c2[ix2];
      const double *restrict r = pz;
      for (int ix1 = 0; ix1 < N; ++ix1, r += ps1) {
        const __m256d w = _mm256_set1_pd(c1[ix1] * c2_i);
        for (int k = 0; k < 8; ++k)
          a[k] = _mm256_fmadd_pd(_mm256_load_pd(r + 4 * k), w, a[k]);
      } // END LOOP: for ix1 over x1 stencil
    } // END LOOP: for ix2 over x2 stencil
    for (int k = 0; k < 8; ++k)
      sum = _mm256_fmadd_pd(a[k], _mm256_set1_pd(c0[k0 + k]), sum);
  } // END LOOP: for k0 over 8-point blocks
  const int rem = N - k0;
  if (rem > 0) {
    __m256d a[7];
    for (int k = 0; k < rem; ++k)
      a[k] = _mm256_setzero_pd();
    const double *restrict pz = p_z + (ptrdiff_t)k0 * 4;
    for (int ix2 = 0; ix2 < N; ++ix2, pz += ps2) {
      const double c2_i = c2[ix2];
      const double *restrict r = pz;
      for (int ix1 = 0; ix1 < N; ++ix1, r += ps1) {
        const __m256d w = _mm256_set1_pd(c1[ix1] * c2_i);
        for (int k = 0; k < rem; ++k)
          a[k] = _mm256_fmadd_pd(_mm256_load_pd(r + 4 * k), w, a[k]);
      } // END LOOP: for ix1 over x1 stencil
    } // END LOOP: for ix2 over x2 stencil
    for (int k = 0; k < rem; ++k)
      sum = _mm256_fmadd_pd(a[k], _mm256_set1_pd(c0[k0 + k]), sum);
  } // END IF: remaining x0 points
  return sum;
} // END FUNCTION: interp3d_eval_packed4_blocked8

static inline __m256d interp3d_eval_packed4_1pt(const int N, const double *restrict p_z, const ptrdiff_t ps1, const ptrdiff_t ps2,
                                                const REAL *restrict c0, const REAL *restrict c1, const REAL *restrict c2) {
  if (N == 5)
    return interp3d_eval_packed4_acc_5(p_z, ps1, ps2, c0, c1, c2);
  if (N == 7)
    return interp3d_eval_packed4_acc_7(p_z, ps1, ps2, c0, c1, c2);
  return interp3d_eval_packed4_blocked8(N, p_z, ps1, ps2, c0, c1, c2);
} // END FUNCTION: interp3d_eval_packed4_1pt

/**
 * Evaluate a single destination point on the bounding-box packed 4-GF grid with bounds checking.
 *
 * @param N Interpolation stencil order.
 * @param Ng Half-stencil width (n_interp_ghosts).
 * @param[in] inv_denom Precomputed inverse Lagrange denominators of length N.
 * @param[in] packed Bounding-box packed 4-GF source buffer.
 * @param b0_min Lower x0 index of the packed bounding box.
 * @param b1_min Lower x1 index of the packed bounding box.
 * @param b2_min Lower x2 index of the packed bounding box.
 * @param ps1 Packed array stride along x1 in doubles.
 * @param ps2 Packed array stride along x2 in doubles.
 * @param[in] sx0 Source grid x0 coordinate array.
 * @param[in] sx1 Source grid x1 coordinate array.
 * @param[in] sx2 Source grid x2 coordinate array.
 * @param inv0 Reciprocal source spacing along x0.
 * @param inv1 Reciprocal source spacing along x1.
 * @param inv2 Reciprocal source spacing along x2.
 * @param max_b0 Maximum valid stencil base index along x0.
 * @param max_b1 Maximum valid stencil base index along x1.
 * @param max_b2 Maximum valid stencil base index along x2.
 * @param[in] dst_pt Three destination coordinates (x0, x1, x2).
 * @param[out] c_buf Thread-local scratch buffer of length at least 3 * N for basis weights.
 * @param[out] o0 Output array for gridfunction 0.
 * @param[out] o1 Output array for gridfunction 1.
 * @param[out] o2 Output array for gridfunction 2.
 * @param[out] o3 Output array for gridfunction 3.
 * @param pt Destination point index to write.
 * @param[in,out] error_flag Shared error flag updated atomically on out-of-bounds points.
 *
 * @pre packed is 32-byte aligned, ps1 and ps2 are multiples of 4, and every in-bounds point satisfies b_i >= b_i_min.
 */
static INTERP3D_NOINLINE void interp3d_eval_packed4_pt_safe(
    const int N, const int Ng, const REAL *restrict inv_denom, const double *restrict packed, const int b0_min, const int b1_min,
    const int b2_min, const ptrdiff_t ps1, const ptrdiff_t ps2, const REAL *restrict sx0, const REAL *restrict sx1,
    const REAL *restrict sx2, const REAL inv0, const REAL inv1, const REAL inv2, const int max_b0, const int max_b1, const int max_b2,
    const REAL dst_pt[3], REAL *restrict c_buf, REAL *restrict o0, REAL *restrict o1, REAL *restrict o2, REAL *restrict o3, const int pt,
    int *error_flag) {
  const int b0 = (int)((dst_pt[0] - sx0[0]) * inv0 + 0.5) - Ng;
  const int b1 = (int)((dst_pt[1] - sx1[0]) * inv1 + 0.5) - Ng;
  const int b2 = (int)((dst_pt[2] - sx2[0]) * inv2 + 0.5) - Ng;
  if ((unsigned)b0 > (unsigned)max_b0 || (unsigned)b1 > (unsigned)max_b1 || (unsigned)b2 > (unsigned)max_b2) {
    interp3d_set_error_flag(error_flag, INTERP3D_GENERAL_HORIZON_OUT_OF_BOUNDS);
    return;
  } // END IF: destination point out of bounds
  const double *restrict p_z =
      packed + (ptrdiff_t)(b0 - b0_min) * 4 + (ptrdiff_t)(b1 - b1_min) * ps1 + (ptrdiff_t)(b2 - b2_min) * ps2;
  const REAL u0 = (dst_pt[0] - sx0[b0]) * inv0, u1 = (dst_pt[1] - sx1[b1]) * inv1, u2 = (dst_pt[2] - sx2[b2]) * inv2;
  if (N == 3) {
    interp3d_store_4gf_1pt(interp3d_eval_packed4_order3(p_z, NULL, ps1, ps2, u0, u1, u2), o0, o1, o2, o3, pt);
  } else {
    REAL *c0 = c_buf;
    REAL *c1 = c0 + N, *c2 = c1 + N;
    interp3d_basis_coeffs_3axes_avx2(N, inv_denom, u0, u1, u2, c0, c1, c2);
    interp3d_store_4gf_1pt(interp3d_eval_packed4_1pt(N, p_z, ps1, ps2, c0, c1, c2), o0, o1, o2, o3, pt);
  } // END ELSE: general order packed4 evaluation
} // END FUNCTION: interp3d_eval_packed4_pt_safe

/**
 * Compute 3-axis Lagrange weights for 2 to 4 points sharing a cell base using AVX2.
 *
 * @param N Interpolation stencil order.
 * @param[in] inv_denom Precomputed inverse Lagrange denominators of length N.
 * @param[in] dst_x0x1x2 Array of destination coordinates.
 * @param[in] pids Indices of 2 to 4 destination points sharing the cell base.
 * @param count Active point count in pids (2, 3, or 4).
 * @param x0_b Source x0 coordinate at the cell base index.
 * @param x1_b Source x1 coordinate at the cell base index.
 * @param x2_b Source x2 coordinate at the cell base index.
 * @param inv0 Reciprocal source spacing along x0.
 * @param inv1 Reciprocal source spacing along x1.
 * @param inv2 Reciprocal source spacing along x2.
 * @param[out] c0 Strided output weight buffer for x0.
 * @param[out] c1 Strided output weight buffer for x1.
 * @param[out] c2 Strided output weight buffer for x2.
 * @param stride Element stride between successive stencil indices in c0, c1, and c2.
 *
 * @pre 2 <= count <= 4, N <= INTERP3D_STACK_MAX_ORDER, and stride >= 4.
 */
static INTERP3D_NOINLINE void interp3d_weights_4pts_3axes(const int N, const REAL *restrict inv_denom, const REAL dst_x0x1x2[][3],
                                                          const uint32_t pids[4], const int count, const REAL x0_b, const REAL x1_b,
                                                          const REAL x2_b, const REAL inv0, const REAL inv1, const REAL inv2,
                                                          double *restrict c0, double *restrict c1, double *restrict c2, const int stride) {
  const uint32_t p0 = pids[0], p1 = pids[1];
  const uint32_t p2 = (count > 2) ? pids[2] : p0, p3 = (count > 3) ? pids[3] : p0;
  interp3d_basis_coeffs_4pts_strided_avx2(
      N, inv_denom,
      _mm256_mul_pd(_mm256_sub_pd(_mm256_set_pd(dst_x0x1x2[p3][0], dst_x0x1x2[p2][0], dst_x0x1x2[p1][0], dst_x0x1x2[p0][0]), _mm256_set1_pd(x0_b)),
                    _mm256_set1_pd(inv0)),
      c0, stride);
  interp3d_basis_coeffs_4pts_strided_avx2(
      N, inv_denom,
      _mm256_mul_pd(_mm256_sub_pd(_mm256_set_pd(dst_x0x1x2[p3][1], dst_x0x1x2[p2][1], dst_x0x1x2[p1][1], dst_x0x1x2[p0][1]), _mm256_set1_pd(x1_b)),
                    _mm256_set1_pd(inv1)),
      c1, stride);
  interp3d_basis_coeffs_4pts_strided_avx2(
      N, inv_denom,
      _mm256_mul_pd(_mm256_sub_pd(_mm256_set_pd(dst_x0x1x2[p3][2], dst_x0x1x2[p2][2], dst_x0x1x2[p1][2], dst_x0x1x2[p0][2]), _mm256_set1_pd(x2_b)),
                    _mm256_set1_pd(inv2)),
      c2, stride);
} // END FUNCTION: interp3d_weights_4pts_3axes

/**
 * Evaluate six same-cell destination points on a packed 4-GF stencil with a 2-wide AVX2+FMA kernel.
 *
 * @param N Interpolation stencil order.
 * @param[in] p_z Pointer to the stencil base in the packed 4-GF array.
 * @param ps1 Packed array stride along x1 in doubles.
 * @param ps2 Packed array stride along x2 in doubles.
 * @param[in] c0_8 Stride-8 x0 weights for the six points.
 * @param[in] c1_8 Stride-8 x1 weights for the six points.
 * @param[in] c2_8 Stride-8 x2 weights for the six points.
 * @param[out] out Array of six 4-GF output vectors.
 *
 * @pre 1 <= N <= 16, p_z is 32-byte aligned, and ps1, ps2 are multiples of 4 doubles.
 */
static INTERP3D_NOINLINE void interp3d_eval_batch6_w2(const int N, const double *restrict p_z, const ptrdiff_t ps1, const ptrdiff_t ps2,
                                                      const double *restrict c0_8, const double *restrict c1_8, const double *restrict c2_8,
                                                      __m256d out[6]) {
  double w[256 * 6];
  for (int ix2 = 0; ix2 < N; ++ix2) {
    const double *restrict c2p = c2_8 + ix2 * 8;
    for (int ix1 = 0; ix1 < N; ++ix1) {
      const double *restrict c1p = c1_8 + ix1 * 8;
      double *restrict wp = w + (ix2 * N + ix1) * 6;
      for (int q = 0; q < 6; ++q)
        wp[q] = c1p[q] * c2p[q];
    } // END LOOP: for ix1 precomputing 2D weights
  } // END LOOP: for ix2 precomputing 2D weights
  __m256d sum[6];
  for (int q = 0; q < 6; ++q)
    sum[q] = _mm256_setzero_pd();
  int k0 = 0;
  for (; k0 + 1 < N; k0 += 2) {
    __m256d a0 = _mm256_setzero_pd(), a1 = _mm256_setzero_pd(), b0 = _mm256_setzero_pd(), b1 = _mm256_setzero_pd();
    __m256d c0v = _mm256_setzero_pd(), c1v = _mm256_setzero_pd(), d0 = _mm256_setzero_pd(), d1 = _mm256_setzero_pd();
    __m256d e0 = _mm256_setzero_pd(), e1 = _mm256_setzero_pd(), f0 = _mm256_setzero_pd(), f1 = _mm256_setzero_pd();
    const double *restrict pz = p_z + (ptrdiff_t)k0 * 4;
    const double *restrict wp = w;
    for (int ix2 = 0; ix2 < N; ++ix2, pz += ps2) {
      const double *restrict r = pz;
      for (int ix1 = 0; ix1 < N; ++ix1, r += ps1, wp += 6) {
        const __m256d v0 = _mm256_load_pd(r + 0), v1 = _mm256_load_pd(r + 4);
        __m256d ww = _mm256_set1_pd(wp[0]);
        a0 = _mm256_fmadd_pd(v0, ww, a0);
        a1 = _mm256_fmadd_pd(v1, ww, a1);
        ww = _mm256_set1_pd(wp[1]);
        b0 = _mm256_fmadd_pd(v0, ww, b0);
        b1 = _mm256_fmadd_pd(v1, ww, b1);
        ww = _mm256_set1_pd(wp[2]);
        c0v = _mm256_fmadd_pd(v0, ww, c0v);
        c1v = _mm256_fmadd_pd(v1, ww, c1v);
        ww = _mm256_set1_pd(wp[3]);
        d0 = _mm256_fmadd_pd(v0, ww, d0);
        d1 = _mm256_fmadd_pd(v1, ww, d1);
        ww = _mm256_set1_pd(wp[4]);
        e0 = _mm256_fmadd_pd(v0, ww, e0);
        e1 = _mm256_fmadd_pd(v1, ww, e1);
        ww = _mm256_set1_pd(wp[5]);
        f0 = _mm256_fmadd_pd(v0, ww, f0);
        f1 = _mm256_fmadd_pd(v1, ww, f1);
      } // END LOOP: for ix1 over x1 stencil
    } // END LOOP: for ix2 over x2 stencil
    const double *restrict ck0 = c0_8 + k0 * 8, *restrict ck1 = ck0 + 8;
    sum[0] = _mm256_fmadd_pd(a0, _mm256_set1_pd(ck0[0]), _mm256_fmadd_pd(a1, _mm256_set1_pd(ck1[0]), sum[0]));
    sum[1] = _mm256_fmadd_pd(b0, _mm256_set1_pd(ck0[1]), _mm256_fmadd_pd(b1, _mm256_set1_pd(ck1[1]), sum[1]));
    sum[2] = _mm256_fmadd_pd(c0v, _mm256_set1_pd(ck0[2]), _mm256_fmadd_pd(c1v, _mm256_set1_pd(ck1[2]), sum[2]));
    sum[3] = _mm256_fmadd_pd(d0, _mm256_set1_pd(ck0[3]), _mm256_fmadd_pd(d1, _mm256_set1_pd(ck1[3]), sum[3]));
    sum[4] = _mm256_fmadd_pd(e0, _mm256_set1_pd(ck0[4]), _mm256_fmadd_pd(e1, _mm256_set1_pd(ck1[4]), sum[4]));
    sum[5] = _mm256_fmadd_pd(f0, _mm256_set1_pd(ck0[5]), _mm256_fmadd_pd(f1, _mm256_set1_pd(ck1[5]), sum[5]));
  } // END LOOP: for k0 over 2-point pairs
  if (k0 < N) {
    __m256d a[6];
    for (int q = 0; q < 6; ++q)
      a[q] = _mm256_setzero_pd();
    const double *restrict pz = p_z + (ptrdiff_t)k0 * 4;
    const double *restrict wp = w;
    for (int ix2 = 0; ix2 < N; ++ix2, pz += ps2) {
      const double *restrict r = pz;
      for (int ix1 = 0; ix1 < N; ++ix1, r += ps1, wp += 6) {
        const __m256d v0 = _mm256_load_pd(r + 0);
        for (int q = 0; q < 6; ++q)
          a[q] = _mm256_fmadd_pd(v0, _mm256_set1_pd(wp[q]), a[q]);
      } // END LOOP: for ix1 over x1 stencil
    } // END LOOP: for ix2 over x2 stencil
    const double *restrict ck0 = c0_8 + k0 * 8;
    for (int q = 0; q < 6; ++q)
      sum[q] = _mm256_fmadd_pd(a[q], _mm256_set1_pd(ck0[q]), sum[q]);
  } // END IF: final odd x0 slice
  for (int q = 0; q < 6; ++q)
    out[q] = sum[q];
} // END FUNCTION: interp3d_eval_batch6_w2

/**
 * Evaluate four same-cell destination points on a packed 4-GF stencil with a 2-wide AVX2+FMA kernel.
 *
 * @param N Interpolation stencil order.
 * @param[in] p_z Pointer to the stencil base in the packed 4-GF array.
 * @param ps1 Packed array stride along x1 in doubles.
 * @param ps2 Packed array stride along x2 in doubles.
 * @param[in] c0_4 Stride-4 x0 weights for the four points.
 * @param[in] c1_4 Stride-4 x1 weights for the four points.
 * @param[in] c2_4 Stride-4 x2 weights for the four points.
 * @param[out] out Array of four 4-GF output vectors.
 *
 * @pre 1 <= N <= 16, p_z is 32-byte aligned, and ps1, ps2 are multiples of 4 doubles.
 */
static INTERP3D_NOINLINE void interp3d_eval_batch4_w2(const int N, const double *restrict p_z, const ptrdiff_t ps1, const ptrdiff_t ps2,
                                                      const double *restrict c0_4, const double *restrict c1_4, const double *restrict c2_4,
                                                      __m256d out[4]) {
  INTERP3D_ALIGN32 double w[256 * 4];
  for (int ix2 = 0; ix2 < N; ++ix2) {
    const __m256d vc2 = _mm256_loadu_pd(c2_4 + ix2 * 4);
    for (int ix1 = 0; ix1 < N; ++ix1)
      _mm256_storeu_pd(w + (ix2 * N + ix1) * 4, _mm256_mul_pd(_mm256_loadu_pd(c1_4 + ix1 * 4), vc2));
  } // END LOOP: for ix2 precomputing 2D weights
  __m256d sum[4];
  for (int q = 0; q < 4; ++q)
    sum[q] = _mm256_setzero_pd();
  int k0 = 0;
  for (; k0 + 1 < N; k0 += 2) {
    __m256d a0 = _mm256_setzero_pd(), a1 = _mm256_setzero_pd(), b0 = _mm256_setzero_pd(), b1 = _mm256_setzero_pd();
    __m256d c0v = _mm256_setzero_pd(), c1v = _mm256_setzero_pd(), d0 = _mm256_setzero_pd(), d1 = _mm256_setzero_pd();
    const double *restrict pz = p_z + (ptrdiff_t)k0 * 4;
    const double *restrict wp = w;
    for (int ix2 = 0; ix2 < N; ++ix2, pz += ps2) {
      const double *restrict r = pz;
      for (int ix1 = 0; ix1 < N; ++ix1, r += ps1, wp += 4) {
        const __m256d v0 = _mm256_load_pd(r + 0), v1 = _mm256_load_pd(r + 4);
        __m256d ww = _mm256_set1_pd(wp[0]);
        a0 = _mm256_fmadd_pd(v0, ww, a0);
        a1 = _mm256_fmadd_pd(v1, ww, a1);
        ww = _mm256_set1_pd(wp[1]);
        b0 = _mm256_fmadd_pd(v0, ww, b0);
        b1 = _mm256_fmadd_pd(v1, ww, b1);
        ww = _mm256_set1_pd(wp[2]);
        c0v = _mm256_fmadd_pd(v0, ww, c0v);
        c1v = _mm256_fmadd_pd(v1, ww, c1v);
        ww = _mm256_set1_pd(wp[3]);
        d0 = _mm256_fmadd_pd(v0, ww, d0);
        d1 = _mm256_fmadd_pd(v1, ww, d1);
      } // END LOOP: for ix1 over x1 stencil
    } // END LOOP: for ix2 over x2 stencil
    const double *restrict ck0 = c0_4 + k0 * 4, *restrict ck1 = ck0 + 4;
    sum[0] = _mm256_fmadd_pd(a0, _mm256_set1_pd(ck0[0]), _mm256_fmadd_pd(a1, _mm256_set1_pd(ck1[0]), sum[0]));
    sum[1] = _mm256_fmadd_pd(b0, _mm256_set1_pd(ck0[1]), _mm256_fmadd_pd(b1, _mm256_set1_pd(ck1[1]), sum[1]));
    sum[2] = _mm256_fmadd_pd(c0v, _mm256_set1_pd(ck0[2]), _mm256_fmadd_pd(c1v, _mm256_set1_pd(ck1[2]), sum[2]));
    sum[3] = _mm256_fmadd_pd(d0, _mm256_set1_pd(ck0[3]), _mm256_fmadd_pd(d1, _mm256_set1_pd(ck1[3]), sum[3]));
  } // END LOOP: for k0 over 2-point pairs
  if (k0 < N) {
    __m256d a[4];
    for (int q = 0; q < 4; ++q)
      a[q] = _mm256_setzero_pd();
    const double *restrict pz = p_z + (ptrdiff_t)k0 * 4;
    const double *restrict wp = w;
    for (int ix2 = 0; ix2 < N; ++ix2, pz += ps2) {
      const double *restrict r = pz;
      for (int ix1 = 0; ix1 < N; ++ix1, r += ps1, wp += 4) {
        const __m256d v0 = _mm256_load_pd(r + 0);
        for (int q = 0; q < 4; ++q)
          a[q] = _mm256_fmadd_pd(v0, _mm256_set1_pd(wp[q]), a[q]);
      } // END LOOP: for ix1 over x1 stencil
    } // END LOOP: for ix2 over x2 stencil
    const double *restrict ck0 = c0_4 + k0 * 4;
    for (int q = 0; q < 4; ++q)
      sum[q] = _mm256_fmadd_pd(a[q], _mm256_set1_pd(ck0[q]), sum[q]);
  } // END IF: final odd x0 slice
  for (int q = 0; q < 4; ++q)
    out[q] = sum[q];
} // END FUNCTION: interp3d_eval_batch4_w2

/**
 * Evaluate two same-cell destination points on a packed 4-GF stencil with a 4-wide AVX2+FMA kernel.
 *
 * @param N Interpolation stencil order.
 * @param[in] p_z Pointer to the stencil base in the packed 4-GF array.
 * @param ps1 Packed array stride along x1 in doubles.
 * @param ps2 Packed array stride along x2 in doubles.
 * @param[in] c0A Normalized x0 weights for point A of length N.
 * @param[in] c1A Normalized x1 weights for point A of length N.
 * @param[in] c2A Normalized x2 weights for point A of length N.
 * @param[in] c0B Normalized x0 weights for point B of length N.
 * @param[in] c1B Normalized x1 weights for point B of length N.
 * @param[in] c2B Normalized x2 weights for point B of length N.
 * @param[out] outA Output 4-GF vector for point A.
 * @param[out] outB Output 4-GF vector for point B.
 *
 * @pre p_z is 32-byte aligned and ps1, ps2 are multiples of 4 doubles.
 */
static INTERP3D_NOINLINE void interp3d_eval_batch2_w4(const int N, const double *restrict p_z, const ptrdiff_t ps1, const ptrdiff_t ps2,
                                                      const REAL *restrict c0A, const REAL *restrict c1A, const REAL *restrict c2A,
                                                      const REAL *restrict c0B, const REAL *restrict c1B, const REAL *restrict c2B,
                                                      __m256d *outA, __m256d *outB) {
  __m256d sumA = _mm256_setzero_pd(), sumB = _mm256_setzero_pd();
  int k0 = 0;
  for (; k0 + 3 < N; k0 += 4) {
    __m256d a[4] = {_mm256_setzero_pd(), _mm256_setzero_pd(), _mm256_setzero_pd(), _mm256_setzero_pd()};
    __m256d b[4] = {_mm256_setzero_pd(), _mm256_setzero_pd(), _mm256_setzero_pd(), _mm256_setzero_pd()};
    const double *restrict pz = p_z + (ptrdiff_t)k0 * 4;
    for (int ix2 = 0; ix2 < N; ++ix2, pz += ps2) {
      const double c2a = c2A[ix2], c2b = c2B[ix2];
      const double *restrict r = pz;
      for (int ix1 = 0; ix1 < N; ++ix1, r += ps1) {
        const __m256d wa = _mm256_set1_pd(c1A[ix1] * c2a), wb = _mm256_set1_pd(c1B[ix1] * c2b);
        for (int k = 0; k < 4; ++k) {
          const __m256d v = _mm256_load_pd(r + 4 * k);
          a[k] = _mm256_fmadd_pd(v, wa, a[k]);
          b[k] = _mm256_fmadd_pd(v, wb, b[k]);
        } // END LOOP: for k over 4-point tile
      } // END LOOP: for ix1 over x1 stencil
    } // END LOOP: for ix2 over x2 stencil
    for (int k = 0; k < 4; ++k) {
      sumA = _mm256_fmadd_pd(a[k], _mm256_set1_pd(c0A[k0 + k]), sumA);
      sumB = _mm256_fmadd_pd(b[k], _mm256_set1_pd(c0B[k0 + k]), sumB);
    } // END LOOP: for k over x0 weights
  } // END LOOP: for k0 over 4-point blocks
  const int rem = N - k0;
  if (rem > 0) {
    __m256d a[3] = {_mm256_setzero_pd(), _mm256_setzero_pd(), _mm256_setzero_pd()};
    __m256d b[3] = {_mm256_setzero_pd(), _mm256_setzero_pd(), _mm256_setzero_pd()};
    const double *restrict pz = p_z + (ptrdiff_t)k0 * 4;
    for (int ix2 = 0; ix2 < N; ++ix2, pz += ps2) {
      const double c2a = c2A[ix2], c2b = c2B[ix2];
      const double *restrict r = pz;
      for (int ix1 = 0; ix1 < N; ++ix1, r += ps1) {
        const __m256d wa = _mm256_set1_pd(c1A[ix1] * c2a), wb = _mm256_set1_pd(c1B[ix1] * c2b);
        for (int k = 0; k < rem; ++k) {
          const __m256d v = _mm256_load_pd(r + 4 * k);
          a[k] = _mm256_fmadd_pd(v, wa, a[k]);
          b[k] = _mm256_fmadd_pd(v, wb, b[k]);
        } // END LOOP: for k over tail points
      } // END LOOP: for ix1 over x1 stencil
    } // END LOOP: for ix2 over x2 stencil
    for (int k = 0; k < rem; ++k) {
      sumA = _mm256_fmadd_pd(a[k], _mm256_set1_pd(c0A[k0 + k]), sumA);
      sumB = _mm256_fmadd_pd(b[k], _mm256_set1_pd(c0B[k0 + k]), sumB);
    } // END LOOP: for k over tail weights
  } // END IF: remaining x0 points
  *outA = sumA;
  *outB = sumB;
} // END FUNCTION: interp3d_eval_batch2_w4

/**
 * Evaluate a single-gridfunction direct-SoA 3rd-order contraction reading strictly within [0, 2].
 *
 * @param s1 Source grid stride along x1.
 * @param s2 Source grid stride along x2.
 * @param base_offset Flat offset of stencil corner (b0, b1, b2) in g0.
 * @param[in] g0 Source gridfunction data array.
 * @param[in] c0 Normalized x0 weights of length 3.
 * @param[in] c1 Normalized x1 weights of length 3.
 * @param[in] c2 Normalized x2 weights of length 3.
 * @param[out] o0 Output interpolated scalar value.
 *
 * @pre REAL is double and base_offset addresses an in-bounds 3x3x3 stencil.
 */
static inline void interp3d_contract_soa_order3_1gf(const ptrdiff_t s1, const ptrdiff_t s2, const ptrdiff_t base_offset,
                                                    const REAL *restrict g0, const REAL c0[3], const REAL c1[3], const REAL c2[3],
                                                    REAL *restrict o0) {
  __m128d z01 = _mm_setzero_pd();
  double z2 = 0.0;
  const REAL *restrict pz = g0 + base_offset;
  for (int ix2 = 0; ix2 < 3; ++ix2, pz += s2) {
    const double c2_i = c2[ix2];
    const REAL *restrict r = pz;
    for (int ix1 = 0; ix1 < 3; ++ix1, r += s1) {
      const double w = c1[ix1] * c2_i;
      z01 = _mm_fmadd_pd(_mm_loadu_pd(r), _mm_set1_pd(w), z01);
      z2 += w * r[2];
    } // END LOOP: for ix1 over x1 stencil
  } // END LOOP: for ix2 over x2 stencil
  const __m128d prod = _mm_mul_pd(z01, _mm_set_pd(c0[1], c0[0]));
  *o0 = _mm_cvtsd_f64(_mm_add_sd(prod, _mm_unpackhi_pd(prod, prod))) + c0[2] * z2;
} // END FUNCTION: interp3d_contract_soa_order3_1gf
"""
    for nvec in (2, 3, 4):
        last_v = nvec - 1
        min_n = 4 * last_v + 1
        max_n = 4 * nvec
        prefunc += f"""
/**
 * Evaluate a single-gridfunction direct-SoA AVX2+FMA contraction using {nvec} 4-wide vectors along x0.
 *
 * @param N Interpolation stencil order.
 * @param s1 Source grid stride along x1.
 * @param s2 Source grid stride along x2.
 * @param base_offset Flat offset of stencil corner (b0, b1, b2) in g0.
 * @param[in] g0 Source gridfunction data array.
 * @param[in] c0 Normalized x0 weights of length N.
 * @param[in] c1 Normalized x1 weights of length N.
 * @param[in] c2 Normalized x2 weights of length N.
 * @param[out] o0 Output interpolated scalar value.
 *
 * @pre REAL is double and {min_n} <= N <= {max_n}; all loads stay strictly within [0, N - 1].
 */
static INTERP3D_NOINLINE void interp3d_contract_soa_{nvec}v_1gf(
    const int N, const ptrdiff_t s1, const ptrdiff_t s2, const ptrdiff_t base_offset, const REAL *restrict g0, const REAL *restrict c0,
    const REAL *restrict c1, const REAL *restrict c2, REAL *restrict o0) {{
  const int last_off = N - 4;
  __m256d z[{nvec}];
  for (int v = 0; v < {nvec}; ++v)
    z[v] = _mm256_setzero_pd();
  const REAL *restrict pz = g0 + base_offset;
  for (int ix2 = 0; ix2 < N; ++ix2, pz += s2) {{
    const REAL c2_i = c2[ix2];
    const REAL *restrict r = pz;
    for (int ix1 = 0; ix1 < N; ++ix1, r += s1) {{
      const __m256d w = _mm256_set1_pd(c1[ix1] * c2_i);
      for (int v = 0; v < {last_v}; ++v)
        z[v] = _mm256_fmadd_pd(_mm256_loadu_pd(r + 4 * v), w, z[v]);
      z[{last_v}] = _mm256_fmadd_pd(_mm256_loadu_pd(r + last_off), w, z[{last_v}]);
    }} // END LOOP: for ix1 over x1 stencil
  }} // END LOOP: for ix2 over x2 stencil
  double c_hi[4] = {{0.0, 0.0, 0.0, 0.0}};
  for (int k = {4 * last_v}; k < N; ++k)
    c_hi[k - last_off] = c0[k];
  __m256d d = _mm256_mul_pd(z[{last_v}], _mm256_loadu_pd(c_hi));
  for (int v = 0; v < {last_v}; ++v)
    d = _mm256_fmadd_pd(z[v], _mm256_loadu_pd(c0 + 4 * v), d);
  *o0 = interp3d_hsum256_pd(d);
}} // END FUNCTION: interp3d_contract_soa_{nvec}v_1gf

/**
 * Evaluate a two-gridfunction direct-SoA AVX2+FMA contraction using {nvec} 4-wide vectors along x0.
 *
 * @param N Interpolation stencil order.
 * @param s1 Source grid stride along x1.
 * @param s2 Source grid stride along x2.
 * @param base_offset Flat offset of stencil corner (b0, b1, b2) in g0 and g1.
 * @param[in] g0 First source gridfunction data array.
 * @param[in] g1 Second source gridfunction data array.
 * @param[in] c0 Normalized x0 weights of length N.
 * @param[in] c1 Normalized x1 weights of length N.
 * @param[in] c2 Normalized x2 weights of length N.
 * @param[out] o0 Output interpolated scalar value for g0.
 * @param[out] o1 Output interpolated scalar value for g1.
 *
 * @pre REAL is double and {min_n} <= N <= {max_n}; all loads stay strictly within [0, N - 1].
 */
static INTERP3D_NOINLINE void interp3d_contract_soa_{nvec}v_2gf(
    const int N, const ptrdiff_t s1, const ptrdiff_t s2, const ptrdiff_t base_offset, const REAL *restrict g0, const REAL *restrict g1,
    const REAL *restrict c0, const REAL *restrict c1, const REAL *restrict c2, REAL *restrict o0, REAL *restrict o1) {{
  const int last_off = N - 4;
  __m256d za[{nvec}], zb[{nvec}];
  for (int v = 0; v < {nvec}; ++v) {{
    za[v] = _mm256_setzero_pd();
    zb[v] = _mm256_setzero_pd();
  }} // END LOOP: for v zeroing accumulators
  const REAL *restrict pa = g0 + base_offset;
  const REAL *restrict pb = g1 + base_offset;
  for (int ix2 = 0; ix2 < N; ++ix2, pa += s2, pb += s2) {{
    const REAL c2_i = c2[ix2];
    const REAL *restrict ra = pa;
    const REAL *restrict rb = pb;
    for (int ix1 = 0; ix1 < N; ++ix1, ra += s1, rb += s1) {{
      const __m256d w = _mm256_set1_pd(c1[ix1] * c2_i);
      for (int v = 0; v < {last_v}; ++v) {{
        za[v] = _mm256_fmadd_pd(_mm256_loadu_pd(ra + 4 * v), w, za[v]);
        zb[v] = _mm256_fmadd_pd(_mm256_loadu_pd(rb + 4 * v), w, zb[v]);
      }} // END LOOP: for v over leading vectors
      za[{last_v}] = _mm256_fmadd_pd(_mm256_loadu_pd(ra + last_off), w, za[{last_v}]);
      zb[{last_v}] = _mm256_fmadd_pd(_mm256_loadu_pd(rb + last_off), w, zb[{last_v}]);
    }} // END LOOP: for ix1 over x1 stencil
  }} // END LOOP: for ix2 over x2 stencil
  double c_hi[4] = {{0.0, 0.0, 0.0, 0.0}};
  for (int k = {4 * last_v}; k < N; ++k)
    c_hi[k - last_off] = c0[k];
  const __m256d vchi = _mm256_loadu_pd(c_hi);
  __m256d da = _mm256_mul_pd(za[{last_v}], vchi);
  __m256d db = _mm256_mul_pd(zb[{last_v}], vchi);
  for (int v = 0; v < {last_v}; ++v) {{
    const __m256d vc = _mm256_loadu_pd(c0 + 4 * v);
    da = _mm256_fmadd_pd(za[v], vc, da);
    db = _mm256_fmadd_pd(zb[v], vc, db);
  }} // END LOOP: for v over x0 weights
  const __m256d h = _mm256_hadd_pd(da, db);
  const __m128d s = _mm_add_pd(_mm256_castpd256_pd128(h), _mm256_extractf128_pd(h, 1));
  *o0 = _mm_cvtsd_f64(s);
  *o1 = _mm_cvtsd_f64(_mm_unpackhi_pd(s, s));
}} // END FUNCTION: interp3d_contract_soa_{nvec}v_2gf
"""

    prefunc += r"""
#endif // defined(__AVX2__) && defined(__FMA__) && !defined(__CUDA_ARCH__)
"""

    desc = r"""Performs 3D Lagrange interpolation from a set of uniform grid points on the source grid to arbitrary destination points.

This function interpolates scalar grid functions from a source grid to a set of destination points in the x0, x1, and x2 directions,
using Lagrange interpolation of order INTERP_ORDER.

@param n_interp_ghosts Number of ghost zones from the center of source point; interpolation order = 2 * n_interp_ghosts + 1.
@param src_dxx0 Grid spacing in the x0 direction on the source grid.
@param src_dxx1 Grid spacing in the x1 direction on the source grid.
@param src_dxx2 Grid spacing in the x2 direction on the source grid.
@param src_Nxx_plus_2NGHOSTS0 Dimension of the source grid in x0, including ghost zones.
@param src_Nxx_plus_2NGHOSTS1 Dimension of the source grid in x1, including ghost zones.
@param src_Nxx_plus_2NGHOSTS2 Dimension of the source grid in x2, including ghost zones.
@param NUM_INTERP_GFS Number of grid functions to interpolate.
@param[in,out] src_x0x1x2 Arrays of coordinate values for x0, x1, and x2 on the source grid.
@param[in] src_gf_ptrs Array of pointers to source grid functions data.
@param num_dst_pts Number of destination points.
@param[in] dst_x0x1x2 Destination points' coordinates (x0, x1, x2).
@param[out] dst_data Output interpolated data for each grid function at the destination points, of size [NUM_INTERP_GFS][num_dst_pts].

@return Error code indicating success or type of error encountered.

@note The function interpolates each grid function and stores the results independently in dst_data[gf][dst_pt].
The source grid is assumed to be uniform in the x0, x1, and x2 directions.
Out-of-bounds destination points are skipped (leaving their dst_data entries untouched) and INTERP3D_GENERAL_HORIZON_OUT_OF_BOUNDS is returned.
"""

    cfunc_type = "int"
    name = "interpolation_3d_general__uniform_src_grid"

    # Parameter suffixes: C++ uses unsized pointers ([]); C uses sized arrays ([3], [NUM_INTERP_GFS])
    src_x0x1x2_suffix = "[]" if use_cpp else "[3]"
    interp_gfs_suffix = "[]" if use_cpp else "[NUM_INTERP_GFS]"
    params = f"""
        const int n_interp_ghosts, const REAL src_dxx0, const REAL src_dxx1, const REAL src_dxx2,
        const int src_Nxx_plus_2NGHOSTS0, const int src_Nxx_plus_2NGHOSTS1, const int src_Nxx_plus_2NGHOSTS2,
        const int NUM_INTERP_GFS, REAL *restrict src_x0x1x2{src_x0x1x2_suffix}, const REAL *restrict src_gf_ptrs{interp_gfs_suffix},
        const int num_dst_pts, const REAL dst_x0x1x2[][3], REAL *restrict dst_data{interp_gfs_suffix}"""

    body = r"""
  const int NinterpGHOSTS = n_interp_ghosts;
  const int INTERP_ORDER = (2 * NinterpGHOSTS + 1);

  const REAL src_invdxx0 = 1.0 / src_dxx0;
  const REAL src_invdxx1 = 1.0 / src_dxx1;
  const REAL src_invdxx2 = 1.0 / src_dxx2;

  if (src_x0x1x2 == NULL || src_x0x1x2[0] == NULL || src_x0x1x2[1] == NULL || src_x0x1x2[2] == NULL)
    return INTERP3D_GENERAL_NULL_PTRS;
  if (NUM_INTERP_GFS > 0) {
    if (src_gf_ptrs == NULL || dst_data == NULL)
      return INTERP3D_GENERAL_NULL_PTRS;
    for (int gf = 0; gf < NUM_INTERP_GFS; gf++) {
      if (src_gf_ptrs[gf] == NULL || dst_data[gf] == NULL)
        return INTERP3D_GENERAL_NULL_PTRS;
    } // END LOOP: for gf validating gridfunction pointers
  } // END IF: positive gridfunction count
  if (num_dst_pts > 0 && dst_x0x1x2 == NULL)
    return INTERP3D_GENERAL_NULL_PTRS;
  if (NinterpGHOSTS < 0 || INTERP_ORDER > src_Nxx_plus_2NGHOSTS0 || INTERP_ORDER > src_Nxx_plus_2NGHOSTS1 ||
      INTERP_ORDER > src_Nxx_plus_2NGHOSTS2)
    return INTERP3D_GENERAL_INTERP_ORDER_GT_NXX123;
  if (num_dst_pts <= 0 || NUM_INTERP_GFS <= 0)
    return INTERP_SUCCESS;

  const REAL *restrict src_x0 = src_x0x1x2[0], *restrict src_x1 = src_x0x1x2[1], *restrict src_x2 = src_x0x1x2[2];
  const REAL xmin0 = src_x0[0], xmin1 = src_x1[0], xmin2 = src_x2[0];
  const ptrdiff_t s1 = (ptrdiff_t)src_Nxx_plus_2NGHOSTS0;
  const ptrdiff_t s2 = s1 * (ptrdiff_t)src_Nxx_plus_2NGHOSTS1;
  const int max_b0 = src_Nxx_plus_2NGHOSTS0 - INTERP_ORDER;
  const int max_b1 = src_Nxx_plus_2NGHOSTS1 - INTERP_ORDER;
  const int max_b2 = src_Nxx_plus_2NGHOSTS2 - INTERP_ORDER;
  int error_flag = INTERP_SUCCESS;

  // Order 1 (nearest-neighbor): direct gather with zero packing and zero polynomial weights.
  if (INTERP_ORDER == 1) {
#pragma omp parallel for schedule(static)
    for (int pt = 0; pt < num_dst_pts; ++pt) {
      const int b0 = (int)((dst_x0x1x2[pt][0] - xmin0) * src_invdxx0 + 0.5);
      const int b1 = (int)((dst_x0x1x2[pt][1] - xmin1) * src_invdxx1 + 0.5);
      const int b2 = (int)((dst_x0x1x2[pt][2] - xmin2) * src_invdxx2 + 0.5);
      if ((unsigned)b0 > (unsigned)max_b0 || (unsigned)b1 > (unsigned)max_b1 || (unsigned)b2 > (unsigned)max_b2) {
        interp3d_set_error_flag(&error_flag, INTERP3D_GENERAL_HORIZON_OUT_OF_BOUNDS);
        continue;
      } // END IF: nearest-neighbor point out of bounds
      const ptrdiff_t idx = (ptrdiff_t)b0 + s1 * (ptrdiff_t)b1 + s2 * (ptrdiff_t)b2;
      for (int g = 0; g < NUM_INTERP_GFS; ++g)
        dst_data[g][pt] = src_gf_ptrs[g][idx];
    } // END LOOP: for pt over destination points
    return error_flag;
  } // END IF: order-1 nearest-neighbor fast path

  REAL inv_denom_stack[INTERP3D_STACK_MAX_ORDER];
  REAL *inv_denom_heap = (INTERP_ORDER > INTERP3D_STACK_MAX_ORDER) ? (REAL *)malloc(sizeof(REAL) * (size_t)INTERP_ORDER) : NULL;
  if (INTERP_ORDER > INTERP3D_STACK_MAX_ORDER && inv_denom_heap == NULL)
    return INTERP3D_GENERAL_NULL_PTRS;
  REAL *inv_denom = inv_denom_heap ? inv_denom_heap : inv_denom_stack;
  compute_inv_denom(INTERP_ORDER, inv_denom);

  int gf_start = 0;
#if defined(__AVX2__) && defined(__FMA__) && !defined(__CUDA_ARCH__)
  // Shared control state for the single-parallel-region AVX2+FMA packed-4GF engine.
  const size_t full_ntot = (size_t)src_Nxx_plus_2NGHOSTS0 * (size_t)src_Nxx_plus_2NGHOSTS1 * (size_t)src_Nxx_plus_2NGHOSTS2;
  const int do_bbox_scan = (full_ntot > (1u << 26)) || ((uint64_t)num_dst_pts <= (uint64_t)full_ntot * (uint64_t)(NUM_INTERP_GFS / 4));
  int b0_min = do_bbox_scan ? max_b0 : 0, b1_min = do_bbox_scan ? max_b1 : 0, b2_min = do_bbox_scan ? max_b2 : 0;
  int b0_max = do_bbox_scan ? -1 : max_b0, b1_max = do_bbox_scan ? -1 : max_b1, b2_max = do_bbox_scan ? -1 : max_b2;
  int n_valid = do_bbox_scan ? 0 : num_dst_pts;
  int use_packed4 = 0, use_global_tiled = 0, use_perthread_tiled = 0;
  int sub_N0 = 0, sub_N1 = 0, sub_N2 = 0;
  int T0 = 0, T1 = 0, T2 = 0, B0 = 0, B1 = 0, B2 = 0, n_bricks = 0, cells_per_brick = 0;
  int GCHUNK = 0, t_stride = 0, n_vc = 0, n_slices = 0, slice_pts = 24;
  ptrdiff_t ps1 = 0, ps2 = 0;
  size_t sub_pack_bytes = 0, sz_tcnt = 0, sz_boff = 0, sz_perm = 0, sz_u16 = 0;
  void *packed_raw = NULL, *tile_ws_raw = NULL;
  double *packed = NULL;
  char *tile_ws = NULL;
  const uint64_t n3 = (uint64_t)INTERP_ORDER * (uint64_t)INTERP_ORDER * (uint64_t)INTERP_ORDER;
  const int try_packed4 = (NUM_INTERP_GFS >= 4) && (num_dst_pts >= 128);
#endif // defined(__AVX2__) && defined(__FMA__) && !defined(__CUDA_ARCH__)

  // Single OpenMP parallel region covering packed-4GF setup, spatial sort, evaluation, and trailing SoA.
#pragma omp parallel
  {
#if defined(__AVX2__) && defined(__FMA__) && !defined(__CUDA_ARCH__)
    if (try_packed4) {
      if (do_bbox_scan) {
        int l_b0_min = max_b0, l_b1_min = max_b1, l_b2_min = max_b2;
        int l_b0_max = -1, l_b1_max = -1, l_b2_max = -1;
        int l_valid = 0;
#pragma omp for schedule(static) nowait
        for (int pt = 0; pt < num_dst_pts; ++pt) {
          const int b0 = (int)((dst_x0x1x2[pt][0] - xmin0) * src_invdxx0 + 0.5) - NinterpGHOSTS;
          const int b1 = (int)((dst_x0x1x2[pt][1] - xmin1) * src_invdxx1 + 0.5) - NinterpGHOSTS;
          const int b2 = (int)((dst_x0x1x2[pt][2] - xmin2) * src_invdxx2 + 0.5) - NinterpGHOSTS;
          if (INTERP3D_UNLIKELY((unsigned)b0 > (unsigned)max_b0 || (unsigned)b1 > (unsigned)max_b1 || (unsigned)b2 > (unsigned)max_b2)) {
            interp3d_set_error_flag(&error_flag, INTERP3D_GENERAL_HORIZON_OUT_OF_BOUNDS);
            continue;
          } // END IF: destination point out of bounds
          if (b0 < l_b0_min)
            l_b0_min = b0;
          if (b0 > l_b0_max)
            l_b0_max = b0;
          if (b1 < l_b1_min)
            l_b1_min = b1;
          if (b1 > l_b1_max)
            l_b1_max = b1;
          if (b2 < l_b2_min)
            l_b2_min = b2;
          if (b2 > l_b2_max)
            l_b2_max = b2;
          l_valid++;
        } // END LOOP: for pt scanning bounding box
#pragma omp critical
        {
          if (l_valid > 0) {
            if (l_b0_min < b0_min)
              b0_min = l_b0_min;
            if (l_b0_max > b0_max)
              b0_max = l_b0_max;
            if (l_b1_min < b1_min)
              b1_min = l_b1_min;
            if (l_b1_max > b1_max)
              b1_max = l_b1_max;
            if (l_b2_min < b2_min)
              b2_min = l_b2_min;
            if (l_b2_max > b2_max)
              b2_max = l_b2_max;
            n_valid += l_valid;
          } // END IF: thread observed valid points
        } // END OMP CRITICAL: reduce active bounding box
#pragma omp barrier
      } // END IF: scan active bounding box
#pragma omp single
      {
        if (n_valid == 0) {
          gf_start = NUM_INTERP_GFS;
        } else {
          const int sub_n0 = b0_max - b0_min + 1;
          const int sub_n1 = b1_max - b1_min + 1;
          const int sub_n2 = b2_max - b2_min + 1;
          sub_N0 = sub_n0 + INTERP_ORDER - 1;
          sub_N1 = sub_n1 + INTERP_ORDER - 1;
          sub_N2 = sub_n2 + INTERP_ORDER - 1;
          const size_t sub_ntot = (size_t)sub_N0 * (size_t)sub_N1 * (size_t)sub_N2;
          if (sub_ntot <= (1u << 26) && (uint64_t)n_valid * n3 >= (uint64_t)128u * (uint64_t)sub_ntot) {
            sub_pack_bytes = sub_ntot * 4u * sizeof(double);
            packed = (double *)interp3d_aligned_alloc_64(sub_pack_bytes, &packed_raw);
            if (packed != NULL) {
              use_packed4 = 1;
              ps1 = (ptrdiff_t)sub_N0 * 4;
              ps2 = ps1 * (ptrdiff_t)sub_N1;
              T0 = (sub_n0 >= 4) ? 4 : sub_n0;
              T1 = (sub_n1 >= 4) ? 4 : sub_n1;
              T2 = (sub_n2 >= 4) ? 4 : sub_n2;
              B0 = (sub_n0 + T0 - 1) / T0;
              B1 = (sub_n1 + T1 - 1) / T1;
              B2 = (sub_n2 + T2 - 1) / T2;
              n_bricks = T0 * T1 * T2;
              const int64_t cells_per_brick_64 = (int64_t)B0 * (int64_t)B1 * (int64_t)B2;
              cells_per_brick = (cells_per_brick_64 <= 4096) ? (int)cells_per_brick_64 : 0;
              const int64_t sub_cells = (int64_t)sub_n0 * (int64_t)sub_n1 * (int64_t)sub_n2;

              use_global_tiled = (n_valid >= 65536) && (INTERP_ORDER >= 7) && (cells_per_brick > 0) &&
                                 ((INTERP_ORDER >= 9) || (sub_pack_bytes > (400u << 10)) || ((int64_t)n_valid >= 8 * sub_cells));
              use_perthread_tiled =
                  (!use_global_tiled) && (n_valid >= 65536) && (INTERP_ORDER >= 5) && (sub_pack_bytes > (2u << 20));
              if (use_global_tiled) {
                const int target_chunk = (sub_n0 >= 48) ? 2097152 : 524288;
                GCHUNK = (num_dst_pts < target_chunk) ? num_dst_pts : target_chunk;
                const int nt = interp3d_num_threads();
                t_stride = (n_bricks + 15) & ~15;
                sz_tcnt = ((size_t)nt * (size_t)t_stride * sizeof(int) + 63u) & ~(size_t)63u;
                sz_boff = (((size_t)n_bricks + 1u) * sizeof(int) + 63u) & ~(size_t)63u;
                sz_perm = ((size_t)GCHUNK * sizeof(uint32_t) + 63u) & ~(size_t)63u;
                sz_u16 = ((size_t)GCHUNK * sizeof(uint16_t) + 63u) & ~(size_t)63u;
                const size_t sz_u8 = ((size_t)GCHUNK * sizeof(uint8_t) + 63u) & ~(size_t)63u;
                tile_ws = (char *)interp3d_aligned_alloc_64(sz_tcnt + sz_boff + 2u * sz_perm + 2u * sz_u16 + sz_u8, &tile_ws_raw);
                if (tile_ws == NULL)
                  use_global_tiled = 0;
              } // END IF: allocate global tiling workspace
            } // END IF: packed buffer allocation succeeded
          } // END IF: sub-grid packing amortizes
        } // END ELSE: valid points present
      } // END OMP SINGLE: configure packed-4GF engine

      if (use_packed4) {
        REAL c_stack_p4[6 * INTERP3D_STACK_MAX_ORDER];
        REAL *c_heap_p4 = (INTERP_ORDER > INTERP3D_STACK_MAX_ORDER) ? (REAL *)malloc(sizeof(REAL) * (size_t)(6 * INTERP_ORDER)) : NULL;
        const int alloc_ok_p4 = !(INTERP_ORDER > INTERP3D_STACK_MAX_ORDER && c_heap_p4 == NULL);
        if (!alloc_ok_p4)
          interp3d_set_error_flag(&error_flag, INTERP3D_GENERAL_NULL_PTRS);
        REAL *c0A = alloc_ok_p4 ? (c_heap_p4 ? c_heap_p4 : c_stack_p4) : NULL;
        REAL *c1A = alloc_ok_p4 ? (c0A + INTERP_ORDER) : NULL;
        REAL *c2A = alloc_ok_p4 ? (c1A + INTERP_ORDER) : NULL;
        REAL *c0B = alloc_ok_p4 ? (c2A + INTERP_ORDER) : NULL;
        REAL *c1B = alloc_ok_p4 ? (c0B + INTERP_ORDER) : NULL;
        REAL *c2B = alloc_ok_p4 ? (c1B + INTERP_ORDER) : NULL;

        for (int gfs = 0; gfs + 3 < NUM_INTERP_GFS; gfs += 4) {
          REAL *restrict o0 = dst_data[gfs], *restrict o1 = dst_data[gfs + 1];
          REAL *restrict o2 = dst_data[gfs + 2], *restrict o3 = dst_data[gfs + 3];
          interp3d_pack_4gf_bbox_avx2(b0_min, b1_min, b2_min, sub_N0, sub_N1, sub_N2, s1, s2, src_gf_ptrs[gfs], src_gf_ptrs[gfs + 1],
                                      src_gf_ptrs[gfs + 2], src_gf_ptrs[gfs + 3], packed);

          if (use_global_tiled) {
            // Brick/cell sort (hoisted once when num_dst_pts <= GCHUNK) + balanced contiguous slice evaluation.
            int *t_counts = (int *)tile_ws;
            int *brick_off = (int *)(tile_ws + sz_tcnt);
            uint32_t *perm = (uint32_t *)(tile_ws + sz_tcnt + sz_boff);
            uint32_t *perm2 = (uint32_t *)((char *)perm + sz_perm);
            uint16_t *pt_local_cell = (uint16_t *)((char *)perm2 + sz_perm);
            uint16_t *cell2 = (uint16_t *)((char *)pt_local_cell + sz_u16);
            uint8_t *pt_brick = (uint8_t *)((char *)cell2 + sz_u16);
            // Reuse pt_local_cell and pt_brick after scatter as cell-sorted keys (zero extra workspace).
            uint16_t *sorted_lc = pt_local_cell;
            uint8_t *sorted_br = pt_brick;
            const int can_batch64 = (INTERP_ORDER <= 16);
            const int tid = interp3d_thread_num(), nt = interp3d_num_threads();
            const int need_sort = (gfs == 0) || (num_dst_pts > GCHUNK);

            for (int c_start = 0; c_start < num_dst_pts; ) {
              const int c_len = (num_dst_pts - c_start < GCHUNK) ? (num_dst_pts - c_start) : GCHUNK;
              if (need_sort) {
                int *my_cnt = t_counts + (size_t)tid * (size_t)t_stride;
                memset(my_cnt, 0, (size_t)n_bricks * sizeof(int));
                const int i0 = (int)((int64_t)c_len * tid / nt), i1 = (int)((int64_t)c_len * (tid + 1) / nt);
                for (int i = i0; i < i1; ++i) {
                  const int pt = c_start + i;
                  const int b0 = (int)((dst_x0x1x2[pt][0] - xmin0) * src_invdxx0 + 0.5) - NinterpGHOSTS;
                  const int b1 = (int)((dst_x0x1x2[pt][1] - xmin1) * src_invdxx1 + 0.5) - NinterpGHOSTS;
                  const int b2 = (int)((dst_x0x1x2[pt][2] - xmin2) * src_invdxx2 + 0.5) - NinterpGHOSTS;
                  if (INTERP3D_UNLIKELY((unsigned)b0 > (unsigned)max_b0 || (unsigned)b1 > (unsigned)max_b1 || (unsigned)b2 > (unsigned)max_b2)) {
                    interp3d_set_error_flag(&error_flag, INTERP3D_GENERAL_HORIZON_OUT_OF_BOUNDS);
                    pt_brick[i] = 255u;
                    continue;
                  } // END IF: destination point out of bounds
                  const int sb0 = b0 - b0_min, sb1 = b1 - b1_min, sb2 = b2 - b2_min;
                  const int t0 = sb0 / B0, t1 = sb1 / B1, t2 = sb2 / B2;
                  const int br = t0 + T0 * (t1 + T1 * t2);
                  pt_brick[i] = (uint8_t)br;
                  pt_local_cell[i] = (uint16_t)((sb0 - t0 * B0) + B0 * ((sb1 - t1 * B1) + B1 * (sb2 - t2 * B2)));
                  my_cnt[br]++;
                } // END LOOP: for i histogramming chunk points
#pragma omp barrier
#pragma omp single
                {
                  int sum = 0;
                  for (int br = 0; br < n_bricks; ++br) {
                    brick_off[br] = sum;
                    for (int t = 0; t < nt; ++t) {
                      const int c = t_counts[(size_t)t * (size_t)t_stride + br];
                      t_counts[(size_t)t * (size_t)t_stride + br] = sum;
                      sum += c;
                    } // END LOOP: for t prefix-summing threads
                  } // END LOOP: for br prefix-summing bricks
                  brick_off[n_bricks] = sum;
                  n_vc = sum;
                  if (sum > 0) {
                    const int target_slices = (sum < 524288) ? (nt * 8) : (nt * 4);
                    int sp = (sum + target_slices - 1) / target_slices;
                    sp = ((sp + 5) / 6) * 6;
                    if (sp < 24)
                      sp = 24;
                    slice_pts = sp;
                    n_slices = (sum + sp - 1) / sp;
                  } else {
                    slice_pts = 24;
                    n_slices = 0;
                  } // END ELSE: empty sorted chunk
                } // END OMP SINGLE: build global brick offsets
                for (int i = i0; i < i1; ++i) {
                  const uint8_t br = pt_brick[i];
                  if (INTERP3D_UNLIKELY(br == 255u))
                    continue;
                  const int pos = my_cnt[br]++;
                  perm[pos] = (uint32_t)(c_start + i);
                  cell2[pos] = pt_local_cell[i];
                } // END LOOP: for i scattering brick points
#pragma omp barrier
#pragma omp for schedule(dynamic, 1)
                for (int br = 0; br < n_bricks; ++br) {
                  const int bs = brick_off[br], be = brick_off[br + 1];
                  if (bs == be)
                    continue;
                  int c_cnt[4096];
                  memset(c_cnt, 0, (size_t)cells_per_brick * sizeof(int));
                  for (int k = bs; k < be; ++k)
                    c_cnt[cell2[k]]++;
                  int acc_c = bs;
                  for (int c = 0; c < cells_per_brick; ++c) {
                    const int tmp = c_cnt[c];
                    c_cnt[c] = acc_c;
                    acc_c += tmp;
                  } // END LOOP: for c prefix-summing brick cells
                  for (int k = bs; k < be; ++k) {
                    const uint16_t lc = cell2[k];
                    const int dst = c_cnt[lc]++;
                    perm2[dst] = perm[k];
                    sorted_lc[dst] = lc;
                    sorted_br[dst] = (uint8_t)br;
                  } // END LOOP: for k sorting brick points
                } // END LOOP: for br sorting brick cells
              } // END IF: build cached cell-sorted order

#pragma omp for schedule(dynamic, 1)
              for (int s = 0; s < n_slices; ++s) {
                if (!alloc_ok_p4)
                  continue;
                const int p_lo = s * slice_pts;
                const int p_hi = (p_lo + slice_pts < n_vc) ? (p_lo + slice_pts) : n_vc;
                for (int cur = p_lo; cur < p_hi; ) {
                  const uint8_t br_u8 = sorted_br[cur];
                  const uint16_t lc_u16 = sorted_lc[cur];
                  int end = cur + 1;
                  while (end < p_hi && sorted_lc[end] == lc_u16 && sorted_br[end] == br_u8)
                    ++end;
                  const int br = (int)br_u8, lc = (int)lc_u16;
                  const int br_t2 = br / (T0 * T1), rem_br = br - br_t2 * (T0 * T1);
                  const int l2 = lc / (B0 * B1), rem_l = lc - l2 * (B0 * B1);
                  const int sb0 = (rem_br % T0) * B0 + (rem_l % B0);
                  const int sb1 = (rem_br / T0) * B1 + (rem_l / B0);
                  const int sb2 = br_t2 * B2 + l2;
                  const int b0 = b0_min + sb0, b1 = b1_min + sb1, b2 = b2_min + sb2;
                  const double *restrict p_z = packed + (ptrdiff_t)sb0 * 4 + (ptrdiff_t)sb1 * ps1 + (ptrdiff_t)sb2 * ps2;
                  const REAL x0_b = src_x0[b0], x1_b = src_x1[b1], x2_b = src_x2[b2];
                  int p_idx = cur;

                  if (can_batch64) {
                    for (; p_idx + 5 < end; p_idx += 6) {
                      const uint32_t *pids = &perm2[p_idx];
                      INTERP3D_ALIGN32 double c0_8[16 * 8], c1_8[16 * 8], c2_8[16 * 8];
                      interp3d_weights_4pts_3axes(INTERP_ORDER, inv_denom, dst_x0x1x2, pids, 4, x0_b, x1_b, x2_b, src_invdxx0, src_invdxx1,
                                                  src_invdxx2, c0_8, c1_8, c2_8, 8);
                      interp3d_weights_4pts_3axes(INTERP_ORDER, inv_denom, dst_x0x1x2, pids + 4, 2, x0_b, x1_b, x2_b, src_invdxx0, src_invdxx1,
                                                  src_invdxx2, c0_8 + 4, c1_8 + 4, c2_8 + 4, 8);
                      __m256d r[6];
                      interp3d_eval_batch6_w2(INTERP_ORDER, p_z, ps1, ps2, c0_8, c1_8, c2_8, r);
                      for (int q = 0; q < 6; ++q)
                        interp3d_store_4gf_1pt(r[q], o0, o1, o2, o3, (int)pids[q]);
                    } // END LOOP: for p_idx over 6-point batches
                    if (p_idx + 3 < end) {
                      const uint32_t *pids = &perm2[p_idx];
                      INTERP3D_ALIGN32 double c0_4[16 * 4], c1_4[16 * 4], c2_4[16 * 4];
                      interp3d_weights_4pts_3axes(INTERP_ORDER, inv_denom, dst_x0x1x2, pids, 4, x0_b, x1_b, x2_b, src_invdxx0, src_invdxx1,
                                                  src_invdxx2, c0_4, c1_4, c2_4, 4);
                      __m256d r[4];
                      interp3d_eval_batch4_w2(INTERP_ORDER, p_z, ps1, ps2, c0_4, c1_4, c2_4, r);
                      for (int q = 0; q < 4; ++q)
                        interp3d_store_4gf_1pt(r[q], o0, o1, o2, o3, (int)pids[q]);
                      p_idx += 4;
                    } // END IF: 4-point batch remainder
                  } // END IF: batch6/batch4 microkernels enabled
                  for (; p_idx + 1 < end; p_idx += 2) {
                    const int pA = (int)perm2[p_idx], pB = (int)perm2[p_idx + 1];
                    interp3d_basis_coeffs_3axes_avx2(INTERP_ORDER, inv_denom, (dst_x0x1x2[pA][0] - x0_b) * src_invdxx0,
                                                     (dst_x0x1x2[pA][1] - x1_b) * src_invdxx1, (dst_x0x1x2[pA][2] - x2_b) * src_invdxx2, c0A, c1A, c2A);
                    interp3d_basis_coeffs_3axes_avx2(INTERP_ORDER, inv_denom, (dst_x0x1x2[pB][0] - x0_b) * src_invdxx0,
                                                     (dst_x0x1x2[pB][1] - x1_b) * src_invdxx1, (dst_x0x1x2[pB][2] - x2_b) * src_invdxx2, c0B, c1B, c2B);
                    __m256d rA, rB;
                    interp3d_eval_batch2_w4(INTERP_ORDER, p_z, ps1, ps2, c0A, c1A, c2A, c0B, c1B, c2B, &rA, &rB);
                    interp3d_store_4gf_1pt(rA, o0, o1, o2, o3, pA);
                    interp3d_store_4gf_1pt(rB, o0, o1, o2, o3, pB);
                  } // END LOOP: for p_idx over 2-point batches
                  if (p_idx < end) {
                    const int pA = (int)perm2[p_idx];
                    interp3d_basis_coeffs_3axes_avx2(INTERP_ORDER, inv_denom, (dst_x0x1x2[pA][0] - x0_b) * src_invdxx0,
                                                     (dst_x0x1x2[pA][1] - x1_b) * src_invdxx1, (dst_x0x1x2[pA][2] - x2_b) * src_invdxx2, c0A, c1A, c2A);
                    interp3d_store_4gf_1pt(interp3d_eval_packed4_1pt(INTERP_ORDER, p_z, ps1, ps2, c0A, c1A, c2A), o0, o1, o2, o3, pA);
                  } // END IF: final single point in cell
                  cur = end;
                } // END LOOP: for cur over cell runs
              } // END LOOP: for s over balanced slices
              c_start += c_len;
            } // END LOOP: for c_start over global chunks
          } else if (use_perthread_tiled) {
            // Per-thread private chunked 64-brick spatial sort on the active bounding box.
            const int tid = interp3d_thread_num(), nt = interp3d_num_threads();
            const int p_start = ((int)((int64_t)num_dst_pts * tid / nt)) & ~7;
            const int p_end = (tid + 1 == nt) ? num_dst_pts : (((int)((int64_t)num_dst_pts * (tid + 1) / nt)) & ~7);
            const int TCHUNK = 16384;
            uint16_t local_perm[16384];
            uint8_t local_br[16384];
            if (alloc_ok_p4) {
              for (int cs = p_start; cs < p_end; ) {
                const int clen = (p_end - cs < TCHUNK) ? (p_end - cs) : TCHUNK;
                int cnt[64];
                memset(cnt, 0, sizeof(cnt));
                for (int i = 0; i < clen; ++i) {
                  const int pt = cs + i;
                  const int b0 = (int)((dst_x0x1x2[pt][0] - xmin0) * src_invdxx0 + 0.5) - NinterpGHOSTS;
                  const int b1 = (int)((dst_x0x1x2[pt][1] - xmin1) * src_invdxx1 + 0.5) - NinterpGHOSTS;
                  const int b2 = (int)((dst_x0x1x2[pt][2] - xmin2) * src_invdxx2 + 0.5) - NinterpGHOSTS;
                  if (INTERP3D_UNLIKELY((unsigned)b0 > (unsigned)max_b0 || (unsigned)b1 > (unsigned)max_b1 || (unsigned)b2 > (unsigned)max_b2)) {
                    interp3d_set_error_flag(&error_flag, INTERP3D_GENERAL_HORIZON_OUT_OF_BOUNDS);
                    local_br[i] = 255u;
                    continue;
                  } // END IF: destination point out of bounds
                  const int br = ((b0 - b0_min) / B0) + T0 * (((b1 - b1_min) / B1) + T1 * ((b2 - b2_min) / B2));
                  local_br[i] = (uint8_t)br;
                  cnt[br]++;
                } // END LOOP: for i histogramming local chunk
                int off[64], acc = 0;
                for (int b = 0; b < n_bricks; ++b) {
                  off[b] = acc;
                  acc += cnt[b];
                } // END LOOP: for b prefix-summing local bricks
                for (int i = 0; i < clen; ++i)
                  if (INTERP3D_LIKELY(local_br[i] != 255u))
                    local_perm[off[local_br[i]]++] = (uint16_t)i;
                for (int k = 0; k < acc; ++k) {
                  const int pt = cs + (int)local_perm[k];
                  const int b0 = (int)((dst_x0x1x2[pt][0] - xmin0) * src_invdxx0 + 0.5) - NinterpGHOSTS;
                  const int b1 = (int)((dst_x0x1x2[pt][1] - xmin1) * src_invdxx1 + 0.5) - NinterpGHOSTS;
                  const int b2 = (int)((dst_x0x1x2[pt][2] - xmin2) * src_invdxx2 + 0.5) - NinterpGHOSTS;
                  interp3d_basis_coeffs_3axes_avx2(INTERP_ORDER, inv_denom, (dst_x0x1x2[pt][0] - src_x0[b0]) * src_invdxx0,
                                                   (dst_x0x1x2[pt][1] - src_x1[b1]) * src_invdxx1,
                                                   (dst_x0x1x2[pt][2] - src_x2[b2]) * src_invdxx2, c0A, c1A, c2A);
                  const double *restrict p_z =
                      packed + (ptrdiff_t)(b0 - b0_min) * 4 + (ptrdiff_t)(b1 - b1_min) * ps1 + (ptrdiff_t)(b2 - b2_min) * ps2;
                  interp3d_store_4gf_1pt(interp3d_eval_packed4_1pt(INTERP_ORDER, p_z, ps1, ps2, c0A, c1A, c2A), o0, o1, o2, o3, pt);
                } // END LOOP: for k evaluating brick-sorted points
                cs += clen;
              } // END LOOP: for cs over thread-local chunks
            } // END IF: per-thread weight buffer ready
#pragma omp barrier
          } else {
            // Direct no-sort packed4 path (Order 3 everywhere, L2-resident Orders 5 & 7, and smaller point counts).
            const int n4 = num_dst_pts & ~3;
            const int do_pf3 = (sub_pack_bytes > (512u << 10));
#pragma omp for schedule(static)
            for (int pt_blk = 0; pt_blk < n4; pt_blk += 4) {
              if (!alloc_ok_p4)
                continue;
              int b0_a[4], b1_a[4], b2_a[4], all_ok = 1;
              for (int sub = 0; sub < 4; ++sub) {
                const int pt = pt_blk + sub;
                b0_a[sub] = (int)((dst_x0x1x2[pt][0] - xmin0) * src_invdxx0 + 0.5) - NinterpGHOSTS;
                b1_a[sub] = (int)((dst_x0x1x2[pt][1] - xmin1) * src_invdxx1 + 0.5) - NinterpGHOSTS;
                b2_a[sub] = (int)((dst_x0x1x2[pt][2] - xmin2) * src_invdxx2 + 0.5) - NinterpGHOSTS;
                if ((unsigned)b0_a[sub] > (unsigned)max_b0 || (unsigned)b1_a[sub] > (unsigned)max_b1 || (unsigned)b2_a[sub] > (unsigned)max_b2)
                  all_ok = 0;
              } // END LOOP: for sub checking 4-point block
              if (INTERP3D_LIKELY(all_ok)) {
                const double *ptrs[4];
                for (int sub = 0; sub < 4; ++sub)
                  ptrs[sub] = packed + (ptrdiff_t)(b0_a[sub] - b0_min) * 4 + (ptrdiff_t)(b1_a[sub] - b1_min) * ps1 +
                              (ptrdiff_t)(b2_a[sub] - b2_min) * ps2;
                __m256d res[4];
                if (INTERP_ORDER == 3) {
                  for (int sub = 0; sub < 4; ++sub) {
                    const int pt = pt_blk + sub;
                    res[sub] = interp3d_eval_packed4_order3(ptrs[sub], (do_pf3 && sub < 3) ? ptrs[sub + 1] : NULL, ps1, ps2,
                                                            (dst_x0x1x2[pt][0] - src_x0[b0_a[sub]]) * src_invdxx0,
                                                            (dst_x0x1x2[pt][1] - src_x1[b1_a[sub]]) * src_invdxx1,
                                                            (dst_x0x1x2[pt][2] - src_x2[b2_a[sub]]) * src_invdxx2);
                  } // END LOOP: for sub evaluating order-3 block
                } else {
                  for (int sub = 0; sub < 4; ++sub) {
                    const int pt = pt_blk + sub;
                    interp3d_basis_coeffs_3axes_avx2(INTERP_ORDER, inv_denom, (dst_x0x1x2[pt][0] - src_x0[b0_a[sub]]) * src_invdxx0,
                                                     (dst_x0x1x2[pt][1] - src_x1[b1_a[sub]]) * src_invdxx1,
                                                     (dst_x0x1x2[pt][2] - src_x2[b2_a[sub]]) * src_invdxx2, c0A, c1A, c2A);
                    res[sub] = interp3d_eval_packed4_1pt(INTERP_ORDER, ptrs[sub], ps1, ps2, c0A, c1A, c2A);
                  } // END LOOP: for sub evaluating general-order block
                } // END ELSE: general order direct packed4
                const __m256d t0 = _mm256_unpacklo_pd(res[0], res[1]), t1 = _mm256_unpackhi_pd(res[0], res[1]);
                const __m256d t2 = _mm256_unpacklo_pd(res[2], res[3]), t3 = _mm256_unpackhi_pd(res[2], res[3]);
                _mm256_storeu_pd(o0 + pt_blk, _mm256_permute2f128_pd(t0, t2, 0x20));
                _mm256_storeu_pd(o1 + pt_blk, _mm256_permute2f128_pd(t1, t3, 0x20));
                _mm256_storeu_pd(o2 + pt_blk, _mm256_permute2f128_pd(t0, t2, 0x31));
                _mm256_storeu_pd(o3 + pt_blk, _mm256_permute2f128_pd(t1, t3, 0x31));
              } else {
                for (int sub = 0; sub < 4; ++sub)
                  interp3d_eval_packed4_pt_safe(INTERP_ORDER, NinterpGHOSTS, inv_denom, packed, b0_min, b1_min, b2_min, ps1, ps2, src_x0,
                                                src_x1, src_x2, src_invdxx0, src_invdxx1, src_invdxx2, max_b0, max_b1, max_b2,
                                                dst_x0x1x2[pt_blk + sub], c0A, o0, o1, o2, o3, pt_blk + sub, &error_flag);
              } // END ELSE: per-point OOB-safe fallback
            } // END LOOP: for pt_blk over 4-point blocks
#pragma omp single
            {
              if (alloc_ok_p4) {
                for (int pt = n4; pt < num_dst_pts; ++pt)
                  interp3d_eval_packed4_pt_safe(INTERP_ORDER, NinterpGHOSTS, inv_denom, packed, b0_min, b1_min, b2_min, ps1, ps2, src_x0,
                                                src_x1, src_x2, src_invdxx0, src_invdxx1, src_invdxx2, max_b0, max_b1, max_b2,
                                                dst_x0x1x2[pt], c0A, o0, o1, o2, o3, pt, &error_flag);
              } // END IF: tail scratch buffer ready
            } // END OMP SINGLE: evaluate packed4 tail points
          } // END ELSE: direct no-sort packed4 path
        } // END LOOP: for gfs over 4-GF groups
        free(c_heap_p4);
      } // END IF: packed 4-GF AVX2 path active
    } // END IF: attempt packed 4-GF path
    const int soa_gf_start = (try_packed4 && use_packed4) ? ((NUM_INTERP_GFS / 4) * 4) : gf_start;
#else
    const int soa_gf_start = gf_start;
#endif // defined(__AVX2__) && defined(__FMA__) && !defined(__CUDA_ARCH__)

    if (soa_gf_start < NUM_INTERP_GFS) {
      REAL buf_stack[3 * INTERP3D_STACK_MAX_ORDER];
      REAL *buf_heap = (INTERP_ORDER > INTERP3D_STACK_MAX_ORDER) ? (REAL *)malloc(sizeof(REAL) * (size_t)(3 * INTERP_ORDER)) : NULL;
      const int alloc_ok = !(INTERP_ORDER > INTERP3D_STACK_MAX_ORDER && buf_heap == NULL);
      REAL *coeff_x0 = NULL, *coeff_x1 = NULL, *coeff_x2 = NULL;
      if (alloc_ok) {
        coeff_x0 = buf_heap ? buf_heap : buf_stack;
        coeff_x1 = coeff_x0 + INTERP_ORDER;
        coeff_x2 = coeff_x1 + INTERP_ORDER;
      } else {
        interp3d_set_error_flag(&error_flag, INTERP3D_GENERAL_NULL_PTRS);
      } // END ELSE: SoA weight buffer allocation failed
#pragma omp for schedule(static)
      for (int dst_pt = 0; dst_pt < num_dst_pts; dst_pt++) {
        if (!alloc_ok)
          continue;
        const REAL x0_dst = dst_x0x1x2[dst_pt][0], x1_dst = dst_x0x1x2[dst_pt][1], x2_dst = dst_x0x1x2[dst_pt][2];
        const int b0 = (int)((x0_dst - xmin0) * src_invdxx0 + 0.5) - NinterpGHOSTS;
        const int b1 = (int)((x1_dst - xmin1) * src_invdxx1 + 0.5) - NinterpGHOSTS;
        const int b2 = (int)((x2_dst - xmin2) * src_invdxx2 + 0.5) - NinterpGHOSTS;
        if ((unsigned)b0 > (unsigned)max_b0 || (unsigned)b1 > (unsigned)max_b1 || (unsigned)b2 > (unsigned)max_b2) {
          interp3d_set_error_flag(&error_flag, INTERP3D_GENERAL_HORIZON_OUT_OF_BOUNDS);
          continue;
        } // END IF: destination point out of bounds
        const REAL u0 = (x0_dst - src_x0[b0]) * src_invdxx0, u1 = (x1_dst - src_x1[b1]) * src_invdxx1,
                   u2 = (x2_dst - src_x2[b2]) * src_invdxx2;
#if defined(__AVX2__) && defined(__FMA__) && !defined(__CUDA_ARCH__)
        interp3d_basis_coeffs_3axes_avx2(INTERP_ORDER, inv_denom, u0, u1, u2, coeff_x0, coeff_x1, coeff_x2);
#else
        compute_lagrange_basis_coeffs_uniform_unit(INTERP_ORDER, inv_denom, u0, coeff_x0);
        compute_lagrange_basis_coeffs_uniform_unit(INTERP_ORDER, inv_denom, u1, coeff_x1);
        compute_lagrange_basis_coeffs_uniform_unit(INTERP_ORDER, inv_denom, u2, coeff_x2);
#endif
        const ptrdiff_t base_offset = (ptrdiff_t)b0 + s1 * (ptrdiff_t)b1 + s2 * (ptrdiff_t)b2;

#if defined(__AVX2__) && defined(__FMA__) && !defined(__CUDA_ARCH__)
        if (INTERP_ORDER == 3) {
          for (int g = soa_gf_start; g < NUM_INTERP_GFS; ++g)
            interp3d_contract_soa_order3_1gf(s1, s2, base_offset, src_gf_ptrs[g], coeff_x0, coeff_x1, coeff_x2, &dst_data[g][dst_pt]);
        } else if (INTERP_ORDER >= 5 && INTERP_ORDER <= 16) {
          int g = soa_gf_start;
          for (; g + 1 < NUM_INTERP_GFS; g += 2) {
            if (INTERP_ORDER <= 8)
              interp3d_contract_soa_2v_2gf(INTERP_ORDER, s1, s2, base_offset, src_gf_ptrs[g], src_gf_ptrs[g + 1], coeff_x0, coeff_x1, coeff_x2,
                                           &dst_data[g][dst_pt], &dst_data[g + 1][dst_pt]);
            else if (INTERP_ORDER <= 12)
              interp3d_contract_soa_3v_2gf(INTERP_ORDER, s1, s2, base_offset, src_gf_ptrs[g], src_gf_ptrs[g + 1], coeff_x0, coeff_x1, coeff_x2,
                                           &dst_data[g][dst_pt], &dst_data[g + 1][dst_pt]);
            else
              interp3d_contract_soa_4v_2gf(INTERP_ORDER, s1, s2, base_offset, src_gf_ptrs[g], src_gf_ptrs[g + 1], coeff_x0, coeff_x1, coeff_x2,
                                           &dst_data[g][dst_pt], &dst_data[g + 1][dst_pt]);
          } // END LOOP: for g over 2-GF pairs
          if (g < NUM_INTERP_GFS) {
            if (INTERP_ORDER <= 8)
              interp3d_contract_soa_2v_1gf(INTERP_ORDER, s1, s2, base_offset, src_gf_ptrs[g], coeff_x0, coeff_x1, coeff_x2, &dst_data[g][dst_pt]);
            else if (INTERP_ORDER <= 12)
              interp3d_contract_soa_3v_1gf(INTERP_ORDER, s1, s2, base_offset, src_gf_ptrs[g], coeff_x0, coeff_x1, coeff_x2, &dst_data[g][dst_pt]);
            else
              interp3d_contract_soa_4v_1gf(INTERP_ORDER, s1, s2, base_offset, src_gf_ptrs[g], coeff_x0, coeff_x1, coeff_x2, &dst_data[g][dst_pt]);
          } // END IF: odd trailing gridfunction
        } else
#endif // defined(__AVX2__) && defined(__FMA__) && !defined(__CUDA_ARCH__)
        {
          for (int g = soa_gf_start; g < NUM_INTERP_GFS; g++) {
            REAL sum2 = 0.0;
            const REAL *restrict p_z = src_gf_ptrs[g] + base_offset;
            for (int ix2 = 0; ix2 < INTERP_ORDER; ix2++, p_z += s2) {
              REAL sum1 = 0.0;
              const REAL *restrict r = p_z;
              for (int ix1 = 0; ix1 < INTERP_ORDER; ix1++, r += s1)
                sum1 += coeff_x1[ix1] * sum_lagrange_x0_simd(INTERP_ORDER, r, coeff_x0);
              sum2 += coeff_x2[ix2] * sum1;
            } // END LOOP: for ix2 over x2 stencil
            dst_data[g][dst_pt] = sum2;
          } // END LOOP: for g over SoA GFs
        } // END BLOCK: portable SIMD SoA contraction
      } // END LOOP: for dst_pt over destination points
      free(buf_heap);
    } // END IF: remaining SoA gridfunctions
  } // END OMP PARALLEL: 3D uniform-grid Lagrange interpolation

#if defined(__AVX2__) && defined(__FMA__) && !defined(__CUDA_ARCH__)
  free(tile_ws_raw);
  free(packed_raw);
#endif
  free(inv_denom_heap);
  return error_flag;
"""

    postfunc = r"""
#ifdef STANDALONE

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define NUM_INTERP_GFS 4
#define NUM_RESOLUTIONS 3
#define NUM_DST_PTS 8000000

// Analytic functions.
static inline REAL analytic_function1(REAL x0, REAL x1, REAL x2) { return sin(x0) * cos(x1) * exp(-x2 * x2); }
static inline REAL analytic_function2(REAL x0, REAL x1, REAL x2) { return cos(x0) * sin(x1) * exp(-x2); }
static inline REAL analytic_function3(REAL x0, REAL x1, REAL x2) { return sin(x0 + x1 + x2); }
static inline REAL analytic_function4(REAL x0, REAL x1, REAL x2) { return cos(x1) * sin(x0) + x2 * x2 * x2; }

/**
 * Initializes the 1D coordinate arrays for a 3D uniform source grid.
 *
 * This function calculates the grid spacing (dx) for each dimension and allocates memory for
 * and populates the 1D coordinate arrays. The coordinate arrays include ghost zones.
 *
 * @param n_interp_ghosts The number of ghost zones on each side for interpolation.
 * @param N_x0 The number of interior grid points in the x0-dimension.
 * @param N_x1 The number of interior grid points in the x1-dimension.
 * @param N_x2 The number of interior grid points in the x2-dimension.
 * @param[out] src_x0x1x2 An array of 3 pointers. The function allocates memory for each and fills it with coordinate values.
 * @param[out] src_dxx0 Pointer to store the calculated grid spacing in the x0-dimension.
 * @param[out] src_dxx1 Pointer to store the calculated grid spacing in the x1-dimension.
 * @param[out] src_dxx2 Pointer to store the calculated grid spacing in the x2-dimension.
 * @param src_Nxx_plus_2NGHOSTS0 The total number of points in the x0-dimension, including ghost zones.
 * @param src_Nxx_plus_2NGHOSTS1 The total number of points in the x1-dimension, including ghost zones.
 * @param src_Nxx_plus_2NGHOSTS2 The total number of points in the x2-dimension, including ghost zones.
 * @return 0 on success, -1 on memory allocation failure.
 */
int initialize_coordinates(const int n_interp_ghosts, const int N_x0, const int N_x1, const int N_x2, REAL *src_x0x1x2[3], REAL *src_dxx0,
                           REAL *src_dxx1, REAL *src_dxx2, const int src_Nxx_plus_2NGHOSTS0, const int src_Nxx_plus_2NGHOSTS1,
                           const int src_Nxx_plus_2NGHOSTS2) {
  *src_dxx0 = (2.0 * M_PI) / N_x0;
  *src_dxx1 = (2.0 * M_PI) / N_x1;
  *src_dxx2 = (2.0) / N_x2;
  src_x0x1x2[0] = (REAL *)malloc(sizeof(REAL) * src_Nxx_plus_2NGHOSTS0);
  src_x0x1x2[1] = (REAL *)malloc(sizeof(REAL) * src_Nxx_plus_2NGHOSTS1);
  src_x0x1x2[2] = (REAL *)malloc(sizeof(REAL) * src_Nxx_plus_2NGHOSTS2);
  if (!src_x0x1x2[0] || !src_x0x1x2[1] || !src_x0x1x2[2]) {
    free(src_x0x1x2[0]);
    free(src_x0x1x2[1]);
    free(src_x0x1x2[2]);
    src_x0x1x2[0] = src_x0x1x2[1] = src_x0x1x2[2] = NULL;
    return -1;
  } // END IF: coordinate-array allocation failed
  for (int i = 0; i < src_Nxx_plus_2NGHOSTS0; i++)
    src_x0x1x2[0][i] = (i - n_interp_ghosts) * (*src_dxx0);
  // END LOOP: for i over x0 coordinates
  for (int i = 0; i < src_Nxx_plus_2NGHOSTS1; i++)
    src_x0x1x2[1][i] = (i - n_interp_ghosts) * (*src_dxx1);
  // END LOOP: for i over x1 coordinates
  for (int i = 0; i < src_Nxx_plus_2NGHOSTS2; i++)
    src_x0x1x2[2][i] = -1.0 + (i - n_interp_ghosts) * (*src_dxx2);
  // END LOOP: for i over x2 coordinates
  return 0;
} // END FUNCTION: initialize_coordinates

/**
 * Populates a 3D source grid function with values from a given analytic function.
 *
 * This function iterates through all points of a 3D grid (including ghost zones)
 * and computes the value of the grid function at each point using the provided
 * analytic function pointer.
 *
 * @param src_Nxx_plus_2NGHOSTS0 The total number of points in the x0-dimension.
 * @param src_Nxx_plus_2NGHOSTS1 The total number of points in the x1-dimension.
 * @param src_Nxx_plus_2NGHOSTS2 The total number of points in the x2-dimension.
 * @param src_x0x1x2 The pre-initialized 1D coordinate arrays for each dimension.
 * @param[out] src_gf The 3D source grid function data array to be populated.
 * @param func A function pointer to the analytic function used to compute the values.
 */
void initialize_src_gf(const int src_Nxx_plus_2NGHOSTS0, const int src_Nxx_plus_2NGHOSTS1, const int src_Nxx_plus_2NGHOSTS2, REAL *src_x0x1x2[3],
                       REAL *src_gf, REAL (*func)(REAL, REAL, REAL)) {
  for (int i2 = 0; i2 < src_Nxx_plus_2NGHOSTS2; i2++) {
    for (int i1 = 0; i1 < src_Nxx_plus_2NGHOSTS1; i1++) {
      for (int i0 = 0; i0 < src_Nxx_plus_2NGHOSTS0; i0++) {
        const int idx = i0 + src_Nxx_plus_2NGHOSTS0 * (i1 + src_Nxx_plus_2NGHOSTS1 * i2);
        src_gf[idx] = func(src_x0x1x2[0][i0], src_x0x1x2[1][i1], src_x0x1x2[2][i2]);
      } // END LOOP: for i0 over x0 source-grid points
    } // END LOOP: for i1 over x1 source-grid points
  } // END LOOP: for i2 over x2 source-grid points
} // END FUNCTION: initialize_src_gf

/**
 * Main driver for testing 3D Lagrange interpolation.
 *
 * This program tests a 3D Lagrange interpolation routine by performing the following steps:
 * 1. Sets up source grids at multiple resolutions.
 * 2. Populates the source grids with data from known analytic functions.
 * 3. Generates a set of random destination points within the source grid domain.
 * 4. Calculates the exact function values at these destination points.
 * 5. Calls the interpolation routine to compute interpolated values at the destination points.
 * 6. Measures the L2 norm of the error between the interpolated and exact values.
 * 7. Calculates and prints the observed order of convergence to verify the accuracy of the interpolator.
 * 8. Prints performance benchmarks.
 *
 * @return EXIT_SUCCESS on successful completion, EXIT_FAILURE otherwise.
 */
int main() {
  int return_code = EXIT_SUCCESS;
  REAL(*dst_pts)[3] = NULL;
  REAL *f_exact[NUM_INTERP_GFS] = {NULL};
  REAL *src_x0x1x2[3] = {NULL, NULL, NULL};
  REAL *src_gf[NUM_INTERP_GFS] = {NULL};
  REAL *dst_data[NUM_INTERP_GFS] = {NULL};

  const int n_interp_ghosts = 3;
  const int INTERP_ORDER = 2 * n_interp_ghosts + 1;

  int N_x0_arr[NUM_RESOLUTIONS] = {16, 32, 64};
  int N_x1_arr[NUM_RESOLUTIONS] = {16, 32, 64};
  int N_x2_arr[NUM_RESOLUTIONS] = {16, 32, 64};
  REAL h_arr[NUM_RESOLUTIONS];
  REAL error_L2_norm[NUM_INTERP_GFS][NUM_RESOLUTIONS];

  dst_pts = (REAL(*)[3])malloc(sizeof(REAL) * NUM_DST_PTS * 3);
  if (!dst_pts) {
    fprintf(stderr, "malloc failed for dst_pts.\n");
    return_code = EXIT_FAILURE;
    goto cleanup;
  } // END IF: destination-point allocation failed

  for (int gf = 0; gf < NUM_INTERP_GFS; gf++) {
    f_exact[gf] = (REAL *)malloc(sizeof(REAL) * NUM_DST_PTS);
    if (!f_exact[gf]) {
      fprintf(stderr, "malloc failed for f_exact.\n");
      return_code = EXIT_FAILURE;
      goto cleanup;
    } // END IF: exact-value allocation failed
  } // END LOOP: for gf over exact function value arrays

  for (int res = 0; res < NUM_RESOLUTIONS; res++) {
    // --- Main Loop Over Resolutions ---
    int N_x0 = N_x0_arr[res];
    int N_x1 = N_x1_arr[res];
    int N_x2 = N_x2_arr[res];
    h_arr[res] = (N_x0 > 0) ? ((REAL)(2.0 * M_PI) / N_x0) : 0.0;
    int src_Nxx_plus_2NGHOSTS0 = N_x0 + 2 * n_interp_ghosts;
    int src_Nxx_plus_2NGHOSTS1 = N_x1 + 2 * n_interp_ghosts;
    int src_Nxx_plus_2NGHOSTS2 = N_x2 + 2 * n_interp_ghosts;
    REAL src_dxx0_val, src_dxx1_val, src_dxx2_val;
    if (initialize_coordinates(n_interp_ghosts, N_x0, N_x1, N_x2, src_x0x1x2, &src_dxx0_val, &src_dxx1_val, &src_dxx2_val, src_Nxx_plus_2NGHOSTS0,
                               src_Nxx_plus_2NGHOSTS1, src_Nxx_plus_2NGHOSTS2) != 0) {
      fprintf(stderr, "malloc failed for coordinates.\n");
      return_code = EXIT_FAILURE;
      goto cleanup;
    } // END IF: source-coordinate initialization failed
    REAL x0_min_safe = src_x0x1x2[0][n_interp_ghosts] + 1e-6;
    REAL x0_max_safe = src_x0x1x2[0][src_Nxx_plus_2NGHOSTS0 - n_interp_ghosts - 1] - 1e-6;
    REAL x1_min_safe = src_x0x1x2[1][n_interp_ghosts] + 1e-6;
    REAL x1_max_safe = src_x0x1x2[1][src_Nxx_plus_2NGHOSTS1 - n_interp_ghosts - 1] - 1e-6;
    REAL x2_min_safe = src_x0x1x2[2][n_interp_ghosts] + 1e-6;
    REAL x2_max_safe = src_x0x1x2[2][src_Nxx_plus_2NGHOSTS2 - n_interp_ghosts - 1] - 1e-6;
    srand(42 + res);
    for (int i = 0; i < NUM_DST_PTS; i++) {
      dst_pts[i][0] = x0_min_safe + ((REAL)rand() / RAND_MAX) * (x0_max_safe - x0_min_safe);
      dst_pts[i][1] = x1_min_safe + ((REAL)rand() / RAND_MAX) * (x1_max_safe - x1_min_safe);
      dst_pts[i][2] = x2_min_safe + ((REAL)rand() / RAND_MAX) * (x2_max_safe - x2_min_safe);
      f_exact[0][i] = analytic_function1(dst_pts[i][0], dst_pts[i][1], dst_pts[i][2]);
      f_exact[1][i] = analytic_function2(dst_pts[i][0], dst_pts[i][1], dst_pts[i][2]);
      f_exact[2][i] = analytic_function3(dst_pts[i][0], dst_pts[i][1], dst_pts[i][2]);
      f_exact[3][i] = analytic_function4(dst_pts[i][0], dst_pts[i][1], dst_pts[i][2]);
    } // END LOOP: for dst_pt over destination points and exact values
    for (int gf = 0; gf < NUM_INTERP_GFS; gf++) {
      const size_t size = (size_t)src_Nxx_plus_2NGHOSTS0 * src_Nxx_plus_2NGHOSTS1 * src_Nxx_plus_2NGHOSTS2;
      src_gf[gf] = (REAL *)malloc(sizeof(REAL) * size);
      if (!src_gf[gf]) {
        fprintf(stderr, "malloc failed for src_gf.\n");
        return_code = EXIT_FAILURE;
        goto cleanup;
      } // END IF: source-gridfunction allocation failed
    } // END LOOP: for gf over source grid functions
    initialize_src_gf(src_Nxx_plus_2NGHOSTS0, src_Nxx_plus_2NGHOSTS1, src_Nxx_plus_2NGHOSTS2, src_x0x1x2, src_gf[0], analytic_function1);
    initialize_src_gf(src_Nxx_plus_2NGHOSTS0, src_Nxx_plus_2NGHOSTS1, src_Nxx_plus_2NGHOSTS2, src_x0x1x2, src_gf[1], analytic_function2);
    initialize_src_gf(src_Nxx_plus_2NGHOSTS0, src_Nxx_plus_2NGHOSTS1, src_Nxx_plus_2NGHOSTS2, src_x0x1x2, src_gf[2], analytic_function3);
    initialize_src_gf(src_Nxx_plus_2NGHOSTS0, src_Nxx_plus_2NGHOSTS1, src_Nxx_plus_2NGHOSTS2, src_x0x1x2, src_gf[3], analytic_function4);
    const REAL *restrict src_gf_ptrs[NUM_INTERP_GFS] = {src_gf[0], src_gf[1], src_gf[2], src_gf[3]};
    for (int gf = 0; gf < NUM_INTERP_GFS; gf++) {
      dst_data[gf] = (REAL *)malloc(sizeof(REAL) * NUM_DST_PTS);
      if (!dst_data[gf]) {
        fprintf(stderr, "malloc failed for dst_data.\n");
        return_code = EXIT_FAILURE;
        goto cleanup;
      } // END IF: destination-data allocation failed
    } // END LOOP: for gf over destination data arrays
#ifdef _OPENMP
    double start_time = omp_get_wtime();
#endif
    int error_code = interpolation_3d_general__uniform_src_grid(n_interp_ghosts, src_dxx0_val, src_dxx1_val, src_dxx2_val, src_Nxx_plus_2NGHOSTS0,
                                                                src_Nxx_plus_2NGHOSTS1, src_Nxx_plus_2NGHOSTS2, NUM_INTERP_GFS, src_x0x1x2,
                                                                src_gf_ptrs, NUM_DST_PTS, dst_pts, dst_data);
#ifdef _OPENMP
    double elapsed_time = omp_get_wtime() - start_time;
#endif
    printf("\n--- Benchmarking for Resolution %d (%dx%dx%d) ---\n", res, N_x0, N_x1, N_x2);
#ifdef _OPENMP
    printf("Interpolated %d points in %.4f seconds.\n", NUM_DST_PTS, elapsed_time);
    printf("Performance: %.4f million points per second.\n", (double)NUM_DST_PTS / elapsed_time / 1e6);
#endif
    printf("--------------------------------------------------\n");
    if (error_code != INTERP_SUCCESS) {
      fprintf(stderr, "Interpolation error code: %d\n", error_code);
      return_code = error_code;
      goto cleanup;
    } // END IF: interpolation routine returned error
    for (int gf = 0; gf < NUM_INTERP_GFS; gf++) {
      REAL error_sum = 0.0;
      for (int i = 0; i < NUM_DST_PTS; i++) {
        REAL error = dst_data[gf][i] - f_exact[gf][i];
        error_sum += error * error;
      } // END LOOP: for dst_pt over squared error sum
      error_L2_norm[gf][res] = sqrt(error_sum / NUM_DST_PTS);
      printf("Resolution %d: N_x0=%d, h=%.5e, GF %d, L2 error=%.5e\n", res, N_x0, h_arr[res], gf + 1, error_L2_norm[gf][res]);
    } // END LOOP: for gf over L2 error norm
    for (int gf = 0; gf < NUM_INTERP_GFS; gf++) {
      free(src_gf[gf]);
      src_gf[gf] = NULL;
      free(dst_data[gf]);
      dst_data[gf] = NULL;
    } // END LOOP: for gf over data for current resolution
    for (int dim = 0; dim < 3; dim++) {
      free(src_x0x1x2[dim]);
      src_x0x1x2[dim] = NULL;
    } // END LOOP: for dim over coordinate arrays for current resolution
  } // END LOOP: for res over resolutions

  printf("\n--- Convergence Results ---\n");
  for (int gf = 0; gf < NUM_INTERP_GFS; gf++) {
    for (int res = 1; res < NUM_RESOLUTIONS; res++) {
      REAL observed_order = log(error_L2_norm[gf][res - 1] / error_L2_norm[gf][res]) / log(h_arr[res - 1] / h_arr[res]);
      printf("Observed order of convergence for GF %d between res %d and %d: %.2f\n", gf + 1, res - 1, res, observed_order);
    } // END LOOP: for res over observed convergence order
    printf("Expected order of convergence for GF %d: %d\n", gf + 1, INTERP_ORDER);
  } // END LOOP: for gf over convergence results

cleanup:
  if (return_code == EXIT_FAILURE)
    printf("\nAn error occurred. Cleaning up...\n");
  else
    printf("\nProgram finished successfully. Cleaning up...\n");
  // END IF: print final status message
  for (int gf = 0; gf < NUM_INTERP_GFS; gf++) {
    free(src_gf[gf]);
    free(dst_data[gf]);
  } // END LOOP: for gf over src_gf and dst_data cleanup
  for (int dim = 0; dim < 3; dim++) {
    free(src_x0x1x2[dim]);
  } // END LOOP: for dim over src_x0x1x2 cleanup
  for (int gf = 0; gf < NUM_INTERP_GFS; gf++) {
    free(f_exact[gf]);
  } // END LOOP: for gf over f_exact cleanup
  free(dst_pts);
  return return_code;

} // END FUNCTION: main

#endif // STANDALONE
"""

    cfc.register_CFunction(
        subdirectory="",
        includes=includes,
        prefunc=prefunc,
        desc=desc,
        cfunc_type=cfunc_type,
        name=name,
        params=params,
        include_CodeParameters_h=False,
        body=body,
        postfunc=postfunc,
    )
    return pcg.NRPyEnv()
