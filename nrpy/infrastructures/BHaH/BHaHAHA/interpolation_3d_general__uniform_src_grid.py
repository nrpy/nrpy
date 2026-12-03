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


def _emit_packed4_acc_kernel(order: int) -> str:
    """
    Emit a compile-time-order single-point packed-4GF AVX2+FMA contraction kernel.

    :param order: Compile-time Lagrange interpolation order (e.g., 5 or 7).
    :return: C source code for ``interp3d_eval_packed4_acc_<order>``.
    """
    odd_tail = (
        f"  s0 = _mm256_fmadd_pd(acc[{order - 1}], _mm256_set1_pd(c0[{order - 1}]), s0);\n"
        if (order & 1)
        else ""
    )
    return f"""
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


def _emit_soa_contract_kernels(nvec: int) -> str:
    """
    Emit direct-SoA separable AVX2+FMA 1-GF and 2-GF contraction kernels for orders covered by ``nvec`` 4-wide vectors.

    :param nvec: Number of 4-wide AVX2 vectors along x0 (2 for orders 5..8, 3 for 9..12, 4 for 13..16).
    :return: C source code for ``interp3d_contract_soa_<nvec>v_1gf`` and ``interp3d_contract_soa_<nvec>v_2gf``.
    """
    last_v = nvec - 1
    return f"""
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
#if defined(__AVX2__) && defined(__FMA__) && !defined(__CUDA_ARCH__)
#include <immintrin.h>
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

#ifdef _OPENMP
static inline int interp3d_max_threads(void) { return omp_get_max_threads(); }
static inline int interp3d_thread_num(void) { return omp_get_thread_num(); }
static inline int interp3d_num_threads(void) { return omp_get_num_threads(); }
#else
static inline int interp3d_max_threads(void) { return 1; }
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

static inline void interp3d_store_4x4_transpose(__m256d r0, __m256d r1, __m256d r2, __m256d r3, REAL *restrict o0, REAL *restrict o1,
                                                REAL *restrict o2, REAL *restrict o3) {
  const __m256d t0 = _mm256_unpacklo_pd(r0, r1), t1 = _mm256_unpackhi_pd(r0, r1);
  const __m256d t2 = _mm256_unpacklo_pd(r2, r3), t3 = _mm256_unpackhi_pd(r2, r3);
  _mm256_storeu_pd(o0, _mm256_permute2f128_pd(t0, t2, 0x20));
  _mm256_storeu_pd(o1, _mm256_permute2f128_pd(t1, t3, 0x20));
  _mm256_storeu_pd(o2, _mm256_permute2f128_pd(t0, t2, 0x31));
  _mm256_storeu_pd(o3, _mm256_permute2f128_pd(t1, t3, 0x31));
} // END FUNCTION: interp3d_store_4x4_transpose

// Compute arbitrary-order normalized uniform-grid Lagrange weights for all 3 axes simultaneously using AVX2.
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

// Compute 1D normalized uniform-grid Lagrange weights for 4 points simultaneously using AVX2, stored with strided layout.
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

// AVX2 4x4 transpose pack of 4 SoA gridfunctions into 64-byte-aligned AoS P[i2][i1][i0][4].
static void interp3d_pack_4gf_avx2(const size_t ntot, const REAL *restrict g0, const REAL *restrict g1, const REAL *restrict g2,
                                   const REAL *restrict g3, double *restrict packed) {
  const size_t n4 = ntot & ~(size_t)3u;
#pragma omp parallel for schedule(static)
  for (ptrdiff_t i = 0; i < (ptrdiff_t)n4; i += 4) {
    const __m256d r0 = _mm256_loadu_pd(g0 + i), r1 = _mm256_loadu_pd(g1 + i);
    const __m256d r2 = _mm256_loadu_pd(g2 + i), r3 = _mm256_loadu_pd(g3 + i);
    const __m256d t0 = _mm256_unpacklo_pd(r0, r1), t1 = _mm256_unpackhi_pd(r0, r1);
    const __m256d t2 = _mm256_unpacklo_pd(r2, r3), t3 = _mm256_unpackhi_pd(r2, r3);
    double *restrict d = packed + (size_t)i * 4u;
    _mm256_store_pd(d + 0, _mm256_permute2f128_pd(t0, t2, 0x20));
    _mm256_store_pd(d + 4, _mm256_permute2f128_pd(t1, t3, 0x20));
    _mm256_store_pd(d + 8, _mm256_permute2f128_pd(t0, t2, 0x31));
    _mm256_store_pd(d + 12, _mm256_permute2f128_pd(t1, t3, 0x31));
  } // END LOOP: for i packing 4-point blocks
  for (size_t i = n4; i < ntot; ++i) {
    double *restrict d = packed + i * 4u;
    d[0] = g0[i];
    d[1] = g1[i];
    d[2] = g2[i];
    d[3] = g3[i];
  } // END LOOP: for i packing tail points
} // END FUNCTION: interp3d_pack_4gf_avx2

// Register-only 3rd-order separable AVX2+FMA contraction on packed 4-GF grid.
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
    prefunc += _emit_packed4_acc_kernel(5)
    prefunc += _emit_packed4_acc_kernel(7)

    prefunc += r"""
// Zero-spill blocked-8 single-point packed4 kernel for all other orders.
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

// Single-point out-of-bounds-safe packed4 helper (shared by OOB fallback and scalar tail).
static INTERP3D_NOINLINE void interp3d_eval_packed4_pt_safe(
    const int N, const int Ng, const REAL *restrict inv_denom, const double *restrict packed, const ptrdiff_t ps1, const ptrdiff_t ps2,
    const REAL *restrict sx0, const REAL *restrict sx1, const REAL *restrict sx2, const REAL inv0, const REAL inv1, const REAL inv2,
    const int max_b0, const int max_b1, const int max_b2, const REAL dst_pt[3], REAL *restrict o0, REAL *restrict o1, REAL *restrict o2,
    REAL *restrict o3, const int pt, int *error_flag) {
  const int b0 = (int)((dst_pt[0] - sx0[0]) * inv0 + 0.5) - Ng;
  const int b1 = (int)((dst_pt[1] - sx1[0]) * inv1 + 0.5) - Ng;
  const int b2 = (int)((dst_pt[2] - sx2[0]) * inv2 + 0.5) - Ng;
  if ((unsigned)b0 > (unsigned)max_b0 || (unsigned)b1 > (unsigned)max_b1 || (unsigned)b2 > (unsigned)max_b2) {
    interp3d_set_error_flag(error_flag, INTERP3D_GENERAL_HORIZON_OUT_OF_BOUNDS);
    return;
  } // END IF: destination point out of bounds
  const double *restrict p_z = packed + (ptrdiff_t)b0 * 4 + (ptrdiff_t)b1 * ps1 + (ptrdiff_t)b2 * ps2;
  const REAL u0 = (dst_pt[0] - sx0[b0]) * inv0, u1 = (dst_pt[1] - sx1[b1]) * inv1, u2 = (dst_pt[2] - sx2[b2]) * inv2;
  if (N == 3) {
    interp3d_store_4gf_1pt(interp3d_eval_packed4_order3(p_z, NULL, ps1, ps2, u0, u1, u2), o0, o1, o2, o3, pt);
  } else {
    REAL c_stack[3 * INTERP3D_STACK_MAX_ORDER];
    REAL *c_heap = (N > INTERP3D_STACK_MAX_ORDER) ? (REAL *)malloc(sizeof(REAL) * (size_t)(3 * N)) : NULL;
    if (N > INTERP3D_STACK_MAX_ORDER && c_heap == NULL) {
      interp3d_set_error_flag(error_flag, INTERP3D_GENERAL_NULL_PTRS);
      return;
    } // END IF: weight buffer allocation failed
    REAL *c0 = c_heap ? c_heap : c_stack;
    REAL *c1 = c0 + N, *c2 = c1 + N;
    interp3d_basis_coeffs_3axes_avx2(N, inv_denom, u0, u1, u2, c0, c1, c2);
    interp3d_store_4gf_1pt(interp3d_eval_packed4_1pt(N, p_z, ps1, ps2, c0, c1, c2), o0, o1, o2, o3, pt);
    free(c_heap);
  } // END ELSE: general order packed4 evaluation
} // END FUNCTION: interp3d_eval_packed4_pt_safe

// Compute 3-axis weights for up to 4 points sharing a cell base (non-inlined to keep brick loop compact).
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

// 6-point same-cell 2-wide zero-spill AVX2+FMA microkernel (12 acc + 2 data + 1 weight = 15 YMM regs, 1.50 FLOP/byte).
// Input weights use stride-8; internal w uses compact stride-6 (<=10.8 KiB at N=15) to stay L1D-resident. Requires N <= 16.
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

// 4-point same-cell 2-wide zero-spill AVX2+FMA microkernel (8 acc + 2 data + 1 weight = 11 YMM regs, 1.00 FLOP/byte). Requires N <= 16.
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

// 2-point same-cell 4-wide zero-spill AVX2+FMA microkernel for arbitrary N.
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

// Direct-SoA exact 3-element contraction for order 3 (never reads past stencil element 2).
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
        prefunc += _emit_soa_contract_kernels(nvec)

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
  int gf_start = 0;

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

#if defined(__AVX2__) && defined(__FMA__) && !defined(__CUDA_ARCH__)
  // Fast AoS-4GF packed path when >=4 GFs and work amortizes packing the source grid.
  const size_t ntot = (size_t)src_Nxx_plus_2NGHOSTS0 * (size_t)src_Nxx_plus_2NGHOSTS1 * (size_t)src_Nxx_plus_2NGHOSTS2;
  const uint64_t n3 = (uint64_t)INTERP_ORDER * (uint64_t)INTERP_ORDER * (uint64_t)INTERP_ORDER;
  if (NUM_INTERP_GFS >= 4 && ntot <= (1u << 26) && (uint64_t)num_dst_pts * n3 >= (uint64_t)128u * (uint64_t)ntot) {
    const size_t pack_bytes = ntot * 4u * sizeof(double);
    void *packed_raw = NULL;
    double *packed = (double *)interp3d_aligned_alloc_64(pack_bytes, &packed_raw);
    if (packed != NULL) {
      const ptrdiff_t ps1 = (ptrdiff_t)src_Nxx_plus_2NGHOSTS0 * 4;
      const ptrdiff_t ps2 = ps1 * (ptrdiff_t)src_Nxx_plus_2NGHOSTS1;

      const int n0_cells = max_b0 + 1, n1_cells = max_b1 + 1, n2_cells = max_b2 + 1;
      const int T0 = (n0_cells >= 4) ? 4 : n0_cells;
      const int T1 = (n1_cells >= 4) ? 4 : n1_cells;
      const int T2 = (n2_cells >= 4) ? 4 : n2_cells;
      const int B0 = (n0_cells + T0 - 1) / T0, B1 = (n1_cells + T1 - 1) / T1, B2 = (n2_cells + T2 - 1) / T2;
      const int n_bricks = T0 * T1 * T2;
      const int64_t cells_per_brick_64 = (int64_t)B0 * (int64_t)B1 * (int64_t)B2;

      const int use_global_tiled = (num_dst_pts >= 65536) && (INTERP_ORDER >= 7) && (cells_per_brick_64 <= 4096) &&
                                   ((INTERP_ORDER >= 9) || (pack_bytes > (400u << 10)));
      const int use_perthread_tiled =
          (!use_global_tiled) && (num_dst_pts >= 65536) && (INTERP_ORDER >= 5) && (pack_bytes > (2u << 20)) && (n_bricks <= 64);

      void *tile_ws_raw = NULL;
      char *tile_ws = NULL;
      int GCHUNK = 0;
      size_t sz_tcnt = 0, sz_boff = 0, sz_perm = 0, sz_u16 = 0;
      if (use_global_tiled) {
        const int target_chunk = (n0_cells >= 48) ? 2097152 : 524288;
        GCHUNK = (num_dst_pts < target_chunk) ? num_dst_pts : target_chunk;
        sz_tcnt = ((size_t)interp3d_max_threads() * (size_t)n_bricks * sizeof(int) + 63u) & ~(size_t)63u;
        sz_boff = (((size_t)n_bricks + 1u) * sizeof(int) + 63u) & ~(size_t)63u;
        sz_perm = ((size_t)GCHUNK * sizeof(uint32_t) + 63u) & ~(size_t)63u;
        sz_u16 = ((size_t)GCHUNK * sizeof(uint16_t) + 63u) & ~(size_t)63u;
        const size_t sz_u8 = ((size_t)GCHUNK * sizeof(uint8_t) + 63u) & ~(size_t)63u;
        tile_ws = (char *)interp3d_aligned_alloc_64(sz_tcnt + sz_boff + 2u * sz_perm + 2u * sz_u16 + sz_u8, &tile_ws_raw);
      } // END IF: allocate global tiling workspace

      for (; gf_start + 3 < NUM_INTERP_GFS; gf_start += 4) {
        REAL *restrict o0 = dst_data[gf_start], *restrict o1 = dst_data[gf_start + 1];
        REAL *restrict o2 = dst_data[gf_start + 2], *restrict o3 = dst_data[gf_start + 3];
        interp3d_pack_4gf_avx2(ntot, src_gf_ptrs[gf_start], src_gf_ptrs[gf_start + 1], src_gf_ptrs[gf_start + 2],
                               src_gf_ptrs[gf_start + 3], packed);

        if (use_global_tiled && tile_ws != NULL) {
          // 64-brick global spatial tiling + per-brick L1D cell sort + same-cell batch6/batch4/batch2 + L1D-hot 1pt.
          int *t_counts = (int *)tile_ws;
          int *brick_off = (int *)(tile_ws + sz_tcnt);
          uint32_t *perm = (uint32_t *)(tile_ws + sz_tcnt + sz_boff);
          uint32_t *perm2 = (uint32_t *)((char *)perm + sz_perm);
          uint16_t *pt_local_cell = (uint16_t *)((char *)perm2 + sz_perm);
          uint16_t *cell2 = (uint16_t *)((char *)pt_local_cell + sz_u16);
          uint8_t *pt_brick = (uint8_t *)((char *)cell2 + sz_u16);
          const int cells_per_brick = (int)cells_per_brick_64;
          const int can_batch64 = (INTERP_ORDER <= 16);

          for (int c_start = 0; c_start < num_dst_pts; ) {
            const int c_len = (num_dst_pts - c_start < GCHUNK) ? (num_dst_pts - c_start) : GCHUNK;
#pragma omp parallel
            {
              const int tid = interp3d_thread_num(), nt = interp3d_num_threads();
              int *my_cnt = t_counts + (size_t)tid * (size_t)n_bricks;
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
                const int t0 = b0 / B0, t1 = b1 / B1, t2 = b2 / B2;
                const int br = t0 + T0 * (t1 + T1 * t2);
                pt_brick[i] = (uint8_t)br;
                pt_local_cell[i] = (uint16_t)((b0 - t0 * B0) + B0 * ((b1 - t1 * B1) + B1 * (b2 - t2 * B2)));
                my_cnt[br]++;
              } // END LOOP: for i histogramming chunk points
#pragma omp barrier
#pragma omp single
              {
                int sum = 0;
                for (int br = 0; br < n_bricks; ++br) {
                  brick_off[br] = sum;
                  for (int t = 0; t < nt; ++t) {
                    const int c = t_counts[(size_t)t * (size_t)n_bricks + br];
                    t_counts[(size_t)t * (size_t)n_bricks + br] = sum;
                    sum += c;
                  } // END LOOP: for t prefix-summing threads
                } // END LOOP: for br prefix-summing bricks
                brick_off[n_bricks] = sum;
              } // END OMP SINGLE: build global brick offsets
              for (int i = i0; i < i1; ++i) {
                const uint8_t br = pt_brick[i];
                if (INTERP3D_UNLIKELY(br == 255u))
                  continue;
                const int pos = my_cnt[br]++;
                perm[pos] = (uint32_t)(c_start + i);
                cell2[pos] = pt_local_cell[i];
              } // END LOOP: for i scattering brick points
            } // END OMP PARALLEL: global brick bin sort

#pragma omp parallel for schedule(dynamic, 1)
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
              for (int k = bs; k < be; ++k)
                perm2[c_cnt[cell2[k]]++] = perm[k];

              REAL c_stack[6 * INTERP3D_STACK_MAX_ORDER];
              REAL *c_heap = (INTERP_ORDER > INTERP3D_STACK_MAX_ORDER) ? (REAL *)malloc(sizeof(REAL) * (size_t)(6 * INTERP_ORDER)) : NULL;
              if (INTERP_ORDER > INTERP3D_STACK_MAX_ORDER && c_heap == NULL) {
                interp3d_set_error_flag(&error_flag, INTERP3D_GENERAL_NULL_PTRS);
                continue;
              } // END IF: brick weight buffer allocation failed
              REAL *c0A = c_heap ? c_heap : c_stack;
              REAL *c1A = c0A + INTERP_ORDER, *c2A = c1A + INTERP_ORDER;
              REAL *c0B = c2A + INTERP_ORDER, *c1B = c0B + INTERP_ORDER, *c2B = c1B + INTERP_ORDER;

              const int br_t2 = br / (T0 * T1), rem_br = br - br_t2 * (T0 * T1);
              const int base_b0 = (rem_br % T0) * B0, base_b1 = (rem_br / T0) * B1, base_b2 = br_t2 * B2;
              int cur = bs;
              for (int lc = 0; lc < cells_per_brick; ++lc) {
                const int end = c_cnt[lc];
                if (end == cur)
                  continue;
                const int l2 = lc / (B0 * B1), rem_l = lc - l2 * (B0 * B1);
                const int b0 = base_b0 + (rem_l % B0), b1 = base_b1 + (rem_l / B0), b2 = base_b2 + l2;
                const double *restrict p_z = packed + (ptrdiff_t)b0 * 4 + (ptrdiff_t)b1 * ps1 + (ptrdiff_t)b2 * ps2;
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
              } // END LOOP: for lc over brick cells
              free(c_heap);
            } // END LOOP: for br over spatial bricks
            c_start += c_len;
          } // END LOOP: for c_start over global chunks
        } else if (use_perthread_tiled) {
          // Per-thread private chunked 64-brick spatial sort: zero cross-thread barriers, zero false sharing on dst_data.
#pragma omp parallel
          {
            const int tid = interp3d_thread_num(), nt = interp3d_num_threads();
            const int p_start = ((int)((int64_t)num_dst_pts * tid / nt)) & ~7;
            const int p_end = (tid + 1 == nt) ? num_dst_pts : (((int)((int64_t)num_dst_pts * (tid + 1) / nt)) & ~7);
            const int TCHUNK = 16384;
            uint16_t local_perm[16384];
            uint8_t local_br[16384];
            REAL c_stack[3 * INTERP3D_STACK_MAX_ORDER];
            REAL *c_heap = (INTERP_ORDER > INTERP3D_STACK_MAX_ORDER) ? (REAL *)malloc(sizeof(REAL) * (size_t)(3 * INTERP_ORDER)) : NULL;
            if (INTERP_ORDER > INTERP3D_STACK_MAX_ORDER && c_heap == NULL) {
              interp3d_set_error_flag(&error_flag, INTERP3D_GENERAL_NULL_PTRS);
            } else {
              REAL *c0 = c_heap ? c_heap : c_stack;
              REAL *c1 = c0 + INTERP_ORDER, *c2 = c1 + INTERP_ORDER;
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
                  const int br = (b0 / B0) + T0 * ((b1 / B1) + T1 * (b2 / B2));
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
                                                   (dst_x0x1x2[pt][2] - src_x2[b2]) * src_invdxx2, c0, c1, c2);
                  const double *restrict p_z = packed + (ptrdiff_t)b0 * 4 + (ptrdiff_t)b1 * ps1 + (ptrdiff_t)b2 * ps2;
                  interp3d_store_4gf_1pt(interp3d_eval_packed4_1pt(INTERP_ORDER, p_z, ps1, ps2, c0, c1, c2), o0, o1, o2, o3, pt);
                } // END LOOP: for k evaluating brick-sorted points
                cs += clen;
              } // END LOOP: for cs over thread-local chunks
            } // END ELSE: per-thread weight buffer ready
            free(c_heap);
          } // END OMP PARALLEL: per-thread brick-sorted evaluation
        } else {
          // Direct no-sort packed4 path (Order 3 everywhere, L2-resident Orders 5 & 7, and smaller point counts).
          const int n4 = num_dst_pts & ~3;
          const int do_pf3 = (pack_bytes > (512u << 10));
#pragma omp parallel for schedule(static)
          for (int pt_blk = 0; pt_blk < n4; pt_blk += 4) {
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
                ptrs[sub] = packed + (ptrdiff_t)b0_a[sub] * 4 + (ptrdiff_t)b1_a[sub] * ps1 + (ptrdiff_t)b2_a[sub] * ps2;
              __m256d res[4];
              if (INTERP_ORDER == 3) {
                for (int sub = 0; sub < 4; ++sub) {
                  const int pt = pt_blk + sub;
                  res[sub] = interp3d_eval_packed4_order3(ptrs[sub], (do_pf3 && sub < 3) ? ptrs[sub + 1] : NULL, ps1, ps2,
                                                          (dst_x0x1x2[pt][0] - src_x0[b0_a[sub]]) * src_invdxx0,
                                                          (dst_x0x1x2[pt][1] - src_x1[b1_a[sub]]) * src_invdxx1,
                                                          (dst_x0x1x2[pt][2] - src_x2[b2_a[sub]]) * src_invdxx2);
                } // END LOOP: for sub evaluating order-3 block
              } else if (INTERP_ORDER == 5) {
                for (int sub = 0; sub < 4; ++sub) {
                  const int pt = pt_blk + sub;
                  REAL c0[5], c1[5], c2[5];
                  interp3d_basis_coeffs_3axes_avx2(5, inv_denom, (dst_x0x1x2[pt][0] - src_x0[b0_a[sub]]) * src_invdxx0,
                                                   (dst_x0x1x2[pt][1] - src_x1[b1_a[sub]]) * src_invdxx1,
                                                   (dst_x0x1x2[pt][2] - src_x2[b2_a[sub]]) * src_invdxx2, c0, c1, c2);
                  res[sub] = interp3d_eval_packed4_acc_5(ptrs[sub], ps1, ps2, c0, c1, c2);
                } // END LOOP: for sub evaluating order-5 block
              } else if (INTERP_ORDER == 7) {
                for (int sub = 0; sub < 4; ++sub) {
                  const int pt = pt_blk + sub;
                  REAL c0[7], c1[7], c2[7];
                  interp3d_basis_coeffs_3axes_avx2(7, inv_denom, (dst_x0x1x2[pt][0] - src_x0[b0_a[sub]]) * src_invdxx0,
                                                   (dst_x0x1x2[pt][1] - src_x1[b1_a[sub]]) * src_invdxx1,
                                                   (dst_x0x1x2[pt][2] - src_x2[b2_a[sub]]) * src_invdxx2, c0, c1, c2);
                  res[sub] = interp3d_eval_packed4_acc_7(ptrs[sub], ps1, ps2, c0, c1, c2);
                } // END LOOP: for sub evaluating order-7 block
              } else {
                REAL c_stack[3 * INTERP3D_STACK_MAX_ORDER];
                REAL *c_heap = (INTERP_ORDER > INTERP3D_STACK_MAX_ORDER) ? (REAL *)malloc(sizeof(REAL) * (size_t)(3 * INTERP_ORDER)) : NULL;
                if (INTERP_ORDER > INTERP3D_STACK_MAX_ORDER && c_heap == NULL) {
                  interp3d_set_error_flag(&error_flag, INTERP3D_GENERAL_NULL_PTRS);
                  continue;
                } // END IF: direct weight buffer allocation failed
                REAL *c0 = c_heap ? c_heap : c_stack;
                REAL *c1 = c0 + INTERP_ORDER, *c2 = c1 + INTERP_ORDER;
                for (int sub = 0; sub < 4; ++sub) {
                  const int pt = pt_blk + sub;
                  interp3d_basis_coeffs_3axes_avx2(INTERP_ORDER, inv_denom, (dst_x0x1x2[pt][0] - src_x0[b0_a[sub]]) * src_invdxx0,
                                                   (dst_x0x1x2[pt][1] - src_x1[b1_a[sub]]) * src_invdxx1,
                                                   (dst_x0x1x2[pt][2] - src_x2[b2_a[sub]]) * src_invdxx2, c0, c1, c2);
                  res[sub] = interp3d_eval_packed4_blocked8(INTERP_ORDER, ptrs[sub], ps1, ps2, c0, c1, c2);
                } // END LOOP: for sub evaluating general-order block
                free(c_heap);
              } // END ELSE: general order direct packed4
              interp3d_store_4x4_transpose(res[0], res[1], res[2], res[3], o0 + pt_blk, o1 + pt_blk, o2 + pt_blk, o3 + pt_blk);
            } else {
              for (int sub = 0; sub < 4; ++sub)
                interp3d_eval_packed4_pt_safe(INTERP_ORDER, NinterpGHOSTS, inv_denom, packed, ps1, ps2, src_x0, src_x1, src_x2, src_invdxx0,
                                              src_invdxx1, src_invdxx2, max_b0, max_b1, max_b2, dst_x0x1x2[pt_blk + sub], o0, o1, o2, o3,
                                              pt_blk + sub, &error_flag);
            } // END ELSE: per-point OOB-safe fallback
          } // END LOOP: for pt_blk over 4-point blocks
          for (int pt = n4; pt < num_dst_pts; ++pt)
            interp3d_eval_packed4_pt_safe(INTERP_ORDER, NinterpGHOSTS, inv_denom, packed, ps1, ps2, src_x0, src_x1, src_x2, src_invdxx0,
                                          src_invdxx1, src_invdxx2, max_b0, max_b1, max_b2, dst_x0x1x2[pt], o0, o1, o2, o3, pt, &error_flag);
        } // END ELSE: direct no-sort packed4 path
      } // END LOOP: for gf_start over 4-GF groups
      free(tile_ws_raw);
      free(packed_raw);
    } // END IF: packed buffer allocation succeeded
  } // END IF: packed 4-GF AVX2 fast path
#endif // defined(__AVX2__) && defined(__FMA__) && !defined(__CUDA_ARCH__)

  if (gf_start < NUM_INTERP_GFS) {
#pragma omp parallel
    {
      REAL buf_stack[4 * INTERP3D_STACK_MAX_ORDER];
      REAL *buf_heap = (INTERP_ORDER > INTERP3D_STACK_MAX_ORDER) ? (REAL *)malloc(sizeof(REAL) * (size_t)(4 * INTERP_ORDER)) : NULL;
      const int alloc_ok = !(INTERP_ORDER > INTERP3D_STACK_MAX_ORDER && buf_heap == NULL);
      REAL *coeff_x0 = NULL, *coeff_x1 = NULL, *coeff_x2 = NULL, *acc_x0 = NULL;
      if (alloc_ok) {
        coeff_x0 = buf_heap ? buf_heap : buf_stack;
        coeff_x1 = coeff_x0 + INTERP_ORDER;
        coeff_x2 = coeff_x1 + INTERP_ORDER;
        acc_x0 = coeff_x2 + INTERP_ORDER;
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
          for (int g = gf_start; g < NUM_INTERP_GFS; ++g)
            interp3d_contract_soa_order3_1gf(s1, s2, base_offset, src_gf_ptrs[g], coeff_x0, coeff_x1, coeff_x2, &dst_data[g][dst_pt]);
        } else if (INTERP_ORDER >= 5 && INTERP_ORDER <= 16) {
          int g = gf_start;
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
          for (int g = gf_start; g < NUM_INTERP_GFS; g++) {
            for (int ix0 = 0; ix0 < INTERP_ORDER; ix0++)
              acc_x0[ix0] = 0.0;
            const REAL *restrict p_z = src_gf_ptrs[g] + base_offset;
            for (int ix2 = 0; ix2 < INTERP_ORDER; ix2++, p_z += s2) {
              const REAL c2_i = coeff_x2[ix2];
              const REAL *restrict r = p_z;
              for (int ix1 = 0; ix1 < INTERP_ORDER; ix1++, r += s1) {
                const REAL w = coeff_x1[ix1] * c2_i;
                for (int ix0 = 0; ix0 < INTERP_ORDER; ix0++)
                  acc_x0[ix0] += w * r[ix0];
              } // END LOOP: for ix1 over x1 stencil
            } // END LOOP: for ix2 over x2 stencil
            REAL sum = 0.0;
            for (int ix0 = 0; ix0 < INTERP_ORDER; ix0++)
              sum += coeff_x0[ix0] * acc_x0[ix0];
            dst_data[g][dst_pt] = sum;
          } // END LOOP: for g over scalar GFs
        } // END BLOCK: portable scalar SoA contraction
      } // END LOOP: for dst_pt over destination points
      free(buf_heap);
    } // END OMP PARALLEL: direct SoA evaluation
  } // END IF: remaining SoA gridfunctions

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
