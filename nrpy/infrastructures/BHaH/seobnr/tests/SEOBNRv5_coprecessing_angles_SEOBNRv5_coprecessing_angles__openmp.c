#include "BHaH_defines.h"
#include "BHaH_function_prototypes.h"

typedef struct {
  REAL w;
  REAL x;
  REAL y;
  REAL z;
} quat_t;

static inline REAL seobnr_clamp_real(const REAL x, const REAL xmin, const REAL xmax) { return x < xmin ? xmin : (x > xmax ? xmax : x); }

static inline quat_t quat_normalize(quat_t q) {
  const REAL norm = sqrt(q.w * q.w + q.x * q.x + q.y * q.y + q.z * q.z);
  if (norm > 0.0) {
    q.w /= norm;
    q.x /= norm;
    q.y /= norm;
    q.z /= norm;
  } // END IF: nonzero quaternion norm
  return q;
} // END FUNCTION: quat_normalize

#include <gsl/gsl_spline.h>

static inline REAL seobnr_vec_dot3(const REAL ax, const REAL ay, const REAL az, const REAL bx, const REAL by, const REAL bz) {
  return ax * bx + ay * by + az * bz;
}

static inline REAL seobnr_vec_norm3(const REAL x, const REAL y, const REAL z) { return sqrt(x * x + y * y + z * z); }

static inline void seobnr_normalize3(REAL *restrict x, REAL *restrict y, REAL *restrict z) {
  const REAL norm = seobnr_vec_norm3(*x, *y, *z);
  if (norm > 0.0) {
    *x /= norm;
    *y /= norm;
    *z /= norm;
  } // END IF: nonzero vector norm
} // END FUNCTION: seobnr_normalize3

/**
 * Convert a rotation matrix to a unit quaternion.
 *
 * @param[in] rot_mat Rotation matrix.
 * @return Unit quaternion representing the same rotation.
 */
static inline quat_t quat_from_rotation_matrix(const REAL rot_mat[3][3]) {
  quat_t q;
  const REAL trace = rot_mat[0][0] + rot_mat[1][1] + rot_mat[2][2];
  if (trace > 0.0) {
    const REAL s = 2.0 * sqrt(trace + 1.0);
    q.w = 0.25 * s;
    q.x = (rot_mat[2][1] - rot_mat[1][2]) / s;
    q.y = (rot_mat[0][2] - rot_mat[2][0]) / s;
    q.z = (rot_mat[1][0] - rot_mat[0][1]) / s;
  } // END IF: positive rotation-matrix trace
  else if (rot_mat[0][0] > rot_mat[1][1] && rot_mat[0][0] > rot_mat[2][2]) {
    const REAL s = 2.0 * sqrt(1.0 + rot_mat[0][0] - rot_mat[1][1] - rot_mat[2][2]);
    q.w = (rot_mat[2][1] - rot_mat[1][2]) / s;
    q.x = 0.25 * s;
    q.y = (rot_mat[0][1] + rot_mat[1][0]) / s;
    q.z = (rot_mat[0][2] + rot_mat[2][0]) / s;
  } // END ELSE IF: largest x diagonal
  else if (rot_mat[1][1] > rot_mat[2][2]) {
    const REAL s = 2.0 * sqrt(1.0 + rot_mat[1][1] - rot_mat[0][0] - rot_mat[2][2]);
    q.w = (rot_mat[0][2] - rot_mat[2][0]) / s;
    q.x = (rot_mat[0][1] + rot_mat[1][0]) / s;
    q.y = 0.25 * s;
    q.z = (rot_mat[1][2] + rot_mat[2][1]) / s;
  } // END ELSE IF: largest y diagonal
  else {
    const REAL s = 2.0 * sqrt(1.0 + rot_mat[2][2] - rot_mat[0][0] - rot_mat[1][1]);
    q.w = (rot_mat[1][0] - rot_mat[0][1]) / s;
    q.x = (rot_mat[0][2] + rot_mat[2][0]) / s;
    q.y = (rot_mat[1][2] + rot_mat[2][1]) / s;
    q.z = 0.25 * s;
  } // END ELSE: largest z diagonal
  return quat_normalize(q);
} // END FUNCTION: quat_from_rotation_matrix

/**
 * Convert a unit quaternion to its rotation matrix.
 *
 * @param[in] q Input quaternion.
 * @param[out] rot_mat Rotation matrix.
 */
static inline void quat_to_rotation_matrix(quat_t q, REAL rot_mat[3][3]) {
  q = quat_normalize(q);
  const REAL ww = q.w * q.w;
  const REAL xx = q.x * q.x;
  const REAL yy = q.y * q.y;
  const REAL zz = q.z * q.z;
  const REAL wx = q.w * q.x;
  const REAL wy = q.w * q.y;
  const REAL wz = q.w * q.z;
  const REAL xy = q.x * q.y;
  const REAL xz = q.x * q.z;
  const REAL yz = q.y * q.z;

  rot_mat[0][0] = ww + xx - yy - zz;
  rot_mat[0][1] = 2.0 * (xy - wz);
  rot_mat[0][2] = 2.0 * (xz + wy);
  rot_mat[1][0] = 2.0 * (xy + wz);
  rot_mat[1][1] = ww - xx + yy - zz;
  rot_mat[1][2] = 2.0 * (yz - wx);
  rot_mat[2][0] = 2.0 * (xz - wy);
  rot_mat[2][1] = 2.0 * (yz + wx);
  rot_mat[2][2] = ww - xx - yy + zz;
} // END FUNCTION: quat_to_rotation_matrix

/**
 * Extract Z-Y-Z Euler angles from a unit quaternion.
 *
 * @param[in] q Input quaternion.
 * @param[out] alpha First Euler angle.
 * @param[out] beta Second Euler angle.
 * @param[out] gamma Third Euler angle.
 */
static inline void extract_zyz_euler_angles_from_quat(const quat_t q, REAL *restrict alpha, REAL *restrict beta, REAL *restrict gamma) {
  REAL rot_mat[3][3];
  quat_to_rotation_matrix(q, rot_mat);
  const REAL R33 = seobnr_clamp_real(rot_mat[2][2], -1.0, 1.0);
  *beta = acos(R33);
  if (R33 > 1.0 - 1e-14) {
    *alpha = atan2(rot_mat[1][0], rot_mat[0][0]);
    *gamma = 0.0;
  } else if (R33 < -1.0 + 1e-14) {
    *alpha = atan2(-rot_mat[1][0], -rot_mat[0][0]);
    *gamma = 0.0;
  } else {
    *alpha = atan2(rot_mat[1][2], rot_mat[0][2]);
    *gamma = atan2(rot_mat[2][1], -rot_mat[2][0]);
  }
} // END FUNCTION: extract_zyz_euler_angles_from_quat

static inline void sample_inspiral_time_and_omega(const commondata_struct *restrict commondata, const size_t i, REAL *restrict time_M,
                                                  REAL *restrict omega) {
  if (i < commondata->nsteps_low) {
    *time_M = commondata->dynamics_low[IDX(i, TIME)];
    *omega = commondata->dynamics_low[IDX(i, OMEGA)];
  } else {
    const size_t j = i - commondata->nsteps_low;
    *time_M = commondata->dynamics_fine[IDX(j, TIME)];
    *omega = commondata->dynamics_fine[IDX(j, OMEGA)];
  }
}

/**
 * Interpolate the fine-dynamics orbital frequency at a target time.
 *
 * @param[in] commondata Common data struct containing dynamics arrays.
 * @param[in] target_time Time at which to evaluate the frequency.
 * @return Interpolated orbital frequency.
 */
static inline REAL interpolate_fine_omega_at_time(const commondata_struct *restrict commondata, const REAL target_time) {
  if (commondata->nsteps_fine == 0) {
    return commondata->nsteps_low > 0 ? commondata->dynamics_low[IDX(commondata->nsteps_low - 1, OMEGA)] : commondata->initial_omega;
  }
  if (commondata->nsteps_fine < 2) {
    return commondata->dynamics_fine[IDX(0, OMEGA)];
  }
  for (size_t i = 0; i + 1 < commondata->nsteps_fine; i++) {
    const REAL t0 = commondata->dynamics_fine[IDX(i, TIME)];
    const REAL t1 = commondata->dynamics_fine[IDX(i + 1, TIME)];
    if (target_time <= t1 || i + 2 == commondata->nsteps_fine) {
      const REAL omega0 = commondata->dynamics_fine[IDX(i, OMEGA)];
      const REAL omega1 = commondata->dynamics_fine[IDX(i + 1, OMEGA)];
      const REAL denom = t1 - t0;
      if (fabs(denom) < 1e-15) {
        return omega0;
      }
      const REAL frac = (target_time - t0) / denom;
      return omega0 + frac * (omega1 - omega0);
    }
  }
  return commondata->dynamics_fine[IDX(commondata->nsteps_fine - 1, OMEGA)];
} // END FUNCTION: interpolate_fine_omega_at_time

static inline REAL sanitize_omega_for_spin_splines(const REAL omega, const REAL omega_min, const REAL omega_max, const REAL abs_tol) {
  if (omega < omega_min && fabs(omega - omega_min) <= abs_tol)
    return omega_min;
  if (omega > omega_max && fabs(omega - omega_max) <= abs_tol)
    return omega_max;
  return omega;
} // END FUNCTION: sanitize_omega_for_spin_splines

static inline void check_omega_range(const char *restrict label, const REAL omega_val, const REAL omega_min, const REAL omega_max,
                                     const REAL time_val, const size_t idx_val) {
  if (omega_val < omega_min || omega_val > omega_max) {
    fprintf(stderr, "SEOBNRv5_coprecessing_angles: %s out of range at i=%zu, t=%.15e: %.15e not in [%.15e, %.15e]\n", label, idx_val,
            (double)time_val, (double)omega_val, (double)omega_min, (double)omega_max);
    exit(1);
  } // END IF: omega sample lies outside spin-spline range
} // END FUNCTION: check_omega_range

/**
 * Sample PN orbital axes and construct inspiral P-to-J quaternions.
 *
 * Use SEOBNRv5_quasi_precessing_spin_sample at each orbital frequency, retaining
 * the adapter's normalization to obtain unit axes in the shared fixed J-frame
 * B = R_IJ. The initial physical basis is C0 = J_frame(LN_I(0)), giving
 * Q0 = B^T C0 and R_IP(0) = I when LN_I(0) = e_z. The public time-based
 * SEOBNRv5_coprecessing_frame constructs Q = R_JP, with R_IP = B Q.
 * Store scalar-first quaternions and diagnostic Z-Y-Z Euler angles for exactly
 * nsteps_low + nsteps_fine samples. Repeated calls replace these arrays.
 * Transitional precession near J=0 is unsupported; the existing numerical
 * z-axis fallback is retained. Allocation failure frees local and output arrays
 * and exits with status 1.
 *
 * @param[in,out] commondata Shared spin-sampler splines and accelerators, dynamics, output quat_JP and Euler-angle arrays.
 */
void SEOBNRv5_coprecessing_angles(commondata_struct *restrict commondata) {
  const size_t n_low = commondata->nsteps_low;
  const size_t n_fine = commondata->nsteps_fine;
  const size_t n_insp = n_low + n_fine;
  FILE *fp_dbg = NULL;
  // Maintainer note: the orbital trajectory and spin-evolution splines are built by
  // separate numerical integrators. In practice their nominally identical start/end
  // frequencies can differ by O(1e-8) because of floating-point and adaptive-step
  // effects. We sanitize omega only within a tiny absolute tolerance so that we do
  // not fail spuriously at the spline boundaries. If larger excursions appear here,
  // the right long-term fix is to tighten the consistency of the two trajectories,
  // not to widen this tolerance.
  const REAL omega_boundary_tol = 1e-7;
  if (commondata->alpha_JP != NULL) {
    free(commondata->alpha_JP);
    commondata->alpha_JP = NULL;
  }
  if (commondata->beta_JP != NULL) {
    free(commondata->beta_JP);
    commondata->beta_JP = NULL;
  }
  if (commondata->gamma_JP != NULL) {
    free(commondata->gamma_JP);
    commondata->gamma_JP = NULL;
  }
  if (commondata->quat_JP != NULL) {
    free(commondata->quat_JP);
    commondata->quat_JP = NULL;
  } // END IF: replace previous inspiral quaternions

  if (n_insp == 0) {
    if (fp_dbg != NULL)
      fclose(fp_dbg);
    return;
  } // END IF: no inspiral samples

  commondata->alpha_JP = (REAL *)malloc(n_insp * sizeof(REAL));
  commondata->beta_JP = (REAL *)malloc(n_insp * sizeof(REAL));
  commondata->gamma_JP = (REAL *)malloc(n_insp * sizeof(REAL));
  commondata->quat_JP = (REAL *)malloc(4 * n_insp * sizeof(REAL));
  REAL *restrict sample_workspace = (REAL *)malloc(5 * n_insp * sizeof(REAL));
  if (commondata->alpha_JP == NULL || commondata->beta_JP == NULL || commondata->gamma_JP == NULL || commondata->quat_JP == NULL ||
      sample_workspace == NULL)
    goto allocation_failure;
  REAL *restrict time_arr = sample_workspace;
  REAL *restrict omega_arr = sample_workspace + n_insp;
  REAL *restrict LN_J_x_arr = sample_workspace + 2 * n_insp;
  REAL *restrict LN_J_y_arr = sample_workspace + 3 * n_insp;
  REAL *restrict LN_J_z_arr = sample_workspace + 4 * n_insp;

  // Evaluate J_f at the attachment time, matching the SEOBNRv5PHM construction
  // where the J-frame is tied to the attachment stage rather than the terminal
  // spin-dynamics sample.
  REAL omega_attach = interpolate_fine_omega_at_time(commondata, commondata->t_attach);
  omega_attach = sanitize_omega_for_spin_splines(omega_attach, commondata->omega_spin_min, commondata->omega_spin_max, omega_boundary_tol);
  if (fp_dbg != NULL) {
    fprintf(fp_dbg, "attach %d %.15e %.15e %.15e %.15e\n", -1, commondata->t_attach, omega_attach, commondata->omega_spin_min,
            commondata->omega_spin_max);
    fprintf(fp_dbg, "ptr L_x %p %p\n", (void *)commondata->L_x.spline, (void *)commondata->L_x.acc);
    fprintf(fp_dbg, "ptr L_y %p %p\n", (void *)commondata->L_y.spline, (void *)commondata->L_y.acc);
    fprintf(fp_dbg, "ptr L_z %p %p\n", (void *)commondata->L_z.spline, (void *)commondata->L_z.acc);
    fprintf(fp_dbg, "ptr chi1_x %p %p\n", (void *)commondata->chi1_x_spline.spline, (void *)commondata->chi1_x_spline.acc);
    fprintf(fp_dbg, "ptr chi1_y %p %p\n", (void *)commondata->chi1_y_spline.spline, (void *)commondata->chi1_y_spline.acc);
    fprintf(fp_dbg, "ptr chi1_z %p %p\n", (void *)commondata->chi1_z_spline.spline, (void *)commondata->chi1_z_spline.acc);
    fprintf(fp_dbg, "ptr chi2_x %p %p\n", (void *)commondata->chi2_x_spline.spline, (void *)commondata->chi2_x_spline.acc);
    fprintf(fp_dbg, "ptr chi2_y %p %p\n", (void *)commondata->chi2_y_spline.spline, (void *)commondata->chi2_y_spline.acc);
    fprintf(fp_dbg, "ptr chi2_z %p %p\n", (void *)commondata->chi2_z_spline.spline, (void *)commondata->chi2_z_spline.acc);
    fflush(fp_dbg);
  }
  check_omega_range("omega_attach", omega_attach, commondata->omega_spin_min, commondata->omega_spin_max, commondata->t_attach, 0);

  if (fp_dbg != NULL) {
    fprintf(fp_dbg, "about spin_sample_attach %d %.15e\n", -1, omega_attach);
    fflush(fp_dbg);
  }
  SEOBNRv5_spin_state spin_attach;
  SEOBNRv5_quasi_precessing_spin_sample(commondata, omega_attach, &spin_attach);
  const REAL L_attach_x = spin_attach.L[0];
  const REAL L_attach_y = spin_attach.L[1];
  const REAL L_attach_z = spin_attach.L[2];
  const REAL chi1_attach_x = spin_attach.chi1[0];
  const REAL chi1_attach_y = spin_attach.chi1[1];
  const REAL chi1_attach_z = spin_attach.chi1[2];
  const REAL chi2_attach_x = spin_attach.chi2[0];
  const REAL chi2_attach_y = spin_attach.chi2[1];
  const REAL chi2_attach_z = spin_attach.chi2[2];
  if (fp_dbg != NULL) {
    fprintf(fp_dbg, "done spin_sample_attach %d %.15e\n", -1, omega_attach);
    fprintf(fp_dbg, "sampled L_x %.15e\n", L_attach_x);
    fprintf(fp_dbg, "sampled L_y %.15e\n", L_attach_y);
    fprintf(fp_dbg, "sampled L_z %.15e\n", L_attach_z);
    fprintf(fp_dbg, "sampled chi1_x %.15e\n", chi1_attach_x);
    fprintf(fp_dbg, "sampled chi1_y %.15e\n", chi1_attach_y);
    fprintf(fp_dbg, "sampled chi1_z %.15e\n", chi1_attach_z);
    fprintf(fp_dbg, "sampled chi2_x %.15e\n", chi2_attach_x);
    fprintf(fp_dbg, "sampled chi2_y %.15e\n", chi2_attach_y);
    fprintf(fp_dbg, "sampled chi2_z %.15e\n", chi2_attach_z);
    fflush(fp_dbg);
  } // END IF: sampled attachment diagnostics
  // NRPy stores L in dimensionless units L/(M*mu) where M=1, so the stored L
  // is larger than pyseobnr's convention by 1/(M*mu) = 1/(m1*m2). Multiply by
  // mu = m1*m2 to restore the M*mu prefactor before forming J_f, matching the
  // pyseobnr convention: J_f = mu*L_vec + m1^2*chi1 + m2^2*chi2.
  const REAL mu_Jf = commondata->m1 * commondata->m2;
  commondata->J_f_x = mu_Jf * L_attach_x + commondata->m1 * commondata->m1 * chi1_attach_x + commondata->m2 * commondata->m2 * chi2_attach_x;
  commondata->J_f_y = mu_Jf * L_attach_y + commondata->m1 * commondata->m1 * chi1_attach_y + commondata->m2 * commondata->m2 * chi2_attach_y;
  commondata->J_f_z = mu_Jf * L_attach_z + commondata->m1 * commondata->m1 * chi1_attach_z + commondata->m2 * commondata->m2 * chi2_attach_z;
  const REAL J_f_norm = seobnr_vec_norm3(commondata->J_f_x, commondata->J_f_y, commondata->J_f_z);
  if (J_f_norm < 1e-15) {
    commondata->J_f_x = 0.0;
    commondata->J_f_y = 0.0;
    commondata->J_f_z = 1.0;
  } else {
    commondata->J_f_x /= J_f_norm;
    commondata->J_f_y /= J_f_norm;
    commondata->J_f_z /= J_f_norm;
  } // END ELSE: final angular momentum has a reliable direction

  // The columns of B are the J basis vectors expressed in I.
  REAL B[3][3];
  SEOBNRv5_J_frame(commondata->J_f_x, commondata->J_f_y, commondata->J_f_z, B);
  const REAL e1J_x = B[0][0], e1J_y = B[1][0], e1J_z = B[2][0];
  const REAL e2J_x = B[0][1], e2J_y = B[1][1], e2J_z = B[2][1];
  const REAL e3J_x = B[0][2], e3J_y = B[1][2], e3J_z = B[2][2];
  REAL initial_quaternion[4];

  for (size_t i = 0; i < n_insp; i++) {
    REAL time_M = 0.0;
    REAL omega = 0.0;
    REAL lnhat_I_x = 0.0;
    REAL lnhat_I_y = 0.0;
    REAL lnhat_I_z = 1.0;
    sample_inspiral_time_and_omega(commondata, i, &time_M, &omega);
    omega = sanitize_omega_for_spin_splines(omega, commondata->omega_spin_min, commondata->omega_spin_max, omega_boundary_tol);
    check_omega_range("sample_i", omega, commondata->omega_spin_min, commondata->omega_spin_max, time_M, i);
    if (fp_dbg != NULL && (i < 5 || i + 5 >= n_insp)) {
      fprintf(fp_dbg, "sample %zu %.15e %.15e %.15e %.15e\n", i, time_M, omega, commondata->omega_spin_min, commondata->omega_spin_max);
      fflush(fp_dbg);
    }
    SEOBNRv5_spin_state spin;
    SEOBNRv5_quasi_precessing_spin_sample(commondata, omega, &spin);
    lnhat_I_x = spin.lnhat[0];
    lnhat_I_y = spin.lnhat[1];
    lnhat_I_z = spin.lnhat[2];
    seobnr_normalize3(&lnhat_I_x, &lnhat_I_y, &lnhat_I_z);

    if (i == 0) {
      REAL C0[3][3], Q0[3][3];
      SEOBNRv5_J_frame(lnhat_I_x, lnhat_I_y, lnhat_I_z, C0);
      for (size_t a = 0; a < 3; a++) {
        for (size_t b = 0; b < 3; b++) {
          Q0[a][b] = 0.0;
          for (size_t c = 0; c < 3; c++)
            Q0[a][b] += B[c][a] * C0[c][b];
        } // END LOOP: b over P-basis columns
      } // END LOOP: a over J-basis components
      const quat_t q0 = quat_from_rotation_matrix(Q0);
      initial_quaternion[0] = q0.w;
      initial_quaternion[1] = q0.x;
      initial_quaternion[2] = q0.y;
      initial_quaternion[3] = q0.z;
    } // END IF: first-sample physical axial gauge

    REAL LN_J_x = seobnr_vec_dot3(lnhat_I_x, lnhat_I_y, lnhat_I_z, e1J_x, e1J_y, e1J_z);
    REAL LN_J_y = seobnr_vec_dot3(lnhat_I_x, lnhat_I_y, lnhat_I_z, e2J_x, e2J_y, e2J_z);
    REAL LN_J_z = seobnr_vec_dot3(lnhat_I_x, lnhat_I_y, lnhat_I_z, e3J_x, e3J_y, e3J_z);
    seobnr_normalize3(&LN_J_x, &LN_J_y, &LN_J_z);
    time_arr[i] = time_M;
    omega_arr[i] = omega;
    LN_J_x_arr[i] = LN_J_x;
    LN_J_y_arr[i] = LN_J_y;
    LN_J_z_arr[i] = LN_J_z;
  } // END LOOP: i over inspiral J-frame inputs

  if (SEOBNRv5_coprecessing_frame(n_insp, time_arr, LN_J_x_arr, LN_J_y_arr, LN_J_z_arr, initial_quaternion, commondata->quat_JP) != 0)
    goto allocation_failure;

  for (size_t i = 0; i < n_insp; i++) {

    const quat_t q_total = {commondata->quat_JP[4 * i], commondata->quat_JP[4 * i + 1], commondata->quat_JP[4 * i + 2],
                            commondata->quat_JP[4 * i + 3]};
    extract_zyz_euler_angles_from_quat(q_total, &commondata->alpha_JP[i], &commondata->beta_JP[i], &commondata->gamma_JP[i]);

  } // END LOOP: i over diagnostic Euler angles

  free(sample_workspace);
  if (fp_dbg != NULL) {
    fclose(fp_dbg);
  }

  return;
allocation_failure:
  free(sample_workspace);
  free(commondata->alpha_JP);
  free(commondata->beta_JP);
  free(commondata->gamma_JP);
  free(commondata->quat_JP);
  commondata->alpha_JP = NULL;
  commondata->beta_JP = NULL;
  commondata->gamma_JP = NULL;
  commondata->quat_JP = NULL;
  if (fp_dbg != NULL)
    fclose(fp_dbg);
  fprintf(stderr, "Error: SEOBNRv5_coprecessing_angles() frame allocation failed\n");
  exit(1);
} // END FUNCTION: SEOBNRv5_coprecessing_angles
