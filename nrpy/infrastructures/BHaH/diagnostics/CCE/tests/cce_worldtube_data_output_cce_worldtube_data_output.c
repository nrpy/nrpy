#include "BHaH_defines.h"
#include "BHaH_function_prototypes.h"
#include <hdf5.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif // M_PI

#define BHAH_CCE_NUM_DATASETS 30

// Map the 10 Cartesian fields (0..5: g_ij, 6..8: beta^i, 9: alpha) to their value,
// radial-derivative, and time-derivative dataset slots in dataset_names below.
static const int val_slot[10] = {0, 1, 2, 3, 4, 5, 18, 19, 20, 27};
static const int dr_slot[10] = {6, 7, 8, 9, 10, 11, 21, 22, 23, 28};
static const int dt_slot[10] = {12, 13, 14, 15, 16, 17, 24, 25, 26, 29};

/**
 * Compute Gauss-Legendre polar and uniform azimuthal unit vectors on the CCE sphere.
 *
 * Finds the (l_max + 1) Gauss-Legendre roots mu = cos(theta) by double-precision
 * Newton-Raphson iteration, sorted descending (ascending theta in (0, pi)), and uses
 * uniform phi_j = 2*pi*j / (2*l_max + 1). Writes Cartesian unit normals in SpECTRE's
 * phi-varies-fastest (AngularOrdering::Cce / libsharp) ordering:
 * p = i_theta * (2 * l_max + 1) + i_phi.
 *
 * @param l_max Maximum spherical-harmonic degree (l_max >= 0).
 * @param[out] rhat_xyz Output array of length 3 * (l_max + 1) * (2 * l_max + 1).
 */
static void cce_compute_collocation_grid(const int l_max, double *restrict rhat_xyz) {
  const int n_theta = l_max + 1;
  const int n_phi = 2 * l_max + 1;

  for (int i_th = 0; i_th < n_theta; i_th++) {
    double mu = cos(M_PI * ((double)i_th + 0.75) / ((double)n_theta + 0.5));
    // From this asymptotic initial guess Newton-Raphson converges in a few iterations;
    // 64 only caps the loop. The 1e-15 step tolerance is a few ulps of |mu| <= 1.
    for (int iter = 0; iter < 64; iter++) {
      double p_nm1 = 0.0;
      double p_n = 1.0;
      for (int k = 1; k <= n_theta; k++) {
        const double p_nm2 = p_nm1;
        p_nm1 = p_n;
        p_n = (((double)(2 * k - 1)) * mu * p_nm1 - ((double)(k - 1)) * p_nm2) / ((double)k);
      } // END LOOP: Legendre polynomial recurrence
      const double dp_n = ((double)n_theta) * (mu * p_n - p_nm1) / (mu * mu - 1.0);
      const double dmu = -p_n / dp_n;
      mu += dmu;
      if (fabs(dmu) < 1e-15)
        break;
    } // END LOOP: Newton-Raphson root polish

    const double cos_th = mu;
    const double sin_th = sqrt(fmax(0.0, 1.0 - mu * mu));
    for (int i_ph = 0; i_ph < n_phi; i_ph++) {
      const double phi = (2.0 * M_PI * ((double)i_ph)) / ((double)n_phi);
      const int p = i_th * n_phi + i_ph;
      rhat_xyz[3 * p + 0] = sin_th * cos(phi);
      rhat_xyz[3 * p + 1] = sin_th * sin(phi);
      rhat_xyz[3 * p + 2] = cos_th;
    } // END LOOP: uniform azimuthal nodes
  } // END LOOP: Gauss-Legendre polar nodes
} // END FUNCTION: cce_compute_collocation_grid

/**
 * Create or reopen the MetricNodal HDF5 file, truncate it on restart, and append one row to all 30 datasets.
 *
 * Writes SpECTRE's 30 root-level datasets (/gxx.dat .. /DtLapse.dat) with
 * (4, N_cols) chunking and variable-length ASCII Legend attributes. On fresh start
 * (is_fresh_start != 0), truncates any preexisting file via H5F_ACC_TRUNC. On restart,
 * inspects dims[0] across all 30 datasets, computes N_keep <= min_d dims_d[0] from
 * /Lapse.dat timestamps strictly below curr_time - tol, and truncates every dataset
 * whose row count differs from N_keep before appending row N_keep.
 *
 * @param[in] filename Output HDF5 file path.
 * @param is_fresh_start Nonzero at timestep nn == 0 to create/truncate fresh.
 * @param l_max Maximum spherical-harmonic degree defining N_cols.
 * @param curr_time Current coordinate time stored in column 0.
 * @param[in] rows_30 Array of 30 row pointers, each holding N_cols double entries.
 */
static void cce_write_metric_nodal_h5(const char *restrict filename, const int is_fresh_start, const int l_max, const double curr_time,
                                      const double *const rows_30[BHAH_CCE_NUM_DATASETS]) {
  static const char *const dataset_names[BHAH_CCE_NUM_DATASETS] = {
      "/gxx.dat",      "/gxy.dat",      "/gxz.dat",      "/gyy.dat",    "/gyz.dat",     "/gzz.dat",      "/Drgxx.dat",    "/Drgxy.dat",
      "/Drgxz.dat",    "/Drgyy.dat",    "/Drgyz.dat",    "/Drgzz.dat",  "/Dtgxx.dat",   "/Dtgxy.dat",    "/Dtgxz.dat",    "/Dtgyy.dat",
      "/Dtgyz.dat",    "/Dtgzz.dat",    "/Shiftx.dat",   "/Shifty.dat", "/Shiftz.dat",  "/DrShiftx.dat", "/DrShifty.dat", "/DrShiftz.dat",
      "/DtShiftx.dat", "/DtShifty.dat", "/DtShiftz.dat", "/Lapse.dat",  "/DrLapse.dat", "/DtLapse.dat",
  };
  const int lapse_dataset_idx = val_slot[9];
  const int n_theta = l_max + 1;
  const int n_phi = 2 * l_max + 1;
  const hsize_t n_cols = (hsize_t)(1 + n_theta * n_phi);

  int create_new = is_fresh_start;
  if (!create_new) {
    FILE *fp_probe = fopen(filename, "rb");
    if (fp_probe == NULL) {
      create_new = 1;
    } else {
      fclose(fp_probe);
    } // END ELSE: existing HDF5 file found
  } // END IF: determine open mode

  hid_t file_id = -1;
  hid_t dsets[BHAH_CCE_NUM_DATASETS];
  for (int d = 0; d < BHAH_CCE_NUM_DATASETS; d++)
    dsets[d] = -1;

  hsize_t n_keep = 0;

  if (create_new) {
    file_id = H5Fcreate(filename, H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    if (file_id < 0) {
      fprintf(stderr, "Error: H5Fcreate failed for '%s'.\n", filename);
      exit(EXIT_FAILURE);
    } // END IF: H5Fcreate failed

    const hsize_t init_dims[2] = {0, n_cols};
    const hsize_t max_dims[2] = {H5S_UNLIMITED, n_cols};
    // Each output step appends one row, so chunks of 4 rows keep partly filled chunks small.
    const hsize_t chunk_dims[2] = {4, n_cols};

    hid_t fspace_init = H5Screate_simple(2, init_dims, max_dims);
    hid_t dcpl = H5Pcreate(H5P_DATASET_CREATE);
    if (fspace_init < 0 || dcpl < 0 || H5Pset_chunk(dcpl, 2, chunk_dims) < 0) {
      fprintf(stderr, "Error: HDF5 chunked dataset property setup failed for '%s'.\n", filename);
      exit(EXIT_FAILURE);
    } // END IF: chunk property setup failed

    hid_t str_type = H5Tcopy(H5T_C_S1);
    if (str_type < 0 || H5Tset_size(str_type, H5T_VARIABLE) < 0 || H5Tset_strpad(str_type, H5T_STR_NULLTERM) < 0 ||
        H5Tset_cset(str_type, H5T_CSET_ASCII) < 0) {
      fprintf(stderr, "Error: HDF5 variable-length ASCII Legend type setup failed.\n");
      exit(EXIT_FAILURE);
    } // END IF: Legend string type failed

    char *legend_buf = NULL;
    const char **legend_ptrs = NULL;
    // "Theta_%d_Phi_%d" needs at most 26 bytes for l_max < 10^6.
    const size_t label_stride = 32;
    BHAH_MALLOC(legend_buf, ((size_t)n_cols) * label_stride * sizeof(char));
    BHAH_MALLOC(legend_ptrs, ((size_t)n_cols) * sizeof(const char *));
    if (legend_buf == NULL || legend_ptrs == NULL) {
      fprintf(stderr, "Error: Legend buffer allocation failed in cce_write_metric_nodal_h5.\n");
      exit(EXIT_FAILURE);
    } // END IF: Legend allocation failed

    snprintf(&legend_buf[0], label_stride, "time");
    legend_ptrs[0] = &legend_buf[0];
    for (int i_th = 0; i_th < n_theta; i_th++) {
      for (int i_ph = 0; i_ph < n_phi; i_ph++) {
        const size_t col = (size_t)(1 + i_th * n_phi + i_ph);
        snprintf(&legend_buf[col * label_stride], label_stride, "Theta_%d_Phi_%d", i_th, i_ph);
        legend_ptrs[col] = &legend_buf[col * label_stride];
      } // END LOOP: Legend azimuthal labels
    } // END LOOP: Legend polar labels

    const hsize_t attr_dims[1] = {n_cols};
    hid_t attr_space = H5Screate_simple(1, attr_dims, NULL);
    if (attr_space < 0) {
      fprintf(stderr, "Error: H5Screate_simple failed for Legend attribute.\n");
      exit(EXIT_FAILURE);
    } // END IF: Legend dataspace creation failed

    for (int d = 0; d < BHAH_CCE_NUM_DATASETS; d++) {
      dsets[d] = H5Dcreate2(file_id, dataset_names[d], H5T_NATIVE_DOUBLE, fspace_init, H5P_DEFAULT, dcpl, H5P_DEFAULT);
      if (dsets[d] < 0) {
        fprintf(stderr, "Error: H5Dcreate2 failed for '%s' in '%s'.\n", dataset_names[d], filename);
        exit(EXIT_FAILURE);
      } // END IF: H5Dcreate2 failed
      hid_t attr_id = H5Acreate2(dsets[d], "Legend", str_type, attr_space, H5P_DEFAULT, H5P_DEFAULT);
      if (attr_id < 0 || H5Awrite(attr_id, str_type, legend_ptrs) < 0 || H5Aclose(attr_id) < 0) {
        fprintf(stderr, "Error: Legend attribute write failed for '%s'.\n", dataset_names[d]);
        exit(EXIT_FAILURE);
      } // END IF: Legend attribute write failed
    } // END LOOP: create 30 datasets

    H5Sclose(attr_space);
    BHAH_FREE(legend_ptrs);
    BHAH_FREE(legend_buf);
    H5Tclose(str_type);
    H5Pclose(dcpl);
    H5Sclose(fspace_init);
    n_keep = 0;
  } else {
    file_id = H5Fopen(filename, H5F_ACC_RDWR, H5P_DEFAULT);
    if (file_id < 0) {
      fprintf(stderr, "Error: H5Fopen failed for '%s'.\n", filename);
      exit(EXIT_FAILURE);
    } // END IF: H5Fopen failed

    hsize_t existing_rows[BHAH_CCE_NUM_DATASETS];
    hsize_t n_min = 0;
    for (int d = 0; d < BHAH_CCE_NUM_DATASETS; d++) {
      dsets[d] = H5Dopen2(file_id, dataset_names[d], H5P_DEFAULT);
      if (dsets[d] < 0) {
        fprintf(stderr, "Error: missing dataset '%s' on restart in '%s'.\n", dataset_names[d], filename);
        exit(EXIT_FAILURE);
      } // END IF: dataset missing on restart
      hid_t sp_id = H5Dget_space(dsets[d]);
      hsize_t cur_dims[2] = {0, 0};
      const int ndims = H5Sget_simple_extent_ndims(sp_id);
      if (ndims != 2 || H5Sget_simple_extent_dims(sp_id, cur_dims, NULL) < 0 || cur_dims[1] != n_cols) {
        fprintf(stderr, "Error: dataset '%s' shape mismatch in '%s' (expected N_cols=%llu, got ndims=%d, cols=%llu).\n", dataset_names[d], filename,
                (unsigned long long)n_cols, ndims, (unsigned long long)cur_dims[1]);
        H5Sclose(sp_id);
        exit(EXIT_FAILURE);
      } // END IF: dataset shape mismatch
      H5Sclose(sp_id);
      existing_rows[d] = cur_dims[0];
      if (d == 0 || cur_dims[0] < n_min)
        n_min = cur_dims[0];
    } // END LOOP: inspect all 30 datasets

    n_keep = 0;
    if (n_min > 0) {
      double *time_col = NULL;
      BHAH_MALLOC(time_col, ((size_t)n_min) * sizeof(double));
      if (time_col == NULL) {
        fprintf(stderr, "Error: time_col allocation failed in cce_write_metric_nodal_h5.\n");
        exit(EXIT_FAILURE);
      } // END IF: time_col allocation failed
      hid_t lapse_space = H5Dget_space(dsets[lapse_dataset_idx]);
      const hsize_t start_t[2] = {0, 0};
      const hsize_t count_t[2] = {n_min, 1};
      const hsize_t mem_t_dims[1] = {n_min};
      hid_t mem_t_space = H5Screate_simple(1, mem_t_dims, NULL);
      if (H5Sselect_hyperslab(lapse_space, H5S_SELECT_SET, start_t, NULL, count_t, NULL) < 0 ||
          H5Dread(dsets[lapse_dataset_idx], H5T_NATIVE_DOUBLE, mem_t_space, lapse_space, H5P_DEFAULT, time_col) < 0) {
        fprintf(stderr, "Error: failed reading timestamps from '/Lapse.dat' in '%s'.\n", filename);
        exit(EXIT_FAILURE);
      } // END IF: Lapse timestamp read failed
      H5Sclose(mem_t_space);
      H5Sclose(lapse_space);

      // Relative tolerance for matching stored times to curr_time: far above roundoff
      // in the time coordinate, far below any timestep.
      const double time_tol = 1e-12 * fmax(1.0, fabs(curr_time));
      while (n_keep < n_min && time_col[n_keep] < curr_time - time_tol)
        n_keep++;
      BHAH_FREE(time_col);
    } // END IF: compute n_keep

    for (int d = 0; d < BHAH_CCE_NUM_DATASETS; d++) {
      if (existing_rows[d] != n_keep) {
        const hsize_t trunc_dims[2] = {n_keep, n_cols};
        if (H5Dset_extent(dsets[d], trunc_dims) < 0) {
          fprintf(stderr, "Error: H5Dset_extent truncation failed for '%s' in '%s'.\n", dataset_names[d], filename);
          exit(EXIT_FAILURE);
        } // END IF: truncation failed
      } // END IF: truncate misaligned dataset
    } // END LOOP: synchronize 30 datasets
  } // END ELSE: open existing HDF5 file

  const hsize_t new_dims[2] = {n_keep + 1, n_cols};
  const hsize_t row_start[2] = {n_keep, 0};
  const hsize_t row_count[2] = {1, n_cols};
  const hsize_t mem_row_dims[1] = {n_cols};
  hid_t mem_row_space = H5Screate_simple(1, mem_row_dims, NULL);
  if (mem_row_space < 0) {
    fprintf(stderr, "Error: H5Screate_simple failed for output row.\n");
    exit(EXIT_FAILURE);
  } // END IF: row dataspace creation failed

  for (int d = 0; d < BHAH_CCE_NUM_DATASETS; d++) {
    if (H5Dset_extent(dsets[d], new_dims) < 0) {
      fprintf(stderr, "Error: H5Dset_extent append failed for '%s' in '%s'.\n", dataset_names[d], filename);
      exit(EXIT_FAILURE);
    } // END IF: append extent failed
    hid_t fspace = H5Dget_space(dsets[d]);
    if (fspace < 0 || H5Sselect_hyperslab(fspace, H5S_SELECT_SET, row_start, NULL, row_count, NULL) < 0 ||
        H5Dwrite(dsets[d], H5T_NATIVE_DOUBLE, mem_row_space, fspace, H5P_DEFAULT, rows_30[d]) < 0 || H5Sclose(fspace) < 0 || H5Dclose(dsets[d]) < 0) {
      fprintf(stderr, "Error: H5Dwrite failed for '%s' in '%s'.\n", dataset_names[d], filename);
      exit(EXIT_FAILURE);
    } // END IF: row write failed
  } // END LOOP: write 30 rows

  H5Sclose(mem_row_space);
  if (H5Fflush(file_id, H5F_SCOPE_GLOBAL) < 0 || H5Fclose(file_id) < 0) {
    fprintf(stderr, "Error: H5Fflush/H5Fclose failed for '%s'.\n", filename);
    exit(EXIT_FAILURE);
  } // END IF: flush or close failed
} // END FUNCTION: cce_write_metric_nodal_h5

/**
 * Write SpECTRE MetricNodal worldtube metric data to HDF5 on scheduled CCE output steps.
 *
 * 1. Return unless this is a cce_output_every output step; check the runtime parameters.
 * 2. Recompute rhs_gfs at the current time with the evolution's right-hand-side calls and
 *    boundary conditions.
 * 3. Compute the Gauss-Legendre collocation points on the unit sphere.
 * 4. For each extraction radius: interpolate the native fields and right-hand sides to the
 *    sphere, transform them to Cartesian 3+1 quantities and their time derivatives, take
 *    radial derivatives by centered finite differences over 2*fd_half_width + 1 concentric
 *    shells, check the metric, and append one row to each of the 30 datasets.
 *
 * @pre commondata->NUMGRIDS == 1.
 * @pre Curvilinear and axisymmetric runs use Cart_origin == (0, 0, 0) and an even number,
 *      at least 2, of azimuthal grid points when the grid contains a symmetry axis.
 * @pre Every extraction radius and its 2*fd_half_width + 1 radial finite-difference shells
 *      lie strictly inside the grid interior.
 *
 * @param[in,out] commondata Global simulation metadata and CCE runtime parameters.
 * @param[in,out] griddata Host per-grid parameters, gridfunctions, and boundary structures.
 */
void cce_worldtube_data_output(commondata_struct *restrict commondata, griddata_struct *restrict griddata) {
  // Step 1: Return on non-output steps; check the runtime parameters.
  const REAL currtime = commondata->time;
  const REAL currdt = commondata->dt;
  const REAL cce_outevery = commondata->cce_output_every;
  const int num_radii = commondata->num_cce_extraction_radii;
  if (cce_outevery <= (REAL)0.0 || num_radii == 0)
    return;
  if (fabs(round(currtime / cce_outevery) * cce_outevery - currtime) >= 0.5 * currdt)
    return;

  const int l_max = commondata->cce_l_max;
  if (commondata->NUMGRIDS != 1) {
    fprintf(stderr, "Error: cce_worldtube_data_output requires NUMGRIDS == 1 (got %d).\n", commondata->NUMGRIDS);
    exit(EXIT_FAILURE);
  } // END IF: NUMGRIDS != 1
  if (l_max < 0) {
    fprintf(stderr, "Error: cce_l_max must be >= 0 (got %d).\n", l_max);
    exit(EXIT_FAILURE);
  } // END IF: negative cce_l_max
  const int max_num_radii = 8; // length of list_of_cce_extraction_radii
  if (num_radii < 0 || num_radii > max_num_radii) {
    fprintf(stderr, "Error: num_cce_extraction_radii=%d out of range [0, %d].\n", num_radii, max_num_radii);
    exit(EXIT_FAILURE);
  } // END IF: radii count out of range

  // Step 2: Recompute rhs_gfs at the current time with the evolution's right-hand-side
  //         calls and boundary conditions.
  const int grid = 0;
  const params_struct *restrict params = &griddata[grid].params;
  const rfm_struct *restrict rfmstruct = griddata[grid].rfmstruct;
  const bc_struct *restrict bcstruct = &griddata[grid].bcstruct;
  REAL *restrict y_n_gfs = griddata[grid].gridfuncs.y_n_gfs;
  REAL *restrict auxevol_gfs = griddata[grid].gridfuncs.auxevol_gfs;
  const size_t Nxx_plus_2NGHOSTS_tot =
      ((size_t)params->Nxx_plus_2NGHOSTS0) * ((size_t)params->Nxx_plus_2NGHOSTS1) * ((size_t)params->Nxx_plus_2NGHOSTS2);
  REAL *restrict rhs_gfs = NULL;
  BHAH_MALLOC(rhs_gfs, ((size_t)NUM_EVOL_GFS) * Nxx_plus_2NGHOSTS_tot * sizeof(REAL));
  if (rhs_gfs == NULL) {
    fprintf(stderr, "Error: rhs_gfs allocation failed in cce_worldtube_data_output.\n");
    exit(EXIT_FAILURE);
  } // END IF: rhs_gfs allocation failed
  Ricci_eval(params, rfmstruct, y_n_gfs, auxevol_gfs);
  rhs_eval(commondata, params, rfmstruct, auxevol_gfs, y_n_gfs, rhs_gfs);
  if (strncmp(commondata->outer_bc_type, "radiation", 50) == 0)
    apply_bcs_outerradiation_and_inner(commondata, params, bcstruct, griddata[grid].xx, gridfunctions_wavespeed, gridfunctions_f_infinity, y_n_gfs,
                                       rhs_gfs);

  if (strncmp(commondata->outer_bc_type, "extrapolation", 50) == 0)
    apply_bcs_outerextrap_and_inner(commondata, params, bcstruct, rhs_gfs);

  // Step 3: Collocation grid and per-shell scratch buffers.
  const int fd_half_width = 4;
  const int num_offcenter_shells = 2 * fd_half_width;
  static const double cce_fd_weights[9] = {3.57142857142857132e-03,  -3.80952380952380987e-02, 2.00000000000000011e-01,
                                           -8.00000000000000044e-01, 0.00000000000000000e+00,  8.00000000000000044e-01,
                                           -2.00000000000000011e-01, 3.80952380952380987e-02,  -3.57142857142857132e-03};
  static const int cce_11_gfs[11] = {
      HDD00GF, HDD01GF, HDD02GF, HDD11GF, HDD12GF, HDD22GF, CFGF, VETU0GF, VETU1GF, VETU2GF, ALPHAGF,
  };

  const int n_theta = l_max + 1;
  const int n_phi = 2 * l_max + 1;
  const int n_pts = n_theta * n_phi;
  const int n_off_pts = num_offcenter_shells * n_pts;
  const int n_cols = 1 + n_pts;

  double *rhat_xyz = NULL;
  REAL(*dst_xx_center)[3] = NULL;
  REAL(*dst_xx_off)[3] = NULL;
  REAL *interp_y_center_slab = NULL;
  REAL *interp_rhs_center_slab = NULL;
  REAL *interp_y_off_slab = NULL;
  double *rows_slab = NULL;

  BHAH_MALLOC(rhat_xyz, ((size_t)(3 * n_pts)) * sizeof(double));
  BHAH_MALLOC(dst_xx_center, ((size_t)n_pts) * sizeof(*dst_xx_center));
  BHAH_MALLOC(dst_xx_off, ((size_t)n_off_pts) * sizeof(*dst_xx_off));
  BHAH_MALLOC(interp_y_center_slab, ((size_t)(11 * n_pts)) * sizeof(REAL));
  BHAH_MALLOC(interp_rhs_center_slab, ((size_t)(11 * n_pts)) * sizeof(REAL));
  BHAH_MALLOC(interp_y_off_slab, ((size_t)(11 * n_off_pts)) * sizeof(REAL));
  BHAH_MALLOC(rows_slab, ((size_t)(BHAH_CCE_NUM_DATASETS * n_cols)) * sizeof(double));
  if (rhat_xyz == NULL || dst_xx_center == NULL || dst_xx_off == NULL || interp_y_center_slab == NULL || interp_rhs_center_slab == NULL ||
      interp_y_off_slab == NULL || rows_slab == NULL) {
    fprintf(stderr, "Error: CCE scratch buffer allocation failed.\n");
    exit(EXIT_FAILURE);
  } // END IF: scratch allocation failed

  cce_compute_collocation_grid(l_max, rhat_xyz);

  const REAL *src_y_ptrs[11];
  const REAL *src_rhs_ptrs[11];
  REAL *dst_y_center[11];
  REAL *dst_rhs_center[11];
  REAL *dst_y_off[11];
  for (int g = 0; g < 11; g++) {
    const size_t gf_offset = ((size_t)cce_11_gfs[g]) * Nxx_plus_2NGHOSTS_tot;
    src_y_ptrs[g] = y_n_gfs + gf_offset;
    src_rhs_ptrs[g] = rhs_gfs + gf_offset;
    dst_y_center[g] = interp_y_center_slab + ((size_t)g) * ((size_t)n_pts);
    dst_rhs_center[g] = interp_rhs_center_slab + ((size_t)g) * ((size_t)n_pts);
    dst_y_off[g] = interp_y_off_slab + ((size_t)g) * ((size_t)n_off_pts);
  } // END LOOP: set 11-GF pointer tables

  double *rows_30_mut[BHAH_CCE_NUM_DATASETS];
  const double *rows_30[BHAH_CCE_NUM_DATASETS];
  for (int d = 0; d < BHAH_CCE_NUM_DATASETS; d++) {
    rows_30_mut[d] = rows_slab + ((size_t)d) * ((size_t)n_cols);
    rows_30[d] = rows_30_mut[d];
  } // END LOOP: set 30-row pointer table

  const double inv_dxx[3] = {1.0 / params->dxx0, 1.0 / params->dxx1, 1.0 / params->dxx2};

  // Step 4: Loop over extraction radii.
  for (int r_idx = 0; r_idx < num_radii; r_idx++) {
    const double R_ext = commondata->list_of_cce_extraction_radii[r_idx];
    for (int d = 0; d < BHAH_CCE_NUM_DATASETS; d++)
      rows_30_mut[d][0] = currtime;

    // Step 4a: Map center shell (k = 0) Cartesian coordinates to reference-metric coordinates.
    for (int p = 0; p < n_pts; p++) {
      const REAL xCart[3] = {
          R_ext * rhat_xyz[3 * p + 0],
          R_ext * rhat_xyz[3 * p + 1],
          R_ext * rhat_xyz[3 * p + 2],
      };
      int i0i1i2[3];
      Cart_to_xx_and_nearest_i0i1i2_assume_valid(params, xCart, dst_xx_center[p], i0i1i2);
    } // END LOOP: map center shell points

    // Step 4b: Batch-interpolate 11 y_n_gfs and 11 rhs_gfs on center shell.
    const int err_y0 = interpolation_3d_general__uniform_src_grid(NGHOSTS, params->dxx0, params->dxx1, params->dxx2, params->Nxx_plus_2NGHOSTS0,
                                                                  params->Nxx_plus_2NGHOSTS1, params->Nxx_plus_2NGHOSTS2, 11, griddata[grid].xx,
                                                                  src_y_ptrs, n_pts, dst_xx_center, dst_y_center);
    const int err_rhs0 = interpolation_3d_general__uniform_src_grid(NGHOSTS, params->dxx0, params->dxx1, params->dxx2, params->Nxx_plus_2NGHOSTS0,
                                                                    params->Nxx_plus_2NGHOSTS1, params->Nxx_plus_2NGHOSTS2, 11, griddata[grid].xx,
                                                                    src_rhs_ptrs, n_pts, dst_xx_center, dst_rhs_center);
    if (err_y0 != 0 || err_rhs0 != 0) {
      fprintf(stderr, "Error: center-shell 3D interpolation failed at R_ext=%.6g (err_y=%d, err_rhs=%d).\n", R_ext, err_y0, err_rhs0);
      exit(EXIT_FAILURE);
    } // END IF: center-shell interpolation failed

    // Step 4c: Pointwise Cartesian metric and time-derivative transform, and the local
    //          radial grid spacing dr_local from the inverse Jacobian.
    double dr_fd = 0.0;
    for (int p = 0; p < n_pts; p++) {
      REAL bssn_11[11];
      REAL rhs_11[11];
      for (int g = 0; g < 11; g++) {
        bssn_11[g] = dst_y_center[g][p];
        rhs_11[g] = dst_rhs_center[g][p];
      } // END LOOP: gather 11 center fields
      REAL cart_10[10];
      REAL dt_cart_10[10];
      REAL J_inv[9];
      cce_rfm_to_Cart_metric_single_point(params, dst_xx_center[p], bssn_11, rhs_11, cart_10, dt_cart_10, J_inv);
      for (int c = 0; c < 10; c++) {
        rows_30_mut[val_slot[c]][1 + p] = cart_10[c];
        rows_30_mut[dt_slot[c]][1 + p] = dt_cart_10[c];
        rows_30_mut[dr_slot[c]][1 + p] = 0.0;
      } // END LOOP: store center values and dt

      const double rx = rhat_xyz[3 * p + 0];
      const double ry = rhat_xyz[3 * p + 1];
      const double rz = rhat_xyz[3 * p + 2];
      double sum_sq = 0.0;
      for (int a = 0; a < 3; a++) {
        const double dxi_dr = rx * J_inv[3 * a + 0] + ry * J_inv[3 * a + 1] + rz * J_inv[3 * a + 2];
        const double scaled = dxi_dr * inv_dxx[a];
        sum_sq += scaled * scaled;
      } // END LOOP: Jacobian radial spacing
      const double dr_local = 1.0 / sqrt(sum_sq);
      if (dr_local > dr_fd)
        dr_fd = dr_local;
    } // END LOOP: center-shell pointwise transform

    // Step 4d: Map and batch-interpolate the 2*fd_half_width off-center shells.
    int shell_idx = 0;
    for (int k = -fd_half_width; k <= fd_half_width; k++) {
      if (k == 0)
        continue;
      const double r_shell = R_ext + ((double)k) * dr_fd;
      for (int p = 0; p < n_pts; p++) {
        const int off_pt = shell_idx * n_pts + p;
        const REAL xCart[3] = {
            r_shell * rhat_xyz[3 * p + 0],
            r_shell * rhat_xyz[3 * p + 1],
            r_shell * rhat_xyz[3 * p + 2],
        };
        int i0i1i2[3];
        Cart_to_xx_and_nearest_i0i1i2_assume_valid(params, xCart, dst_xx_off[off_pt], i0i1i2);
      } // END LOOP: map off-center shell points
      shell_idx++;
    } // END LOOP: build off-center shells

    const int err_yoff = interpolation_3d_general__uniform_src_grid(NGHOSTS, params->dxx0, params->dxx1, params->dxx2, params->Nxx_plus_2NGHOSTS0,
                                                                    params->Nxx_plus_2NGHOSTS1, params->Nxx_plus_2NGHOSTS2, 11, griddata[grid].xx,
                                                                    src_y_ptrs, n_off_pts, dst_xx_off, dst_y_off);
    if (err_yoff != 0) {
      fprintf(stderr, "Error: off-center-shell 3D interpolation failed at R_ext=%.6g (err=%d).\n", R_ext, err_yoff);
      exit(EXIT_FAILURE);
    } // END IF: off-center interpolation failed

    // Step 4e: Accumulate the centered radial finite-difference derivatives.
    const double inv_dr_fd = 1.0 / dr_fd;
    shell_idx = 0;
    for (int k = -fd_half_width; k <= fd_half_width; k++) {
      if (k == 0)
        continue;
      const double w_k = cce_fd_weights[k + fd_half_width] * inv_dr_fd;
      for (int p = 0; p < n_pts; p++) {
        const int off_pt = shell_idx * n_pts + p;
        REAL bssn_11[11];
        for (int g = 0; g < 11; g++)
          bssn_11[g] = dst_y_off[g][off_pt];
        REAL cart_10[10];
        cce_rfm_to_Cart_metric_single_point(params, dst_xx_off[off_pt], bssn_11, NULL, cart_10, NULL, NULL);
        for (int c = 0; c < 10; c++)
          rows_30_mut[dr_slot[c]][1 + p] += w_k * cart_10[c];
      } // END LOOP: accumulate radial FD shell
      shell_idx++;
    } // END LOOP: accumulate radial FD derivative

    // Step 4f: Check finiteness, a positive-definite spatial metric with positive lapse,
    //          and a timelike worldtube (g^rr > 0).
    for (int p = 0; p < n_pts; p++) {
      for (int d = 0; d < BHAH_CCE_NUM_DATASETS; d++) {
        if (!isfinite(rows_30_mut[d][1 + p])) {
          fprintf(stderr, "Error: non-finite CCE output (dataset=%d, pt=%d, R_ext=%.6g, t=%.6g).\n", d, p, R_ext, currtime);
          exit(EXIT_FAILURE);
        } // END IF: non-finite output value
      } // END LOOP: check 30 datasets finite

      const double gxx = rows_30_mut[val_slot[0]][1 + p];
      const double gxy = rows_30_mut[val_slot[1]][1 + p];
      const double gxz = rows_30_mut[val_slot[2]][1 + p];
      const double gyy = rows_30_mut[val_slot[3]][1 + p];
      const double gyz = rows_30_mut[val_slot[4]][1 + p];
      const double gzz = rows_30_mut[val_slot[5]][1 + p];
      const double bx = rows_30_mut[val_slot[6]][1 + p];
      const double by = rows_30_mut[val_slot[7]][1 + p];
      const double bz = rows_30_mut[val_slot[8]][1 + p];
      const double alp = rows_30_mut[val_slot[9]][1 + p];

      const double minor2 = gxx * gyy - gxy * gxy;
      const double c_xx = gyy * gzz - gyz * gyz;
      const double c_xy = gxz * gyz - gxy * gzz;
      const double c_xz = gxy * gyz - gxz * gyy;
      const double c_yy = gxx * gzz - gxz * gxz;
      const double c_yz = gxy * gxz - gxx * gyz;
      const double c_zz = minor2;
      const double detg = gxx * c_xx + gxy * c_xy + gxz * c_xz;

      const char *failed_test = NULL;
      double g4U_rr = 0.0;
      if (!(alp > 0.0)) {
        failed_test = "alpha > 0";
      } else if (!(gxx > 0.0)) {
        failed_test = "gxx > 0";
      } else if (!(minor2 > 0.0)) {
        failed_test = "gxx*gyy - gxy^2 > 0";
      } else if (!(detg > 0.0)) {
        failed_test = "det(gamma) > 0";
      } else {
        const double rx = rhat_xyz[3 * p + 0];
        const double ry = rhat_xyz[3 * p + 1];
        const double rz = rhat_xyz[3 * p + 2];
        const double inv_detg = 1.0 / detg;
        const double gamU_rr =
            inv_detg * (c_xx * rx * rx + c_yy * ry * ry + c_zz * rz * rz + 2.0 * (c_xy * rx * ry + c_xz * rx * rz + c_yz * ry * rz));
        const double beta_r = bx * rx + by * ry + bz * rz;
        g4U_rr = gamU_rr - (beta_r * beta_r) / (alp * alp);
        if (!(g4U_rr > 0.0))
          failed_test = "g^rr > 0";
      } // END ELSE: evaluate worldtube normal g^rr
      if (failed_test != NULL) {
        fprintf(stderr,
                "Error: CCE worldtube metric fails %s at R_ext=%.6g, t=%.6g, pt=%d "
                "(alpha=%.6g, gxx=%.6g, minor2=%.6g, detg=%.6g, g^rr=%.6g).\n",
                failed_test, R_ext, currtime, p, alp, gxx, minor2, detg, g4U_rr);
        exit(EXIT_FAILURE);
      } // END IF: invalid worldtube metric
    } // END LOOP: validate worldtube metric

    // Step 4g: Append one MetricNodal row; on restart the writer first truncates all 30
    //          datasets to the rows written before the current time.
    char filename[256];
    const double r_round = round(R_ext);
    // Radii within 1e-9 of an integer (parfile roundoff) use the integer file-name form.
    if (fabs(R_ext - r_round) < 1e-9) {
      snprintf(filename, sizeof(filename), "BHaH_CCE_MetricNodal_conv_factor%.2f_R%04d.h5", commondata->convergence_factor, (int)r_round);
    } else {
      snprintf(filename, sizeof(filename), "BHaH_CCE_MetricNodal_conv_factor%.2f_R%09.4f.h5", commondata->convergence_factor, R_ext);
    } // END ELSE: non-integer extraction radius
    const int is_fresh_start = (commondata->nn == 0) ? 1 : 0;
    cce_write_metric_nodal_h5(filename, is_fresh_start, l_max, currtime, rows_30);
  } // END LOOP: over CCE extraction radii

  BHAH_FREE(rows_slab);
  BHAH_FREE(interp_y_off_slab);
  BHAH_FREE(interp_rhs_center_slab);
  BHAH_FREE(interp_y_center_slab);
  BHAH_FREE(dst_xx_off);
  BHAH_FREE(dst_xx_center);
  BHAH_FREE(rhat_xyz);
  BHAH_FREE(rhs_gfs);
} // END FUNCTION: cce_worldtube_data_output
