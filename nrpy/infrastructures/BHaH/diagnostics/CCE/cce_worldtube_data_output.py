# nrpy/infrastructures/BHaH/diagnostics/CCE/cce_worldtube_data_output.py
"""
Register the BHaH CCE worldtube metric diagnostic C function and its CodeParameters.

On scheduled CCE output steps, the generated C function
``cce_worldtube_data_output(commondata, griddata)`` recomputes the same-slice
BSSN/fCCZ4 right-hand sides ``rhs_gfs`` (including Slow-Start Lapse refresh
when enabled), populates both outer and inner boundary ghost zones of
``rhs_gfs`` via BHaH's existing evolution boundary conditions, batch-interpolates
the 11 native rescaled curvilinear fields (``hDD00..22``, ``cf``, ``vetU0..2``,
``alpha``) from ``y_n_gfs`` and ``rhs_gfs`` using NRPy's existing
``interpolation_3d_general__uniform_src_grid``, transforms pointwise to Cartesian
3+1 ADM metric quantities and exact coordinate time derivatives, evaluates
centered radial finite differences across ``2*s + 1`` concentric shells, checks
finiteness, Lorentzian signature, and worldtube timelikeness (``g^{rr} > 0``),
and writes SpECTRE's 30-dataset Cartesian ``MetricNodal`` HDF5 file in
``phi``-varies-fastest Gauss-Legendre collocation order.

Neither Bondi-Sachs worldtube variables nor BMS-frame quantities are computed
or emitted by BHaH.

Author: Zachariah B. Etienne
        zachetie **at** gmail **dot* com
"""

from typing import List, Optional

import sympy as sp

import nrpy.c_function as cfc
import nrpy.params as par

_MAX_CCE_EXTRACTION_RADII = 8


def register_CFunction_cce_worldtube_data_output(
    enable_rfm_precompute: bool,
    enable_RbarDD_gridfunctions: bool,
    enable_SSL: bool,
    enable_hDDdD_gridfunctions: bool = False,
    fd_order: Optional[int] = None,
    default_cce_out_every: float = 0.5,
    default_cce_l_max: int = 16,
    default_cce_extraction_radii: Optional[List[float]] = None,
) -> None:
    """
    Register the synchronous CCE worldtube metric output C function and its CodeParameters.

    This function is the sole registrar of ``cce_output_every``, ``cce_l_max``,
    ``num_cce_extraction_radii``, and ``list_of_cce_extraction_radii`` (fixed
    ``REAL[8]`` capacity with ``add_to_set_CodeParameters_h=False``). It omits
    parallel-codegen wrapping and validates all flags, ``fp_type == "double"``,
    and ``parallelization != "cuda"`` eagerly at entry.

    :param enable_rfm_precompute: Whether the generated project uses reference-metric precomputation.
    :param enable_RbarDD_gridfunctions: Whether the generated project registers Ricci_eval.
    :param enable_SSL: Whether Slow-Start Lapse fields exist in commondata_struct.
    :param enable_hDDdD_gridfunctions: Whether hDDdD_eval and 5-arg Ricci_eval are active.
    :param fd_order: Even radial finite-difference order (defaults to global finite_difference::fd_order).
    :param default_cce_out_every: Default runtime output cadence (<= 0 disables CCE output).
    :param default_cce_l_max: Default maximum spherical-harmonic degree l_max (>= 4).
    :param default_cce_extraction_radii: Optional default extraction radii (1..8 positive values).
    :raises ValueError: If any argument, parallelization, precision, or flag combination is invalid.

    Doctests:
    >>> import nrpy.grid as gri
    >>> from nrpy.helpers.generic import clang_format, validate_strings
    >>> saved_cfcs = dict(cfc.CFunction_dict)
    >>> saved_code_params = dict(par.glb_code_params_dict)
    >>> saved_params = {k: v.value for k, v in par.glb_params_dict.items()}
    >>> saved_gfs = dict(gri.glb_gridfcs_dict)
    >>> try:
    ...     _ = __import__("nrpy.finite_difference")
    ...     par.set_parval_from_str("parallelization", "openmp")
    ...     par.set_parval_from_str("fp_type", "double")
    ...     par.set_parval_from_str("finite_difference::fd_order", 8)
    ...     # Verify zero import-time CCE CodeParameter registration.
    ...     assert "cce_output_every" not in par.glb_code_params_dict
    ...     # Verify eager ValueError guards.
    ...     par.set_parval_from_str("parallelization", "cuda")
    ...     try:
    ...         register_CFunction_cce_worldtube_data_output(True, True, True)
    ...         raise AssertionError("Expected ValueError for cuda")
    ...     except ValueError:
    ...         pass
    ...     par.set_parval_from_str("parallelization", "openmp")
    ...     par.set_parval_from_str("fp_type", "float")
    ...     try:
    ...         register_CFunction_cce_worldtube_data_output(True, True, True)
    ...         raise AssertionError("Expected ValueError for float")
    ...     except ValueError:
    ...         pass
    ...     par.set_parval_from_str("fp_type", "double")
    ...     for bad_args in (
    ...         (False, True, False, False, None),
    ...         (True, False, False, True, None),
    ...         (True, True, False, False, 3),
    ...         (True, True, False, False, 10),
    ...     ):
    ...         try:
    ...             register_CFunction_cce_worldtube_data_output(*bad_args)
    ...             raise AssertionError(f"Expected ValueError for {bad_args}")
    ...         except ValueError:
    ...             pass
    ...     # Validate all codegen branches with validate_strings (no fragment assertions).
    ...     branch_cases = [
    ...         ("rfm1_ricci1_ssl1_hDD0_fd8", True, True, True, False, None),
    ...         ("rfm1_ricci1_ssl0_hDD1_fd4", True, True, False, True, 4),
    ...         ("rfm0_ricci0_ssl0_hDD0_fd8", False, False, False, False, None),
    ...     ]
    ...     for tag, rfm_p, rbar, ssl, hdd, fdo in branch_cases:
    ...         cfc.CFunction_dict.clear()
    ...         par.glb_code_params_dict.clear()
    ...         register_CFunction_cce_worldtube_data_output(
    ...             enable_rfm_precompute=rfm_p,
    ...             enable_RbarDD_gridfunctions=rbar,
    ...             enable_SSL=ssl,
    ...             enable_hDDdD_gridfunctions=hdd,
    ...             fd_order=fdo,
    ...         )
    ...         generated_str = clang_format(
    ...             cfc.CFunction_dict["cce_worldtube_data_output"].full_function
    ...         )
    ...         validate_strings(generated_str, f"cce_worldtube_data_output__{tag}", file_ext="c")
    ... finally:
    ...     cfc.CFunction_dict.clear()
    ...     cfc.CFunction_dict.update(saved_cfcs)
    ...     par.glb_code_params_dict.clear()
    ...     par.glb_code_params_dict.update(saved_code_params)
    ...     for k, v in saved_params.items():
    ...         par.set_parval_from_str(k, v)
    ...     gri.glb_gridfcs_dict.clear()
    ...     gri.glb_gridfcs_dict.update(saved_gfs)
    """
    # Step 1: Validate flags, precision, parallelization, FD order, and default radii.
    bool_args = {
        "enable_rfm_precompute": enable_rfm_precompute,
        "enable_RbarDD_gridfunctions": enable_RbarDD_gridfunctions,
        "enable_SSL": enable_SSL,
        "enable_hDDdD_gridfunctions": enable_hDDdD_gridfunctions,
    }
    for arg_name, arg_val in bool_args.items():
        if not isinstance(arg_val, bool):
            raise ValueError(
                f"{arg_name} must be a bool, got {type(arg_val).__name__}."
            )

    if isinstance(default_cce_l_max, bool) or not isinstance(default_cce_l_max, int):
        raise ValueError(
            f"default_cce_l_max must be an int, got {type(default_cce_l_max).__name__}."
        )
    if default_cce_l_max < 4:
        raise ValueError(f"default_cce_l_max must be >= 4, got {default_cce_l_max}.")

    if isinstance(default_cce_out_every, bool) or not isinstance(
        default_cce_out_every, (int, float)
    ):
        raise ValueError(
            "default_cce_out_every must be a real number, "
            f"got {type(default_cce_out_every).__name__}."
        )

    parallelization = str(par.parval_from_str("parallelization"))
    if parallelization == "cuda":
        raise ValueError(
            "BHaH CCE worldtube metric output currently supports only host/OpenMP "
            "builds (parallelization != 'cuda')."
        )
    fp_type = str(par.parval_from_str("fp_type"))
    if fp_type != "double":
        raise ValueError(
            f"BHaH CCE worldtube metric output requires fp_type == 'double' "
            f"(for AVX2 interpolation, <1e-15 quadrature, and H5T_NATIVE_DOUBLE), "
            f"got fp_type == '{fp_type}'."
        )

    if enable_RbarDD_gridfunctions and not enable_rfm_precompute:
        raise ValueError(
            "enable_RbarDD_gridfunctions=True requires enable_rfm_precompute=True "
            "because Ricci_eval unconditionally takes rfmstruct."
        )
    if enable_hDDdD_gridfunctions and not enable_RbarDD_gridfunctions:
        raise ValueError(
            "enable_hDDdD_gridfunctions=True requires enable_RbarDD_gridfunctions=True "
            "because hDDdD_eval and NUM_SCRATCH_GFS are only registered with Ricci_eval."
        )

    # Ensure finite_difference::fd_order is registered during standalone module execution.
    __import__("nrpy.finite_difference")
    max_fd_order = int(par.parval_from_str("finite_difference::fd_order"))
    if fd_order is None:
        active_fd_order = max_fd_order
    else:
        if isinstance(fd_order, bool) or not isinstance(fd_order, int):
            raise ValueError(
                f"fd_order must be an int or None, got {type(fd_order).__name__}."
            )
        active_fd_order = fd_order
    if (
        active_fd_order < 2
        or active_fd_order % 2 != 0
        or active_fd_order > max_fd_order
    ):
        raise ValueError(
            f"fd_order must be an even integer in [2, {max_fd_order}], "
            f"got {active_fd_order}."
        )

    radii = (
        [50.0, 75.0, 100.0]
        if default_cce_extraction_radii is None
        else [float(r) for r in default_cce_extraction_radii]
    )
    if not radii or len(radii) > _MAX_CCE_EXTRACTION_RADII:
        raise ValueError(
            f"default_cce_extraction_radii must have 1 to {_MAX_CCE_EXTRACTION_RADII} "
            f"entries, got {len(radii)}."
        )
    if any(r <= 0.0 for r in radii):
        raise ValueError(
            f"All default_cce_extraction_radii must be positive, got {radii}."
        )
    padded_radii = radii + [0.0] * (_MAX_CCE_EXTRACTION_RADII - len(radii))
    num_default_radii = len(radii)

    # Step 2: Register all four CCE CodeParameters (sole registrar; never at import time).
    _ = par.CodeParameter(
        "REAL",
        __name__,
        "cce_output_every",
        default_cce_out_every,
        commondata=True,
        add_to_parfile=True,
    )
    _ = par.CodeParameter(
        "int",
        __name__,
        "cce_l_max",
        default_cce_l_max,
        commondata=True,
        add_to_parfile=True,
    )
    _ = par.CodeParameter(
        "int",
        __name__,
        "num_cce_extraction_radii",
        num_default_radii,
        commondata=True,
        add_to_parfile=True,
    )
    _ = par.CodeParameter(
        f"REAL[{_MAX_CCE_EXTRACTION_RADII}]",
        __name__,
        "list_of_cce_extraction_radii",
        padded_radii,
        commondata=True,
        add_to_parfile=True,
        add_to_set_CodeParameters_h=False,
    )

    # Step 3: Compute exact centered radial finite-difference weights inlined via SymPy.
    half_width = active_fd_order // 2
    fd_weights_rat = sp.finite_diff_weights(
        1, list(range(-half_width, half_width + 1)), 0
    )[-1][-1]
    fd_weights_c = ", ".join(f"{float(w):.17e}" for w in fd_weights_rat)

    # Step 4: Assemble generation-time SSL, Ricci, hDDdD, and rhs_eval C snippets.
    ssl_block = (
        """
  // Refresh SSL_Gaussian_prefactor at commondata->time (required at t = 0 before MoL).
  commondata->SSL_Gaussian_prefactor =
      commondata->SSL_h * exp(-commondata->time * commondata->time /
                              (2.0 * commondata->SSL_sigma * commondata->SSL_sigma));
"""
        if enable_SSL
        else ""
    )

    if enable_RbarDD_gridfunctions and enable_hDDdD_gridfunctions:
        ricci_block = """
  REAL *restrict scratch_gfs = NULL;
  BHAH_MALLOC(scratch_gfs, ((size_t)NUM_SCRATCH_GFS) * Nxx_plus_2NGHOSTS_tot * sizeof(REAL));
  if (scratch_gfs == NULL) {
    fprintf(stderr, "Error: scratch_gfs allocation failed in cce_worldtube_data_output.\\n");
    BHAH_FREE(rhs_gfs);
    exit(EXIT_FAILURE);
  } // END IF: check scratch_gfs allocation
  hDDdD_eval(params, y_n_gfs, scratch_gfs);
  Ricci_eval(params, rfmstruct, y_n_gfs, scratch_gfs, auxevol_gfs);
  BHAH_FREE(scratch_gfs);
"""
    elif enable_RbarDD_gridfunctions:
        ricci_block = """
  Ricci_eval(params, rfmstruct, y_n_gfs, auxevol_gfs);
"""
    else:
        ricci_block = ""

    rfm_decl = (
        "const rfm_struct *restrict rfmstruct = griddata[grid].rfmstruct;"
        if enable_rfm_precompute
        else ""
    )
    rhs_coord_arg = (
        "rfmstruct"
        if enable_rfm_precompute
        else "griddata[grid].xx[0], griddata[grid].xx[1], griddata[grid].xx[2]"
    )

    includes = ["BHaH_defines.h", "BHaH_function_prototypes.h", "<hdf5.h>"]
    desc = r"""Output SpECTRE MetricNodal worldtube HDF5 metric quantities on scheduled CCE steps.

Preconditions:
- commondata->NUMGRIDS == 1 (Phase 1 single-grid scope).
- Curvilinear and axisymmetric single-grid runs use Cart_origin == (0, 0, 0) and
  even N_phi >= 2 along symmetry axes.
- Every extraction radius R_ext in list_of_cce_extraction_radii and its
  (2*s + 1) concentric radial FD shells lie strictly inside the grid interior.

@param[in,out] commondata Global simulation metadata and CCE runtime parameters.
@param[in,out] griddata Host per-grid parameters, gridfunctions, and boundary structures."""
    cfunc_type = "void"
    name = "cce_worldtube_data_output"
    params = (
        "commondata_struct *restrict commondata, griddata_struct *restrict griddata"
    )
    prefunc = rf"""
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif // M_PI

#define BHAH_CCE_MAX_RADII {_MAX_CCE_EXTRACTION_RADII}
#define BHAH_CCE_NUM_DATASETS 30

/**
 * Compute Gauss-Legendre polar and uniform azimuthal unit vectors on the CCE sphere.
 *
 * Uses double-precision Newton-Raphson root finding (< 1e-15) for the (l_max + 1)
 * Gauss-Legendre roots mu = cos(theta) sorted descending (ascending theta in (0, pi))
 * and uniform phi_j = 2*pi*j / (2*l_max + 1). Writes Cartesian unit normals in
 * SpECTRE's phi-varies-fastest (AngularOrdering::Cce / libsharp) ordering:
 * p = i_theta * (2 * l_max + 1) + i_phi.
 *
 * @param l_max Maximum spherical-harmonic degree (l_max >= 4).
 * @param[out] rhat_xyz Output array of length 3 * (l_max + 1) * (2 * l_max + 1).
 */
static void cce_compute_collocation_grid(const int l_max, double *restrict rhat_xyz) {{
  const int n_theta = l_max + 1;
  const int n_phi = 2 * l_max + 1;

  for (int i_th = 0; i_th < n_theta; i_th++) {{
    double mu = cos(M_PI * ((double)i_th + 0.75) / ((double)n_theta + 0.5));
    for (int iter = 0; iter < 64; iter++) {{
      double p_nm1 = 0.0;
      double p_n = 1.0;
      for (int k = 1; k <= n_theta; k++) {{
        const double p_nm2 = p_nm1;
        p_nm1 = p_n;
        p_n = (((double)(2 * k - 1)) * mu * p_nm1 - ((double)(k - 1)) * p_nm2) / ((double)k);
      }} // END LOOP: Legendre polynomial recurrence
      const double dp_n = ((double)n_theta) * (mu * p_n - p_nm1) / (mu * mu - 1.0);
      const double dmu = -p_n / dp_n;
      mu += dmu;
      if (fabs(dmu) < 1e-15)
        break;
    }} // END LOOP: Newton-Raphson root polish

    const double cos_th = mu;
    const double sin_th = sqrt(fmax(0.0, 1.0 - mu * mu));
    for (int i_ph = 0; i_ph < n_phi; i_ph++) {{
      const double phi = (2.0 * M_PI * ((double)i_ph)) / ((double)n_phi);
      const int p = i_th * n_phi + i_ph;
      rhat_xyz[3 * p + 0] = sin_th * cos(phi);
      rhat_xyz[3 * p + 1] = sin_th * sin(phi);
      rhat_xyz[3 * p + 2] = cos_th;
    }} // END LOOP: uniform azimuthal nodes
  }} // END LOOP: Gauss-Legendre polar nodes
}} // END FUNCTION: cce_compute_collocation_grid

/**
 * Create, truncate (on restart or crash recovery), and append one row to all 30 MetricNodal datasets.
 *
 * Emits SpECTRE's exact 30 root-level datasets (/gxx.dat .. /DtLapse.dat) with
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
static void cce_write_metric_nodal_h5(const char *restrict filename, const int is_fresh_start,
                                      const int l_max, const double curr_time,
                                      const double *const rows_30[BHAH_CCE_NUM_DATASETS]) {{
  static const char *const dataset_names[BHAH_CCE_NUM_DATASETS] = {{
      "/gxx.dat",    "/gxy.dat",    "/gxz.dat",    "/gyy.dat",    "/gyz.dat",    "/gzz.dat",
      "/Drgxx.dat",  "/Drgxy.dat",  "/Drgxz.dat",  "/Drgyy.dat",  "/Drgyz.dat",  "/Drgzz.dat",
      "/Dtgxx.dat",  "/Dtgxy.dat",  "/Dtgxz.dat",  "/Dtgyy.dat",  "/Dtgyz.dat",  "/Dtgzz.dat",
      "/Shiftx.dat", "/Shifty.dat", "/Shiftz.dat", "/DrShiftx.dat", "/DrShifty.dat", "/DrShiftz.dat",
      "/DtShiftx.dat", "/DtShifty.dat", "/DtShiftz.dat", "/Lapse.dat", "/DrLapse.dat", "/DtLapse.dat",
  }};
  const int lapse_dataset_idx = 27;
  const int n_theta = l_max + 1;
  const int n_phi = 2 * l_max + 1;
  const hsize_t n_cols = (hsize_t)(1 + n_theta * n_phi);

  int create_new = is_fresh_start;
  if (!create_new) {{
    FILE *fp_probe = fopen(filename, "rb");
    if (fp_probe == NULL) {{
      create_new = 1;
    }} else {{
      fclose(fp_probe);
    }} // END ELSE: probe existing HDF5 file
  }} // END IF: determine open mode

  hid_t file_id = -1;
  hid_t dsets[BHAH_CCE_NUM_DATASETS];
  for (int d = 0; d < BHAH_CCE_NUM_DATASETS; d++)
    dsets[d] = -1;

  hsize_t n_keep = 0;

  if (create_new) {{
    file_id = H5Fcreate(filename, H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    if (file_id < 0) {{
      fprintf(stderr, "Error: H5Fcreate failed for '%s'.\n", filename);
      exit(EXIT_FAILURE);
    }} // END IF: check H5Fcreate

    const hsize_t init_dims[2] = {{0, n_cols}};
    const hsize_t max_dims[2] = {{H5S_UNLIMITED, n_cols}};
    const hsize_t chunk_dims[2] = {{4, n_cols}};

    hid_t fspace_init = H5Screate_simple(2, init_dims, max_dims);
    hid_t dcpl = H5Pcreate(H5P_DATASET_CREATE);
    if (fspace_init < 0 || dcpl < 0 || H5Pset_chunk(dcpl, 2, chunk_dims) < 0) {{
      fprintf(stderr, "Error: HDF5 chunked dataset property setup failed for '%s'.\n", filename);
      exit(EXIT_FAILURE);
    }} // END IF: check chunk setup

    hid_t str_type = H5Tcopy(H5T_C_S1);
    if (str_type < 0 || H5Tset_size(str_type, H5T_VARIABLE) < 0 ||
        H5Tset_strpad(str_type, H5T_STR_NULLTERM) < 0 || H5Tset_cset(str_type, H5T_CSET_ASCII) < 0) {{
      fprintf(stderr, "Error: HDF5 variable-length ASCII Legend type setup failed.\n");
      exit(EXIT_FAILURE);
    }} // END IF: check Legend string type

    char *legend_buf = NULL;
    const char **legend_ptrs = NULL;
    const size_t label_stride = 32;
    BHAH_MALLOC(legend_buf, ((size_t)n_cols) * label_stride * sizeof(char));
    BHAH_MALLOC(legend_ptrs, ((size_t)n_cols) * sizeof(const char *));
    if (legend_buf == NULL || legend_ptrs == NULL) {{
      fprintf(stderr, "Error: Legend buffer allocation failed in cce_write_metric_nodal_h5.\n");
      exit(EXIT_FAILURE);
    }} // END IF: check Legend allocation

    snprintf(&legend_buf[0], label_stride, "time");
    legend_ptrs[0] = &legend_buf[0];
    for (int i_th = 0; i_th < n_theta; i_th++) {{
      for (int i_ph = 0; i_ph < n_phi; i_ph++) {{
        const size_t col = (size_t)(1 + i_th * n_phi + i_ph);
        snprintf(&legend_buf[col * label_stride], label_stride, "Theta_%d_Phi_%d", i_th, i_ph);
        legend_ptrs[col] = &legend_buf[col * label_stride];
      }} // END LOOP: Legend azimuthal labels
    }} // END LOOP: Legend polar labels

    const hsize_t attr_dims[1] = {{n_cols}};
    hid_t attr_space = H5Screate_simple(1, attr_dims, NULL);
    if (attr_space < 0) {{
      fprintf(stderr, "Error: H5Screate_simple failed for Legend attribute.\n");
      exit(EXIT_FAILURE);
    }} // END IF: check Legend space

    for (int d = 0; d < BHAH_CCE_NUM_DATASETS; d++) {{
      dsets[d] = H5Dcreate2(file_id, dataset_names[d], H5T_NATIVE_DOUBLE, fspace_init, H5P_DEFAULT, dcpl, H5P_DEFAULT);
      if (dsets[d] < 0) {{
        fprintf(stderr, "Error: H5Dcreate2 failed for '%s' in '%s'.\n", dataset_names[d], filename);
        exit(EXIT_FAILURE);
      }} // END IF: check H5Dcreate2
      hid_t attr_id = H5Acreate2(dsets[d], "Legend", str_type, attr_space, H5P_DEFAULT, H5P_DEFAULT);
      if (attr_id < 0 || H5Awrite(attr_id, str_type, legend_ptrs) < 0 || H5Aclose(attr_id) < 0) {{
        fprintf(stderr, "Error: Legend attribute write failed for '%s'.\n", dataset_names[d]);
        exit(EXIT_FAILURE);
      }} // END IF: check Legend write
    }} // END LOOP: create 30 datasets

    H5Sclose(attr_space);
    BHAH_FREE(legend_ptrs);
    BHAH_FREE(legend_buf);
    H5Tclose(str_type);
    H5Pclose(dcpl);
    H5Sclose(fspace_init);
    n_keep = 0;
  }} else {{
    file_id = H5Fopen(filename, H5F_ACC_RDWR, H5P_DEFAULT);
    if (file_id < 0) {{
      fprintf(stderr, "Error: H5Fopen failed for '%s'.\n", filename);
      exit(EXIT_FAILURE);
    }} // END IF: check H5Fopen

    hsize_t existing_rows[BHAH_CCE_NUM_DATASETS];
    hsize_t n_min = 0;
    for (int d = 0; d < BHAH_CCE_NUM_DATASETS; d++) {{
      dsets[d] = H5Dopen2(file_id, dataset_names[d], H5P_DEFAULT);
      if (dsets[d] < 0) {{
        fprintf(stderr, "Error: missing dataset '%s' on restart in '%s'.\n", dataset_names[d], filename);
        exit(EXIT_FAILURE);
      }} // END IF: check H5Dopen2
      hid_t sp_id = H5Dget_space(dsets[d]);
      hsize_t cur_dims[2] = {{0, 0}};
      const int ndims = H5Sget_simple_extent_ndims(sp_id);
      if (ndims != 2 || H5Sget_simple_extent_dims(sp_id, cur_dims, NULL) < 0 || cur_dims[1] != n_cols) {{
        fprintf(stderr, "Error: dataset '%s' shape mismatch in '%s' (expected N_cols=%llu, got ndims=%d, cols=%llu).\n",
                dataset_names[d], filename, (unsigned long long)n_cols, ndims, (unsigned long long)cur_dims[1]);
        H5Sclose(sp_id);
        exit(EXIT_FAILURE);
      }} // END IF: verify dataset shape
      H5Sclose(sp_id);
      existing_rows[d] = cur_dims[0];
      if (d == 0 || cur_dims[0] < n_min)
        n_min = cur_dims[0];
    }} // END LOOP: inspect all 30 datasets

    n_keep = 0;
    if (n_min > 0) {{
      double *time_col = NULL;
      BHAH_MALLOC(time_col, ((size_t)n_min) * sizeof(double));
      if (time_col == NULL) {{
        fprintf(stderr, "Error: time_col allocation failed in cce_write_metric_nodal_h5.\n");
        exit(EXIT_FAILURE);
      }} // END IF: check time_col allocation
      hid_t lapse_space = H5Dget_space(dsets[lapse_dataset_idx]);
      const hsize_t start_t[2] = {{0, 0}};
      const hsize_t count_t[2] = {{n_min, 1}};
      const hsize_t mem_t_dims[1] = {{n_min}};
      hid_t mem_t_space = H5Screate_simple(1, mem_t_dims, NULL);
      if (H5Sselect_hyperslab(lapse_space, H5S_SELECT_SET, start_t, NULL, count_t, NULL) < 0 ||
          H5Dread(dsets[lapse_dataset_idx], H5T_NATIVE_DOUBLE, mem_t_space, lapse_space, H5P_DEFAULT, time_col) < 0) {{
        fprintf(stderr, "Error: failed reading timestamps from '/Lapse.dat' in '%s'.\n", filename);
        exit(EXIT_FAILURE);
      }} // END IF: read Lapse timestamps
      H5Sclose(mem_t_space);
      H5Sclose(lapse_space);

      const double time_tol = 1e-12 * fmax(1.0, fabs(curr_time));
      while (n_keep < n_min && time_col[n_keep] < curr_time - time_tol)
        n_keep++;
      BHAH_FREE(time_col);
    }} // END IF: compute n_keep

    for (int d = 0; d < BHAH_CCE_NUM_DATASETS; d++) {{
      if (existing_rows[d] != n_keep) {{
        const hsize_t trunc_dims[2] = {{n_keep, n_cols}};
        if (H5Dset_extent(dsets[d], trunc_dims) < 0) {{
          fprintf(stderr, "Error: H5Dset_extent truncation failed for '%s' in '%s'.\n", dataset_names[d], filename);
          exit(EXIT_FAILURE);
        }} // END IF: check truncation extent
      }} // END IF: truncate misaligned dataset
    }} // END LOOP: synchronize 30 datasets
  }} // END ELSE: open existing HDF5 file

  const hsize_t new_dims[2] = {{n_keep + 1, n_cols}};
  const hsize_t row_start[2] = {{n_keep, 0}};
  const hsize_t row_count[2] = {{1, n_cols}};
  const hsize_t mem_row_dims[1] = {{n_cols}};
  hid_t mem_row_space = H5Screate_simple(1, mem_row_dims, NULL);
  if (mem_row_space < 0) {{
    fprintf(stderr, "Error: H5Screate_simple failed for output row.\n");
    exit(EXIT_FAILURE);
  }} // END IF: check row memspace

  for (int d = 0; d < BHAH_CCE_NUM_DATASETS; d++) {{
    if (H5Dset_extent(dsets[d], new_dims) < 0) {{
      fprintf(stderr, "Error: H5Dset_extent append failed for '%s' in '%s'.\n", dataset_names[d], filename);
      exit(EXIT_FAILURE);
    }} // END IF: check append extent
    hid_t fspace = H5Dget_space(dsets[d]);
    if (fspace < 0 || H5Sselect_hyperslab(fspace, H5S_SELECT_SET, row_start, NULL, row_count, NULL) < 0 ||
        H5Dwrite(dsets[d], H5T_NATIVE_DOUBLE, mem_row_space, fspace, H5P_DEFAULT, rows_30[d]) < 0 ||
        H5Sclose(fspace) < 0 || H5Dclose(dsets[d]) < 0) {{
      fprintf(stderr, "Error: H5Dwrite failed for '%s' in '%s'.\n", dataset_names[d], filename);
      exit(EXIT_FAILURE);
    }} // END IF: check row write
  }} // END LOOP: write 30 rows

  H5Sclose(mem_row_space);
  if (H5Fflush(file_id, H5F_SCOPE_GLOBAL) < 0 || H5Fclose(file_id) < 0) {{
    fprintf(stderr, "Error: H5Fflush/H5Fclose failed for '%s'.\n", filename);
    exit(EXIT_FAILURE);
  }} // END IF: check file flush and close
}} // END FUNCTION: cce_write_metric_nodal_h5
"""
    body = f"""
  // Step 0: Cadence early return and discrete storage-capacity checks.
  const REAL currtime = commondata->time;
  const REAL currdt = commondata->dt;
  const REAL cce_outevery = commondata->cce_output_every;
  const int num_radii = commondata->num_cce_extraction_radii;
  if (cce_outevery <= (REAL)0.0 || num_radii == 0)
    return;
  if (fabs(round(currtime / cce_outevery) * cce_outevery - currtime) >= 0.5 * currdt)
    return;

  const int l_max = commondata->cce_l_max;
  if (commondata->NUMGRIDS != 1) {{
    fprintf(stderr, "Error: cce_worldtube_data_output requires NUMGRIDS == 1 (got %d).\\n",
            commondata->NUMGRIDS);
    exit(EXIT_FAILURE);
  }} // END IF: check single-grid precondition
  if (l_max < 4) {{
    fprintf(stderr, "Error: cce_l_max must be >= 4 (got %d).\\n", l_max);
    exit(EXIT_FAILURE);
  }} // END IF: check cce_l_max capacity
  if (num_radii < 0 || num_radii > BHAH_CCE_MAX_RADII) {{
    fprintf(stderr, "Error: num_cce_extraction_radii=%d out of range [0, %d].\\n",
            num_radii, BHAH_CCE_MAX_RADII);
    exit(EXIT_FAILURE);
  }} // END IF: check extraction-radii capacity

  // Step 1: Same-slice RHS evaluation and full outer+inner boundary conditions.
  const int grid = 0;
  const params_struct *restrict params = &griddata[grid].params;
  {rfm_decl}
  REAL *restrict y_n_gfs = griddata[grid].gridfuncs.y_n_gfs;
  REAL *restrict auxevol_gfs = griddata[grid].gridfuncs.auxevol_gfs;
  {ssl_block}
  const size_t Nxx_plus_2NGHOSTS_tot =
      ((size_t)params->Nxx_plus_2NGHOSTS0) *
      ((size_t)params->Nxx_plus_2NGHOSTS1) *
      ((size_t)params->Nxx_plus_2NGHOSTS2);
  REAL *restrict rhs_gfs = NULL;
  BHAH_MALLOC(rhs_gfs, ((size_t)NUM_EVOL_GFS) * Nxx_plus_2NGHOSTS_tot * sizeof(REAL));
  if (rhs_gfs == NULL) {{
    fprintf(stderr, "Error: rhs_gfs allocation failed in cce_worldtube_data_output.\\n");
    exit(EXIT_FAILURE);
  }} // END IF: check rhs_gfs allocation
  {ricci_block}
  rhs_eval(commondata, params, {rhs_coord_arg}, auxevol_gfs, y_n_gfs, rhs_gfs);

  if (strncmp(commondata->outer_bc_type, "radiation", 50) == 0) {{
    apply_bcs_outerradiation_and_inner(commondata, params, &griddata[grid].bcstruct,
                                       griddata[grid].xx, gridfunctions_wavespeed,
                                       gridfunctions_f_infinity, y_n_gfs, rhs_gfs);
  }} else if (strncmp(commondata->outer_bc_type, "extrapolation", 50) == 0) {{
    apply_bcs_outerextrap_and_inner(commondata, params, &griddata[grid].bcstruct, rhs_gfs);
  }} else {{
    fprintf(stderr, "Error: unrecognized outer_bc_type '%s' in cce_worldtube_data_output.\\n",
            commondata->outer_bc_type);
    BHAH_FREE(rhs_gfs);
    exit(EXIT_FAILURE);
  }} // END ELSE: populate rhs_gfs BCs

  // Step 2: Collocation grid and per-shell scratch buffers.
  const int fd_half_width = {half_width};
  const int num_offcenter_shells = 2 * fd_half_width;
  static const double cce_fd_weights[{2 * half_width + 1}] = {{{fd_weights_c}}};
  static const int cce_11_gfs[11] = {{
      HDD00GF, HDD01GF, HDD02GF, HDD11GF, HDD12GF, HDD22GF,
      CFGF, VETU0GF, VETU1GF, VETU2GF, ALPHAGF,
  }};

  const int n_theta = l_max + 1;
  const int n_phi = 2 * l_max + 1;
  const int n_pts = n_theta * n_phi;
  const int n_off_pts = num_offcenter_shells * n_pts;
  const int n_cols = 1 + n_pts;

  double *rhat_xyz = NULL;
  REAL (*dst_xx_center)[3] = NULL;
  REAL (*dst_xx_off)[3] = NULL;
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
  if (rhat_xyz == NULL || dst_xx_center == NULL || dst_xx_off == NULL ||
      interp_y_center_slab == NULL || interp_rhs_center_slab == NULL ||
      interp_y_off_slab == NULL || rows_slab == NULL) {{
    fprintf(stderr, "Error: CCE scratch buffer allocation failed.\\n");
    BHAH_FREE(rows_slab);
    BHAH_FREE(interp_y_off_slab);
    BHAH_FREE(interp_rhs_center_slab);
    BHAH_FREE(interp_y_center_slab);
    BHAH_FREE(dst_xx_off);
    BHAH_FREE(dst_xx_center);
    BHAH_FREE(rhat_xyz);
    BHAH_FREE(rhs_gfs);
    exit(EXIT_FAILURE);
  }} // END IF: check scratch allocations

  cce_compute_collocation_grid(l_max, rhat_xyz);

  const REAL *src_y_ptrs[11];
  const REAL *src_rhs_ptrs[11];
  REAL *dst_y_center[11];
  REAL *dst_rhs_center[11];
  REAL *dst_y_off[11];
  for (int g = 0; g < 11; g++) {{
    const size_t gf_offset = ((size_t)cce_11_gfs[g]) * Nxx_plus_2NGHOSTS_tot;
    src_y_ptrs[g] = y_n_gfs + gf_offset;
    src_rhs_ptrs[g] = rhs_gfs + gf_offset;
    dst_y_center[g] = interp_y_center_slab + ((size_t)g) * ((size_t)n_pts);
    dst_rhs_center[g] = interp_rhs_center_slab + ((size_t)g) * ((size_t)n_pts);
    dst_y_off[g] = interp_y_off_slab + ((size_t)g) * ((size_t)n_off_pts);
  }} // END LOOP: set 11-GF pointer tables

  double *rows_30_mut[BHAH_CCE_NUM_DATASETS];
  const double *rows_30[BHAH_CCE_NUM_DATASETS];
  for (int d = 0; d < BHAH_CCE_NUM_DATASETS; d++) {{
    rows_30_mut[d] = rows_slab + ((size_t)d) * ((size_t)n_cols);
    rows_30[d] = rows_30_mut[d];
  }} // END LOOP: set 30-row pointer table

  // Mapping from 10-field index (0..5: g_ij, 6..8: beta^i, 9: alpha) to 30-dataset slots:
  // val: [0..5, 18..20, 27], dr: [6..11, 21..23, 28], dt: [12..17, 24..26, 29].
  static const int val_slot[10] = {{0, 1, 2, 3, 4, 5, 18, 19, 20, 27}};
  static const int dr_slot[10] = {{6, 7, 8, 9, 10, 11, 21, 22, 23, 28}};
  static const int dt_slot[10] = {{12, 13, 14, 15, 16, 17, 24, 25, 26, 29}};

  const double inv_dxx[3] = {{
      1.0 / ((double)params->dxx0),
      1.0 / ((double)params->dxx1),
      1.0 / ((double)params->dxx2),
  }};

  for (int r_idx = 0; r_idx < num_radii; r_idx++) {{
    const double R_ext = (double)commondata->list_of_cce_extraction_radii[r_idx];
    for (int d = 0; d < BHAH_CCE_NUM_DATASETS; d++)
      rows_30_mut[d][0] = (double)currtime;

    // Step 2a: Map center shell (k = 0) Cartesian coordinates to reference-metric coordinates.
    for (int p = 0; p < n_pts; p++) {{
      const REAL xCart[3] = {{
          (REAL)(R_ext * rhat_xyz[3 * p + 0]),
          (REAL)(R_ext * rhat_xyz[3 * p + 1]),
          (REAL)(R_ext * rhat_xyz[3 * p + 2]),
      }};
      int i0i1i2[3];
      Cart_to_xx_and_nearest_i0i1i2_assume_valid(params, xCart, dst_xx_center[p], i0i1i2);
    }} // END LOOP: map center shell points

    // Step 2b: Batch-interpolate 11 y_n_gfs and 11 rhs_gfs on center shell.
    const int err_y0 = interpolation_3d_general__uniform_src_grid(
        NGHOSTS, params->dxx0, params->dxx1, params->dxx2,
        params->Nxx_plus_2NGHOSTS0, params->Nxx_plus_2NGHOSTS1, params->Nxx_plus_2NGHOSTS2,
        11, griddata[grid].xx, src_y_ptrs, n_pts, dst_xx_center, dst_y_center);
    const int err_rhs0 = interpolation_3d_general__uniform_src_grid(
        NGHOSTS, params->dxx0, params->dxx1, params->dxx2,
        params->Nxx_plus_2NGHOSTS0, params->Nxx_plus_2NGHOSTS1, params->Nxx_plus_2NGHOSTS2,
        11, griddata[grid].xx, src_rhs_ptrs, n_pts, dst_xx_center, dst_rhs_center);
    if (err_y0 != 0 || err_rhs0 != 0) {{
      fprintf(stderr, "Error: center-shell 3D interpolation failed at R_ext=%.6g (err_y=%d, err_rhs=%d).\\n",
              R_ext, err_y0, err_rhs0);
      BHAH_FREE(rows_slab);
      BHAH_FREE(interp_y_off_slab);
      BHAH_FREE(interp_rhs_center_slab);
      BHAH_FREE(interp_y_center_slab);
      BHAH_FREE(dst_xx_off);
      BHAH_FREE(dst_xx_center);
      BHAH_FREE(rhat_xyz);
      BHAH_FREE(rhs_gfs);
      exit(EXIT_FAILURE);
    }} // END IF: check center-shell interpolation

    // Step 2c: Pointwise Cartesian metric + dt transform and exact Jacobian dr_local.
    double dr_fd = 0.0;
    for (int p = 0; p < n_pts; p++) {{
      REAL bssn_11[11];
      REAL rhs_11[11];
      for (int g = 0; g < 11; g++) {{
        bssn_11[g] = dst_y_center[g][p];
        rhs_11[g] = dst_rhs_center[g][p];
      }} // END LOOP: gather 11 center fields
      REAL cart_10[10];
      REAL dt_cart_10[10];
      REAL J_inv[9];
      cce_rfm_to_Cart_metric_single_point(params, dst_xx_center[p], bssn_11, rhs_11,
                                          cart_10, dt_cart_10, J_inv);
      for (int c = 0; c < 10; c++) {{
        rows_30_mut[val_slot[c]][1 + p] = (double)cart_10[c];
        rows_30_mut[dt_slot[c]][1 + p] = (double)dt_cart_10[c];
        rows_30_mut[dr_slot[c]][1 + p] = 0.0;
      }} // END LOOP: store center values and dt

      const double rx = rhat_xyz[3 * p + 0];
      const double ry = rhat_xyz[3 * p + 1];
      const double rz = rhat_xyz[3 * p + 2];
      double sum_sq = 0.0;
      for (int a = 0; a < 3; a++) {{
        const double dxi_dr =
            rx * ((double)J_inv[3 * a + 0]) +
            ry * ((double)J_inv[3 * a + 1]) +
            rz * ((double)J_inv[3 * a + 2]);
        const double scaled = dxi_dr * inv_dxx[a];
        sum_sq += scaled * scaled;
      }} // END LOOP: Jacobian radial spacing
      const double dr_local = 1.0 / sqrt(sum_sq);
      if (dr_local > dr_fd)
        dr_fd = dr_local;
    }} // END LOOP: center-shell pointwise transform

    // Step 3: Map and batch-interpolate 2*s off-center shells for centered 1D radial FD.
    int shell_idx = 0;
    for (int k = -fd_half_width; k <= fd_half_width; k++) {{
      if (k == 0)
        continue;
      const double r_shell = R_ext + ((double)k) * dr_fd;
      for (int p = 0; p < n_pts; p++) {{
        const int off_pt = shell_idx * n_pts + p;
        const REAL xCart[3] = {{
            (REAL)(r_shell * rhat_xyz[3 * p + 0]),
            (REAL)(r_shell * rhat_xyz[3 * p + 1]),
            (REAL)(r_shell * rhat_xyz[3 * p + 2]),
        }};
        int i0i1i2[3];
        Cart_to_xx_and_nearest_i0i1i2_assume_valid(params, xCart, dst_xx_off[off_pt], i0i1i2);
      }} // END LOOP: map off-center shell points
      shell_idx++;
    }} // END LOOP: build off-center shells

    const int err_yoff = interpolation_3d_general__uniform_src_grid(
        NGHOSTS, params->dxx0, params->dxx1, params->dxx2,
        params->Nxx_plus_2NGHOSTS0, params->Nxx_plus_2NGHOSTS1, params->Nxx_plus_2NGHOSTS2,
        11, griddata[grid].xx, src_y_ptrs, n_off_pts, dst_xx_off, dst_y_off);
    if (err_yoff != 0) {{
      fprintf(stderr, "Error: off-center-shell 3D interpolation failed at R_ext=%.6g (err=%d).\\n",
              R_ext, err_yoff);
      BHAH_FREE(rows_slab);
      BHAH_FREE(interp_y_off_slab);
      BHAH_FREE(interp_rhs_center_slab);
      BHAH_FREE(interp_y_center_slab);
      BHAH_FREE(dst_xx_off);
      BHAH_FREE(dst_xx_center);
      BHAH_FREE(rhat_xyz);
      BHAH_FREE(rhs_gfs);
      exit(EXIT_FAILURE);
    }} // END IF: check off-center interpolation

    const double inv_dr_fd = 1.0 / dr_fd;
    shell_idx = 0;
    for (int k = -fd_half_width; k <= fd_half_width; k++) {{
      if (k == 0)
        continue;
      const double w_k = cce_fd_weights[k + fd_half_width] * inv_dr_fd;
      for (int p = 0; p < n_pts; p++) {{
        const int off_pt = shell_idx * n_pts + p;
        REAL bssn_11[11];
        for (int g = 0; g < 11; g++)
          bssn_11[g] = dst_y_off[g][off_pt];
        REAL cart_10[10];
        cce_rfm_to_Cart_metric_single_point(params, dst_xx_off[off_pt], bssn_11, NULL,
                                            cart_10, NULL, NULL);
        for (int c = 0; c < 10; c++)
          rows_30_mut[dr_slot[c]][1 + p] += w_k * ((double)cart_10[c]);
      }} // END LOOP: accumulate radial FD shell
      shell_idx++;
    }} // END LOOP: off-center shells

    // Step 3b: Pre-write finiteness, Lorentzian signature, and worldtube timelikeness (g^rr > 0).
    for (int p = 0; p < n_pts; p++) {{
      for (int d = 0; d < BHAH_CCE_NUM_DATASETS; d++) {{
        if (!isfinite(rows_30_mut[d][1 + p])) {{
          fprintf(stderr, "Error: non-finite CCE output (dataset=%d, pt=%d, R_ext=%.6g, t=%.6g).\\n",
                  d, p, R_ext, (double)currtime);
          BHAH_FREE(rows_slab);
          BHAH_FREE(interp_y_off_slab);
          BHAH_FREE(interp_rhs_center_slab);
          BHAH_FREE(interp_y_center_slab);
          BHAH_FREE(dst_xx_off);
          BHAH_FREE(dst_xx_center);
          BHAH_FREE(rhat_xyz);
          BHAH_FREE(rhs_gfs);
          exit(EXIT_FAILURE);
        }} // END IF: check finite value
      }} // END LOOP: check 30 datasets finite

      const double gxx = rows_30_mut[0][1 + p];
      const double gxy = rows_30_mut[1][1 + p];
      const double gxz = rows_30_mut[2][1 + p];
      const double gyy = rows_30_mut[3][1 + p];
      const double gyz = rows_30_mut[4][1 + p];
      const double gzz = rows_30_mut[5][1 + p];
      const double bx = rows_30_mut[18][1 + p];
      const double by = rows_30_mut[19][1 + p];
      const double bz = rows_30_mut[20][1 + p];
      const double alp = rows_30_mut[27][1 + p];

      const double minor2 = gxx * gyy - gxy * gxy;
      const double c_xx = gyy * gzz - gyz * gyz;
      const double c_xy = gxz * gyz - gxy * gzz;
      const double c_xz = gxy * gyz - gxz * gyy;
      const double c_yy = gxx * gzz - gxz * gxz;
      const double c_yz = gxy * gxz - gxx * gyz;
      const double c_zz = minor2;
      const double detg = gxx * c_xx + gxy * c_xy + gxz * c_xz;

      int valid_worldtube = (alp > 0.0 && gxx > 0.0 && minor2 > 0.0 && detg > 0.0);
      double g4U_rr = 0.0;
      if (valid_worldtube) {{
        const double inv_detg = 1.0 / detg;
        const double rx = rhat_xyz[3 * p + 0];
        const double ry = rhat_xyz[3 * p + 1];
        const double rz = rhat_xyz[3 * p + 2];
        const double gamU_rr = inv_detg * (c_xx * rx * rx + c_yy * ry * ry + c_zz * rz * rz +
                                           2.0 * (c_xy * rx * ry + c_xz * rx * rz + c_yz * ry * rz));
        const double beta_r = bx * rx + by * ry + bz * rz;
        g4U_rr = gamU_rr - (beta_r * beta_r) / (alp * alp);
        valid_worldtube = (g4U_rr > 0.0);
      }} // END IF: evaluate worldtube normal g^rr
      if (!valid_worldtube) {{
        fprintf(stderr, "Error: CCE worldtube non-Lorentzian or non-timelike at R_ext=%.6g, t=%.6g, pt=%d "
                        "(alpha=%.6g, detg=%.6g, g^rr=%.6g).\\n",
                R_ext, (double)currtime, p, alp, detg, g4U_rr);
        BHAH_FREE(rows_slab);
        BHAH_FREE(interp_y_off_slab);
        BHAH_FREE(interp_rhs_center_slab);
        BHAH_FREE(interp_y_center_slab);
        BHAH_FREE(dst_xx_off);
        BHAH_FREE(dst_xx_center);
        BHAH_FREE(rhat_xyz);
        BHAH_FREE(rhs_gfs);
        exit(EXIT_FAILURE);
      }} // END IF: abort on invalid worldtube metric
    }} // END LOOP: validate worldtube metric

    // Step 4: Format filename and write crash-safe/checkpoint-safe MetricNodal HDF5 row.
    char filename[256];
    const double r_round = round(R_ext);
    if (fabs(R_ext - r_round) < 1e-9) {{
      snprintf(filename, sizeof(filename), "BHaH_CCE_MetricNodal_cf%.2f_R%04d.h5",
               (double)commondata->convergence_factor, (int)r_round);
    }} else {{
      snprintf(filename, sizeof(filename), "BHaH_CCE_MetricNodal_cf%.2f_R%09.4f.h5",
               (double)commondata->convergence_factor, R_ext);
    }} // END ELSE: format extraction-radius filename
    const int is_fresh_start = (commondata->nn == 0) ? 1 : 0;
    cce_write_metric_nodal_h5(filename, is_fresh_start, l_max, (double)currtime, rows_30);
  }} // END LOOP: over CCE extraction radii

  BHAH_FREE(rows_slab);
  BHAH_FREE(interp_y_off_slab);
  BHAH_FREE(interp_rhs_center_slab);
  BHAH_FREE(interp_y_center_slab);
  BHAH_FREE(dst_xx_off);
  BHAH_FREE(dst_xx_center);
  BHAH_FREE(rhat_xyz);
  BHAH_FREE(rhs_gfs);
"""

    cfc.register_CFunction(
        subdirectory="diagnostics",
        includes=includes,
        prefunc=prefunc,
        desc=desc,
        cfunc_type=cfunc_type,
        name=name,
        params=params,
        include_CodeParameters_h=False,
        body=body,
    )


if __name__ == "__main__":
    import doctest
    import sys

    results = doctest.testmod()
    if results.failed > 0:
        print(f"Doctest failed: {results.failed} of {results.attempted} test(s)")
        sys.exit(1)
    else:
        print(f"Doctest passed: All {results.attempted} test(s) passed")
