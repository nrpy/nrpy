"""
Register TOVola code TOVola_solve.c.

TOVola creates Tolman-Oppenheimer-Volkoff spherically symmetric initial data,
 typically for single neutron stars.

Authors: David Boyer
         Zachariah B. Etienne
         zachetie **at** gmail **dot* com
"""

import nrpy.c_codegen as ccg
import nrpy.c_function as cfc
import nrpy.equations.tov.TOV_equations as tov_eqs
import nrpy.params as par


def register_CFunction_TOVola_solve() -> None:
    """
    Register the GSL integration of the polytropic TOV equations.

    :raises ValueError: If REAL differs from GSL's double precision.
    """
    if par.parval_from_str("fp_type") != "double":
        raise ValueError("TOVola requires fp_type='double' for GSL ODE integration.")
    includes = ["BHaH_defines.h", "gsl/gsl_errno.h", "gsl/gsl_odeiv2.h"]
    prefunc = r"""
#include <limits.h>
#include <stdint.h>
#define ODE_SOLVER_DIM 4
#define TOVOLA_PRESSURE 0
#define TOVOLA_NU 1
#define TOVOLA_MASS 2
#define TOVOLA_R_ISO 3

#define NEGATIVE_R_INTERP_BUFFER 11

/* Structure to hold raw TOV data */
typedef struct {
  // Current state variables
  REAL rho_baryon;
  REAL rho_energy;
  REAL r_lengthscale;

  REAL *r_Schw_arr;
  REAL *rho_energy_arr;
  REAL *rho_baryon_arr;
  REAL *P_arr;
  REAL *M_arr;
  REAL *nu_arr;
  REAL *r_iso_arr;
  int numels_alloced_TOV_arr;

  int numpoints_actually_saved;

  const commondata_struct *commondata;
} TOVola_data_struct;

// Use the vacuum limit in trial stages beyond the surface. The cold specific
// energy is singular in the form P / [(Gamma - 1) rho] at rho = 0.
static bool TOVola_evaluate_densities(const REAL P, TOVola_data_struct *TOVdata) {
  if (!isfinite(P)) return false;
  if (P <= 0.0) {
    TOVdata->rho_baryon = 0.0;
    TOVdata->rho_energy = 0.0;
    return true;
  }
  const REAL Gamma = TOVdata->commondata->poly_eos_Gamma;
  TOVdata->rho_baryon = pow(P / TOVdata->commondata->poly_eos_K, 1.0 / Gamma);
  TOVdata->rho_energy = TOVdata->rho_baryon + P / (Gamma - 1.0);
  return TOVdata->rho_baryon > 0.0 && isfinite(TOVdata->rho_energy);
} // END FUNCTION: TOVola_evaluate_densities

static int TOVola_ODE(REAL r_Schw, const REAL trial[], REAL dydr_Schw[], void *params) {
  TOVola_data_struct *TOVdata = (TOVola_data_struct *)params;
  if (!isfinite(trial[TOVOLA_MASS]) || !isfinite(trial[TOVOLA_NU]) ||
      !TOVola_evaluate_densities(trial[TOVOLA_PRESSURE], TOVdata)) return GSL_EBADFUNC;
  const REAL rho_energy = TOVdata->rho_energy;

  // At the center of the star (r_Schw == 0), the TOV equations diverge, so we set reasonable values here.
  if (r_Schw == 0) {
    dydr_Schw[TOVOLA_PRESSURE] = 0.0; // dP/dr
    dydr_Schw[TOVOLA_NU] = 0.0;       // dnu/dr
    dydr_Schw[TOVOLA_MASS] = 0.0;     // dM/dr
    dydr_Schw[TOVOLA_R_ISO] = 1.0;    // dr_iso/dr
    return GSL_SUCCESS;
  }

  {
    if (r_Schw <= 2.0 * trial[TOVOLA_MASS]) return GSL_EBADFUNC;
    // The generated equations read pressure directly from y. Keep GSL's trial state intact.
    const REAL y[ODE_SOLVER_DIM] = {fmax(0.0, trial[TOVOLA_PRESSURE]), trial[TOVOLA_NU],
                                    trial[TOVOLA_MASS], trial[TOVOLA_R_ISO]};
"""
    tov = tov_eqs.TOV_Equations()
    prefunc += ccg.c_codegen(
        [tov.dP_dr, tov.dnu_dr, tov.dM_dr, tov.dr_iso_dr],
        [
            "dydr_Schw[TOVOLA_PRESSURE]",
            "dydr_Schw[TOVOLA_NU]",
            "dydr_Schw[TOVOLA_MASS]",
            "dydr_Schw[TOVOLA_R_ISO]",
        ],
    )
    prefunc += r"""
  } // END BLOCK: evaluate trial TOV derivatives
  for (int k = 0; k < ODE_SOLVER_DIM; ++k)
    if (!isfinite(dydr_Schw[k])) return GSL_EBADFUNC;
  if (trial[TOVOLA_R_ISO] > 0 && fabs(dydr_Schw[TOVOLA_R_ISO]) > 0)
    TOVdata->r_lengthscale = fabs(trial[TOVOLA_R_ISO] / dydr_Schw[TOVOLA_R_ISO]);
  return GSL_SUCCESS;
} // END FUNCTION: TOVola_ODE

// Grow each radial array without losing its original pointer on failure.
static bool resize_tovola_data(TOVola_data_struct *TOVdata, const size_t capacity) {
  if (capacity > INT_MAX || capacity > SIZE_MAX / sizeof(REAL)) return false;
  REAL **arrays[] = {&TOVdata->r_Schw_arr, &TOVdata->rho_energy_arr, &TOVdata->rho_baryon_arr,
                     &TOVdata->P_arr, &TOVdata->M_arr, &TOVdata->nu_arr, &TOVdata->r_iso_arr};
  for (size_t i = 0; i < sizeof(arrays) / sizeof(arrays[0]); ++i) {
    REAL *tmp = (REAL *)realloc(*arrays[i], sizeof(REAL) * capacity);
    if (!tmp) return false;
    *arrays[i] = tmp;
  } // END LOOP: resize radial arrays
  TOVdata->numels_alloced_TOV_arr = (int)capacity;
  return true;
} // END FUNCTION: resize_tovola_data

/**
 * Match the zero-pressure stellar surface to the Schwarzschild exterior.
 *
 * @param[in,out] TOVdata Radial profiles with r_iso_arr rescaled and nu_arr replaced by the squared lapse on success.
 * @param[out] exp4phi Fourth power of the conformal factor at each radial sample.
 * @return true on success, false if the surface match or metric is invalid.
 *
 * @warning On failure the caller must discard the partially normalized profiles and exp4phi.
 */
static bool TOVola_normalize(TOVola_data_struct *TOVdata, REAL *restrict exp4phi) {
  const int last = TOVdata->numpoints_actually_saved - 1;
  const REAL R = TOVdata->r_Schw_arr[last];
  const REAL M = TOVdata->M_arr[last];
  const REAL r_iso_surface = TOVdata->r_iso_arr[last];
  const REAL nu_surface = TOVdata->nu_arr[last];
  if (!(R > 2.0 * M) || !(M > 0.0)) return false;
  const REAL normalize = 0.5 * (sqrt(R * (R - 2.0 * M)) + R - M) / r_iso_surface;
  if (!(normalize > 0.0) || !isfinite(normalize)) return false;
  const REAL log_lapse_squared = log(1.0 - 2.0 * M / R);
  for (int i = 0; i <= last; i++) {
    TOVdata->r_iso_arr[i] *= normalize;
    const REAL r_iso = TOVdata->r_iso_arr[i];
    TOVdata->nu_arr[i] = exp(TOVdata->nu_arr[i] - nu_surface + log_lapse_squared);
    const REAL ratio = TOVdata->r_Schw_arr[i] / r_iso;
    exp4phi[i] = ratio * ratio;
    if (!(exp4phi[i] > 0.0) || !isfinite(exp4phi[i]) ||
        !(TOVdata->nu_arr[i] > 0.0) || !isfinite(TOVdata->nu_arr[i])) return false;
  } // END LOOP: for i over radial samples
  return true;
} // END FUNCTION: TOVola_normalize

/* Extend data to r<0, to ensure we can interpolate to r=0 */
static void extend_to_negative_r(REAL *restrict arr, const REAL parity, REAL *restrict tmp, const TOVola_data_struct *restrict TOVdata) {
  for(int i=0;i<NEGATIVE_R_INTERP_BUFFER; i++) tmp[i] = parity * arr[NEGATIVE_R_INTERP_BUFFER - i - 1];
  for(int i=0;i<TOVdata->numpoints_actually_saved; i++) tmp[i+NEGATIVE_R_INTERP_BUFFER] = arr[i];
  memcpy(arr, tmp, sizeof(REAL) * (TOVdata->numpoints_actually_saved+NEGATIVE_R_INTERP_BUFFER));
}
"""
    desc = "Driver routine for TOV solve."
    name = "TOVola_solve"
    params = (
        "const commondata_struct *restrict commondata, ID_persist_struct *ID_persist"
    )
    body = r"""
  printf("Starting TOV Integration using GSL for TOVola...\n");

  const REAL K = commondata->poly_eos_K, Gamma = commondata->poly_eos_Gamma;
  const REAL rho_c = commondata->initial_central_density;
  const REAL h0 = commondata->initial_ode_step_size;
  const REAL hmin = commondata->min_step_size, hmax = commondata->max_step_size;
  const REAL tol = commondata->ode_error_limit;
  if (!isfinite(K) || K <= 0.0 || !isfinite(Gamma) || Gamma <= 1.0 || !isfinite(rho_c) || rho_c <= 0.0 ||
      !isfinite(h0) || h0 <= 0.0 || !isfinite(hmin) || hmin < 0.0 || hmin > h0 ||
      !isfinite(hmax) || hmax < h0 || !isfinite(tol) || tol <= 0.0 || commondata->ode_max_steps <= 0) {
    fprintf(stderr, "TOVola requires finite K > 0, Gamma > 1, positive central density, step size, tolerance and step count, "
                    "and 0 <= min_step_size <= initial_ode_step_size <= max_step_size.\n");
    exit(EXIT_FAILURE);
  }

  TOVola_data_struct TOVdata_tmp = {0};
  TOVola_data_struct *restrict TOVdata = &TOVdata_tmp;
  TOVdata->commondata = commondata;
  TOVdata->r_lengthscale = h0;
  REAL current_position = 0.0;
  REAL y[ODE_SOLVER_DIM] = {K * pow(rho_c, Gamma), 0.0, 0.0, 0.0};
  if (!(y[TOVOLA_PRESSURE] > 0.0) || !TOVola_evaluate_densities(y[TOVOLA_PRESSURE], TOVdata)) {
    fprintf(stderr, "Invalid central pressure or energy density for the TOV polytrope.\n");
    exit(EXIT_FAILURE);
  }

  bool reached_surface = false;
  REAL *exp4phi = NULL;
  gsl_odeiv2_system system = {TOVola_ODE, NULL, ODE_SOLVER_DIM, TOVdata};
  // TOVola runs serially during initialization. Handle GSL errors here and
  // restore the process-wide handler before returning to the grid loops.
  gsl_error_handler_t *previous_handler = gsl_set_error_handler_off();
  gsl_odeiv2_driver *driver = gsl_odeiv2_driver_alloc_y_new(&system, gsl_odeiv2_step_rk8pd, h0, tol, tol);
  if (!driver || gsl_odeiv2_driver_set_hmin(driver, hmin) != GSL_SUCCESS ||
      gsl_odeiv2_driver_set_hmax(driver, hmax) != GSL_SUCCESS) {
    fprintf(stderr, "Failed to allocate the TOVola GSL driver or set its step bounds.\n");
    goto fail;
  }

  for (int i = 0; i < commondata->ode_max_steps; i++) {
    // Sample more densely as the pressure approaches zero.
    const REAL dr = (TOVdata->rho_baryon < 0.05 * rho_c ? 1e-6 : 0.01) * TOVdata->r_lengthscale;
    const REAL previous_r = current_position, previous_iso = y[TOVOLA_R_ISO];
    const REAL target = previous_r + dr;
    if (!isfinite(dr) || target <= previous_r) {
      fprintf(stderr, "TOVola cannot advance from radius %g with step %g.\n", previous_r, dr);
      goto fail;
    }
    const int status = gsl_odeiv2_driver_apply(driver, &current_position, target, y);
    // Both radii start at zero and must advance at every accepted step.
    if (status != GSL_SUCCESS || !(current_position > previous_r) || !(y[TOVOLA_R_ISO] > previous_iso) ||
        !isfinite(y[TOVOLA_NU]) || !isfinite(y[TOVOLA_MASS]) || current_position <= 2.0 * y[TOVOLA_MASS] ||
        !TOVola_evaluate_densities(y[TOVOLA_PRESSURE], TOVdata)) {
      fprintf(stderr, "Invalid TOV step at radius %g, GSL status %d.\n", current_position, status);
      goto fail;
    }
    reached_surface = y[TOVOLA_PRESSURE] <= 0.0;
    if (reached_surface) y[TOVOLA_PRESSURE] = 0.0;

    const size_t capacity = TOVdata->numels_alloced_TOV_arr;
    if ((size_t)i + NEGATIVE_R_INTERP_BUFFER >= capacity &&
        !resize_tovola_data(TOVdata, capacity ? capacity + capacity / 2 : 1024)) {
      fprintf(stderr, "Failed to allocate the TOVola radial arrays.\n");
      goto fail;
    }
    TOVdata->r_Schw_arr[i] = current_position;
    TOVdata->rho_energy_arr[i] = TOVdata->rho_energy;
    TOVdata->rho_baryon_arr[i] = TOVdata->rho_baryon;
    TOVdata->P_arr[i] = y[TOVOLA_PRESSURE];
    TOVdata->M_arr[i] = y[TOVOLA_MASS];
    TOVdata->nu_arr[i] = y[TOVOLA_NU];
    TOVdata->r_iso_arr[i] = y[TOVOLA_R_ISO];
    TOVdata->numpoints_actually_saved++;
    if (reached_surface) break;
  } // END LOOP: for i over TOV steps

  if (!reached_surface || TOVdata->numpoints_actually_saved < NEGATIVE_R_INTERP_BUFFER ||
      TOVdata->numpoints_actually_saved + NEGATIVE_R_INTERP_BUFFER < commondata->interpolation_stencil_size) {
    fprintf(stderr, "TOVola requires a zero-pressure surface and enough radial samples for reflection and interpolation "
                    "(saved %d, last P = %g, ode_max_steps = %d).\n",
            TOVdata->numpoints_actually_saved, y[TOVOLA_PRESSURE], commondata->ode_max_steps);
    goto fail;
  } // END IF: missing surface or radial samples
  printf("Finished Integration at position %.6e with Mass %.14e\n", current_position, y[TOVOLA_MASS]);

  {
    REAL *tmp = (REAL *)malloc(sizeof(REAL) * (TOVdata->numpoints_actually_saved + NEGATIVE_R_INTERP_BUFFER));
    if (!tmp) {
      fprintf(stderr, "Failed to allocate the TOVola reflection buffer.\n");
      goto fail;
    }
    extend_to_negative_r(TOVdata->r_Schw_arr, -1.0, tmp, TOVdata);
    extend_to_negative_r(TOVdata->rho_energy_arr, +1.0, tmp, TOVdata);
    extend_to_negative_r(TOVdata->rho_baryon_arr, +1.0, tmp, TOVdata);
    extend_to_negative_r(TOVdata->P_arr, +1.0, tmp, TOVdata);
    extend_to_negative_r(TOVdata->M_arr, +1.0, tmp, TOVdata);
    extend_to_negative_r(TOVdata->nu_arr, +1.0, tmp, TOVdata);
    extend_to_negative_r(TOVdata->r_iso_arr, -1.0, tmp, TOVdata);

    free(tmp);
    TOVdata->numpoints_actually_saved += NEGATIVE_R_INTERP_BUFFER;
  } // END BLOCK: reflect TOV data across center

  exp4phi = (REAL *)malloc(sizeof(REAL) * TOVdata->numpoints_actually_saved);
  if (!exp4phi || !TOVola_normalize(TOVdata, exp4phi)) {
    fprintf(stderr, "Failed to allocate or normalize the TOV metric at the stellar surface.\n");
    goto fail;
  }

  // Transfer the normalized arrays to the caller for interpolation and cleanup.
  ID_persist->numpoints_arr = TOVdata->numpoints_actually_saved;
  ID_persist->r_Schw_arr = TOVdata->r_Schw_arr;
  ID_persist->rho_energy_arr = TOVdata->rho_energy_arr;
  ID_persist->rho_baryon_arr = TOVdata->rho_baryon_arr;
  ID_persist->P_arr = TOVdata->P_arr;
  ID_persist->M_arr = TOVdata->M_arr;
  ID_persist->expnu_arr = TOVdata->nu_arr;
  ID_persist->exp4phi_arr = exp4phi;
  ID_persist->r_iso_arr = TOVdata->r_iso_arr;
  gsl_odeiv2_driver_free(driver);
  gsl_set_error_handler(previous_handler);
  return;

fail:
  free(exp4phi);
  free(TOVdata->r_Schw_arr);
  free(TOVdata->rho_energy_arr);
  free(TOVdata->rho_baryon_arr);
  free(TOVdata->P_arr);
  free(TOVdata->M_arr);
  free(TOVdata->nu_arr);
  free(TOVdata->r_iso_arr);
  if (driver) gsl_odeiv2_driver_free(driver);
  gsl_set_error_handler(previous_handler);
  exit(EXIT_FAILURE);
"""
    cfc.register_CFunction(
        subdirectory="TOVola",
        includes=includes,
        prefunc=prefunc,
        desc=desc,
        name=name,
        params=params,
        body=body,
    )
