"""
Register SEOBNRv5 PN spin evolution, angular momentum, and frequency sampling.

GSL integrates dimensionless spins, the orbital axis, and orbital frequency.
One generation-time selection controls both the RHS and the sampled state.
Mean-axis sampling uses PN frequency derivatives at the retained ODE knots.

Authors: Siddharth Mahesh
        sm0193 **at** mix **dot** wvu **dot** edu
        Suchindram Dasgupta
        sd00113 **at** mix **dot** wvu **dot** edu
        Zachariah B. Etienne
        zachetie **at** gmail **dot* com
"""

from inspect import currentframe as cfr
from types import FrameType as FT
from typing import Union, cast

import nrpy.c_function as cfc
import nrpy.helpers.parallel_codegen as pcg
import nrpy.params as par
from nrpy.infrastructures.BHaH.seobnr.dynamics.SEOBNRv5_quasi_precessing_spin_angular_momentum import (
    register_CFunction_SEOBNRv5_quasi_precessing_spin_angular_momentum,
)
from nrpy.infrastructures.BHaH.seobnr.dynamics.SEOBNRv5_quasi_precessing_spin_equations import (
    register_CFunction_SEOBNRv5_quasi_precessing_spin_equations,
)
from nrpy.infrastructures.BHaH.seobnr.dynamics.SEOBNRv5_quasi_precessing_spin_sample import (
    register_CFunction_SEOBNRv5_quasi_precessing_spin_sample,
)


def register_CFunction_SEOBNRv5_quasi_precessing_spin_dynamics(
    enable_mean_axis: bool = False,
    ode_atol: float = 1e-12,
    ode_rtol: float = 1e-11,
    initial_step_divisor: float = 5.0,
) -> Union[None, pcg.NRPyEnv_type]:
    """
    Register the PN RHS, angular momentum, sampler, GSL integration, and cleanup.

    All choices below are fixed when generating C. The mean/model-axis choice
    evaluates reduced Eq. (65) on the same normalized axis as the stored lnhat.
    It never changes the ODE state during sample storage. The same retained
    knots supply frequency derivatives for local four-knot Hermite sampling;
    the chirp must be invertible on the sampled interval, with nonzero
    omega_dot at these knots. Call
    ``SEOBNRv5_quasi_precessing_spin_dynamics_free`` to release the splines
    and derivative buffer before another integration.

    :param enable_mean_axis: Use tangent mean-axis evolution and consistent sampling.
    :param ode_atol: Absolute tolerance in the GSL adaptive spin integration.
    :param ode_rtol: Relative tolerance in the GSL adaptive spin integration.
    :param initial_step_divisor: Divide the initial orbital period by this value.
    :return: None if in registration phase, else the updated NRPy environment.
    """
    if pcg.pcg_registration_phase():
        pcg.register_func_call(f"{__name__}.{cast(FT, cfr()).f_code.co_name}", locals())
        return None

    # These registrations share the worker's dictionaries, all returned by NRPyEnv.
    register_CFunction_SEOBNRv5_quasi_precessing_spin_equations(
        enable_mean_axis=enable_mean_axis
    )
    register_CFunction_SEOBNRv5_quasi_precessing_spin_angular_momentum()
    register_CFunction_SEOBNRv5_quasi_precessing_spin_sample(
        enable_mean_axis=enable_mean_axis
    )

    # Register the spline storage shared by integration and cleanup.
    spline_names = [
        "chi1_lnhat",
        "chi2_lnhat",
        "chi1_l",
        "chi2_l",
        "chi1_x_spline",
        "chi1_y_spline",
        "chi1_z_spline",
        "chi2_x_spline",
        "chi2_y_spline",
        "chi2_z_spline",
        "lnhat_x",
        "lnhat_y",
        "lnhat_z",
        "L_x",
        "L_y",
        "L_z",
    ]
    par.register_CodeParameters(
        "spline_data",
        __name__,
        spline_names,
        commondata=True,
        add_to_parfile=False,
    )
    par.register_CodeParameter(
        "REAL *restrict",
        __name__,
        "spin_domega",
        0,  # C null-pointer constant accepted by the parameter initializer.
        commondata=True,
        add_to_parfile=False,
        add_to_set_CodeParameters_h=False,
        description="PN frequency derivatives, nine components per retained knot; NULL in raw sampling.",
    )

    includes = ["BHaH_defines.h", "BHaH_function_prototypes.h"]
    prefunc = r"""
#include <gsl/gsl_errno.h>
#include <gsl/gsl_matrix.h>
#include <gsl/gsl_odeiv2.h>

static inline REAL *seobnr_realloc_real_or_exit(REAL *restrict ptr, const size_t new_count) {
  REAL *restrict tmp = (REAL *)realloc(ptr, new_count * sizeof(REAL));
  if (tmp == NULL) {
    fprintf(stderr,
            "Error: in SEOBNRv5_quasi_precessing_spin_dynamics(), realloc() failed for spin_dynamics\n");
    exit(1);
  }
  return tmp;
} // END FUNCTION: seobnr_realloc_real_or_exit
"""
    desc = """
Integrates the SEOBNRv5 quasi-precessing spin evolution equations of motion.

Creates frequency-indexed splines for SEOBNRv5_quasi_precessing_spin_sample.
The initial orbital axis e_z specifies the model's initial direction; spins
are dimensionless chi_A with S_A = m_A^2 chi_A and m1 + m2 = 1.
"""
    if enable_mean_axis:
        desc += """
The evolved axis is the unit geometric mean/model axis. The L_x, L_y, L_z,
chi1_lnhat, chi2_lnhat, chi1_l, and chi2_l splines are diagnostics only:
the sampler reconstructs reduced Eq. (65) and projections from the sampled
spins and normalized axis. Spin norms retain their interpolation error.
At each retained knot, spin_domega stores RHS[component]/RHS[OMEGA_PN]
in the order lnhat[0..2], chi1[0..2], chi2[0..2]. These derivatives set
the slopes for local four-knot Hermite sampling on the same trajectory.
The frequency-indexed model assumes an invertible chirp with nonzero
omega_dot at these knots.
"""
    desc += """

@param[in,out] commondata Common data struct containing model parameters and updated spin splines.

@pre commondata is initialized and owns no live PN spin splines or derivative buffer.
"""
    cfunc_type = "void"
    name = "SEOBNRv5_quasi_precessing_spin_dynamics"
    params = "commondata_struct *restrict commondata"
    body = ""
    if not enable_mean_axis:
        body += r"""
// Raw sampling does not allocate frequency derivatives.
commondata->spin_domega = NULL;
"""
    body += """
const gsl_odeiv2_step_type *restrict T = gsl_odeiv2_step_rk8pd;
gsl_odeiv2_step *restrict s = gsl_odeiv2_step_alloc(T, NUMVARS_SPIN);
"""
    body += f"""
gsl_odeiv2_control *restrict c = gsl_odeiv2_control_standard_new({ode_atol}, {ode_rtol}, 1.0, 1.0);
"""
    body += """
gsl_odeiv2_system sys = {SEOBNRv5_quasi_precessing_spin_equations, NULL, NUMVARS_SPIN, commondata};
gsl_odeiv2_evolve *restrict e = gsl_odeiv2_evolve_alloc (NUMVARS_SPIN);

REAL t = 0.0;
const REAL tmax = 2e9;
REAL z[NUMVARS_SPIN], dzdt[NUMVARS_SPIN], L[3];
int status = 0;
int stop = 0;
// Step 1: Set initial spin and orbital-frequency data.
z[LN_X] = 0.;
z[LN_Y] = 0.;
z[LN_Z] = 1.;
z[CHI1_X] = commondata->chi1_x;
z[CHI1_Y] = commondata->chi1_y;
z[CHI1_Z] = commondata->chi1_z;
z[CHI2_X] = commondata->chi2_x;
z[CHI2_Y] = commondata->chi2_y;
z[CHI2_Z] = commondata->chi2_z;
z[OMEGA_PN] = commondata->initial_omega;
"""
    if enable_mean_axis:
        body += r"""
// The initial e_z axis is already unit and equals the first stored lnhat.
REAL z_mean[NUMVARS_SPIN];
memcpy(z_mean, z, sizeof(z_mean));
SEOBNRv5_quasi_precessing_spin_angular_momentum(z_mean, L, commondata);
"""
    else:
        body += r"""
SEOBNRv5_quasi_precessing_spin_angular_momentum(z, L, commondata);
"""
    body += """
int rhs_status[1] = {GSL_SUCCESS};
char rhs_name[] = "gsl_odeiv2_evolve_apply";

// Step 2: Set the adaptive step size from the orbital frequency.
"""
    body += f"""
REAL h = 2 * M_PI / commondata->initial_omega / {initial_step_divisor:.17g};
"""
    body += """

// Step 3: Allocate temporary spin-dynamics sample buffers at a modest fixed
// capacity and grow them geometrically (Step 5.a) instead of reserving a
// full-duration sample count for all seventeen arrays. Each array is
// allocated through a table of its address and name so a failure partway
// through frees exactly the arrays already allocated before this one.
size_t bufferlength = 4096;
REAL *chi1_lnhat, *chi2_lnhat, *chi1_l, *chi2_l, *chi1_x, *chi1_y, *chi1_z, *chi2_x, *chi2_y, *chi2_z, *lnhat_x, *lnhat_y, *lnhat_z, *L_x, *L_y, *L_z, *omega;
REAL **restrict spin_dynamics_bufs[17] = {&chi1_lnhat, &chi2_lnhat, &chi1_l, &chi2_l, &chi1_x, &chi1_y, &chi1_z, &chi2_x, &chi2_y, &chi2_z, &lnhat_x, &lnhat_y, &lnhat_z, &L_x, &L_y, &L_z, &omega};
const char *restrict spin_dynamics_buf_names[17] = {"chi1_lnhat", "chi2_lnhat", "chi1_l", "chi2_l", "chi1_x", "chi1_y", "chi1_z", "chi2_x", "chi2_y", "chi2_z", "lnhat_x", "lnhat_y", "lnhat_z", "L_x", "L_y", "L_z", "omega"};
for (size_t buf_idx = 0; buf_idx < 17; buf_idx++){
  *(spin_dynamics_bufs[buf_idx]) = (REAL *)malloc(bufferlength * sizeof(REAL));
  if (*(spin_dynamics_bufs[buf_idx]) == NULL){
    fprintf(stderr,"Error: in SEOBNRv5_quasi_precessing_spin_dynamics(), malloc() failed for %s\\n", spin_dynamics_buf_names[buf_idx]);
    for (size_t freed_idx = 0; freed_idx < buf_idx; freed_idx++){
      free(*(spin_dynamics_bufs[freed_idx]));
    } // END LOOP: for freed_idx over allocated buffers
    exit(1);
  } // END IF: allocation of spin_dynamics_bufs[buf_idx] failed
} // END LOOP: for buf_idx over spin buffers
size_t nsteps = 0;

// Step 4: Store the initial spin-dynamics sample.
chi1_lnhat[nsteps] = z[LN_X]*z[CHI1_X] + z[LN_Y]*z[CHI1_Y] + z[LN_Z]*z[CHI1_Z];
REAL L_mod_inv = 1./sqrt(L[0]*L[0] + L[1]*L[1] + L[2]*L[2]);
status = SEOBNRv5_quasi_precessing_spin_equations(t, z, dzdt, commondata);
chi2_lnhat[nsteps] = z[LN_X]*z[CHI2_X] + z[LN_Y]*z[CHI2_Y] + z[LN_Z]*z[CHI2_Z];
chi1_l[nsteps] = (z[CHI1_X]*L[0] + z[CHI1_Y]*L[1] + z[CHI1_Z]*L[2])*L_mod_inv;
chi2_l[nsteps] = (z[CHI2_X]*L[0] + z[CHI2_Y]*L[1] + z[CHI2_Z]*L[2])*L_mod_inv;
chi1_x[nsteps] = z[CHI1_X];
chi1_y[nsteps] = z[CHI1_Y];
chi1_z[nsteps] = z[CHI1_Z];
chi2_x[nsteps] = z[CHI2_X];
chi2_y[nsteps] = z[CHI2_Y];
chi2_z[nsteps] = z[CHI2_Z];
REAL ln_mod_inv = 1./sqrt(z[LN_X]*z[LN_X] + z[LN_Y]*z[LN_Y] + z[LN_Z]*z[LN_Z]);
lnhat_x[nsteps] = z[LN_X]*ln_mod_inv;
lnhat_y[nsteps] = z[LN_Y]*ln_mod_inv;
lnhat_z[nsteps] = z[LN_Z]*ln_mod_inv;
L_x[nsteps] = L[0];
L_y[nsteps] = L[1];
L_z[nsteps] = L[2];
omega[nsteps] = z[OMEGA_PN];
nsteps++;
REAL Omega_previous = commondata->initial_omega;
REAL time_previous = t;
REAL r, v, Omega;

while (t < tmax && stop == 0) {
  // Step 5: Advance the spin ODE state by one adaptive step.
  status = gsl_odeiv2_evolve_apply(e, c, s, &sys, &t, tmax, &h, z);
  handle_gsl_return_status(status,rhs_status,1,rhs_name);

  // Step 5.a: Grow all spin-dynamics sample buffers when needed.
  if (nsteps >= bufferlength) {
    bufferlength = 2 * bufferlength;
    chi1_lnhat = seobnr_realloc_real_or_exit(chi1_lnhat, bufferlength);
    chi2_lnhat = seobnr_realloc_real_or_exit(chi2_lnhat, bufferlength);
    chi1_l = seobnr_realloc_real_or_exit(chi1_l, bufferlength);
    chi2_l = seobnr_realloc_real_or_exit(chi2_l, bufferlength);
    chi1_x = seobnr_realloc_real_or_exit(chi1_x, bufferlength);
    chi1_y = seobnr_realloc_real_or_exit(chi1_y, bufferlength);
    chi1_z = seobnr_realloc_real_or_exit(chi1_z, bufferlength);
    chi2_x = seobnr_realloc_real_or_exit(chi2_x, bufferlength);
    chi2_y = seobnr_realloc_real_or_exit(chi2_y, bufferlength);
    chi2_z = seobnr_realloc_real_or_exit(chi2_z, bufferlength);
    lnhat_x = seobnr_realloc_real_or_exit(lnhat_x, bufferlength);
    lnhat_y = seobnr_realloc_real_or_exit(lnhat_y, bufferlength);
    lnhat_z = seobnr_realloc_real_or_exit(lnhat_z, bufferlength);
    L_x = seobnr_realloc_real_or_exit(L_x, bufferlength);
    L_y = seobnr_realloc_real_or_exit(L_y, bufferlength);
    L_z = seobnr_realloc_real_or_exit(L_z, bufferlength);
    omega = seobnr_realloc_real_or_exit(omega, bufferlength);
  } // END IF: spin-dynamics output buffers need growth

  // Step 5.b: Store the current spin-dynamics sample.
"""
    if enable_mean_axis:
        body += r"""
  ln_mod_inv = 1./sqrt(z[LN_X]*z[LN_X] + z[LN_Y]*z[LN_Y] + z[LN_Z]*z[LN_Z]);
  lnhat_x[nsteps] = z[LN_X]*ln_mod_inv;
  lnhat_y[nsteps] = z[LN_Y]*ln_mod_inv;
  lnhat_z[nsteps] = z[LN_Z]*ln_mod_inv;
  // Diagnostic reduced Eq. (65) uses the stored unit axis, never a modified ODE state.
  memcpy(z_mean, z, sizeof(z_mean));
  z_mean[LN_X] = lnhat_x[nsteps];
  z_mean[LN_Y] = lnhat_y[nsteps];
  z_mean[LN_Z] = lnhat_z[nsteps];
  SEOBNRv5_quasi_precessing_spin_angular_momentum(z_mean, L, commondata);
"""
    else:
        body += r"""
  SEOBNRv5_quasi_precessing_spin_angular_momentum(z, L, commondata);
"""
    body += """
  L_mod_inv = 1./sqrt(L[0]*L[0] + L[1]*L[1] + L[2]*L[2]);
  L_x[nsteps] = L[0];
  L_y[nsteps] = L[1];
  L_z[nsteps] = L[2];
"""
    if not enable_mean_axis:
        body += r"""
  ln_mod_inv = 1./sqrt(z[LN_X]*z[LN_X] + z[LN_Y]*z[LN_Y] + z[LN_Z]*z[LN_Z]);
  lnhat_x[nsteps] = z[LN_X]*ln_mod_inv;
  lnhat_y[nsteps] = z[LN_Y]*ln_mod_inv;
  lnhat_z[nsteps] = z[LN_Z]*ln_mod_inv;
"""
    body += """
  chi1_lnhat[nsteps] = lnhat_x[nsteps]*z[CHI1_X] + lnhat_y[nsteps]*z[CHI1_Y] + lnhat_z[nsteps]*z[CHI1_Z];
  chi2_lnhat[nsteps] = lnhat_x[nsteps]*z[CHI2_X] + lnhat_y[nsteps]*z[CHI2_Y] + lnhat_z[nsteps]*z[CHI2_Z];
  chi1_l[nsteps] = (z[CHI1_X]*L[0] + z[CHI1_Y]*L[1] + z[CHI1_Z]*L[2])*L_mod_inv;
  chi2_l[nsteps] = (z[CHI2_X]*L[0] + z[CHI2_Y]*L[1] + z[CHI2_Z]*L[2])*L_mod_inv;
  chi1_x[nsteps] = z[CHI1_X];
  chi1_y[nsteps] = z[CHI1_Y];
  chi1_z[nsteps] = z[CHI1_Z];
  chi2_x[nsteps] = z[CHI2_X];
  chi2_y[nsteps] = z[CHI2_Y];
  chi2_z[nsteps] = z[CHI2_Z];
  omega[nsteps] = z[OMEGA_PN];
  nsteps++;

  // Step 5.c: Evaluate spin-dynamics stop conditions.
  Omega = omega[nsteps - 1];
  r = pow(Omega, -2.0 / 3.0);
  v = 1.0 / sqrt(r);
  // superluminal velocity
  if (v > 1.0) {
    break;
  }
  // decrease in frequency: Omega peak stop = index of omega
  if (Omega < Omega_previous || (Omega - Omega_previous < 1e-9 && r < 6.)) {
    stop = OMEGA_PN;
    break;
  }
  // empirical upper bound on the frequency
  if (Omega > 0.35) {
    break;
  }
  Omega_previous = Omega;
  time_previous = t;
} // END WHILE: integrating spin dynamics until a stop condition is reached

// Step 6: Free the GSL ODE solver state.
gsl_odeiv2_control_free(c);
gsl_odeiv2_step_free(s);
gsl_odeiv2_evolve_free(e);

// Step 7: Remove the final sample if it corresponds to a peak stop or tiny step.
REAL dt_last = t - time_previous;
if (stop == OMEGA_PN || dt_last < 1e-12){
  nsteps--;
}

commondata->omega_spin_min = nsteps > 0 ? omega[0] : commondata->initial_omega;
commondata->omega_spin_max = nsteps > 0 ? omega[nsteps - 1] : commondata->initial_omega;

"""
    if enable_mean_axis:
        body += r"""
// Step 7.a: Evaluate PN frequency derivatives at the retained knots only.
if (nsteps > SIZE_MAX / sizeof(REAL) / 9) {
  fprintf(stderr, "Error: in SEOBNRv5_quasi_precessing_spin_dynamics(), spin_domega allocation size overflows\n");
  exit(EXIT_FAILURE);
} // END IF: derivative buffer size overflows
commondata->spin_domega = (REAL *)malloc(9 * nsteps * sizeof(REAL));
if (commondata->spin_domega == NULL) {
  fprintf(stderr, "Error: in SEOBNRv5_quasi_precessing_spin_dynamics(), malloc() failed for spin_domega\n");
  exit(EXIT_FAILURE);
} // END IF: derivative buffer allocation failed
for (size_t knot = 0; knot < nsteps; knot++) {
  z_mean[LN_X] = lnhat_x[knot];
  z_mean[LN_Y] = lnhat_y[knot];
  z_mean[LN_Z] = lnhat_z[knot];
  z_mean[CHI1_X] = chi1_x[knot];
  z_mean[CHI1_Y] = chi1_y[knot];
  z_mean[CHI1_Z] = chi1_z[knot];
  z_mean[CHI2_X] = chi2_x[knot];
  z_mean[CHI2_Y] = chi2_y[knot];
  z_mean[CHI2_Z] = chi2_z[knot];
  z_mean[OMEGA_PN] = omega[knot];
  // The PN RHS is autonomous; its time argument is unused.
  SEOBNRv5_quasi_precessing_spin_equations(0.0, z_mean, dzdt, commondata);
  for (size_t component = 0; component < 9; component++)
    commondata->spin_domega[9 * knot + component] = dzdt[component] / dzdt[OMEGA_PN];
} // END LOOP: retained PN frequency knots
"""
    body += """
// Step 8: Allocate output splines on commondata.
commondata->chi1_lnhat.spline = gsl_spline_alloc(gsl_interp_cspline, nsteps);
commondata->chi1_lnhat.acc = gsl_interp_accel_alloc();
commondata->chi2_lnhat.spline = gsl_spline_alloc(gsl_interp_cspline, nsteps);
commondata->chi2_lnhat.acc = gsl_interp_accel_alloc();
commondata->chi1_l.spline = gsl_spline_alloc(gsl_interp_cspline, nsteps);
commondata->chi1_l.acc = gsl_interp_accel_alloc();
commondata->chi2_l.spline = gsl_spline_alloc(gsl_interp_cspline, nsteps);
commondata->chi2_l.acc = gsl_interp_accel_alloc();
commondata->chi1_x_spline.spline = gsl_spline_alloc(gsl_interp_cspline, nsteps);
commondata->chi1_x_spline.acc = gsl_interp_accel_alloc();
commondata->chi1_y_spline.spline = gsl_spline_alloc(gsl_interp_cspline, nsteps);
commondata->chi1_y_spline.acc = gsl_interp_accel_alloc();
commondata->chi1_z_spline.spline = gsl_spline_alloc(gsl_interp_cspline, nsteps);
commondata->chi1_z_spline.acc = gsl_interp_accel_alloc();
commondata->chi2_x_spline.spline = gsl_spline_alloc(gsl_interp_cspline, nsteps);
commondata->chi2_x_spline.acc = gsl_interp_accel_alloc();
commondata->chi2_y_spline.spline = gsl_spline_alloc(gsl_interp_cspline, nsteps);
commondata->chi2_y_spline.acc = gsl_interp_accel_alloc();
commondata->chi2_z_spline.spline = gsl_spline_alloc(gsl_interp_cspline, nsteps);
commondata->chi2_z_spline.acc = gsl_interp_accel_alloc();
commondata->lnhat_x.spline = gsl_spline_alloc(gsl_interp_cspline, nsteps);
commondata->lnhat_x.acc = gsl_interp_accel_alloc();
commondata->lnhat_y.spline = gsl_spline_alloc(gsl_interp_cspline, nsteps);
commondata->lnhat_y.acc = gsl_interp_accel_alloc();
commondata->lnhat_z.spline = gsl_spline_alloc(gsl_interp_cspline, nsteps);
commondata->lnhat_z.acc = gsl_interp_accel_alloc();
commondata->L_x.spline = gsl_spline_alloc(gsl_interp_cspline, nsteps);
commondata->L_x.acc = gsl_interp_accel_alloc();
commondata->L_y.spline = gsl_spline_alloc(gsl_interp_cspline, nsteps);
commondata->L_y.acc = gsl_interp_accel_alloc();
commondata->L_z.spline = gsl_spline_alloc(gsl_interp_cspline, nsteps);
commondata->L_z.acc = gsl_interp_accel_alloc();
if (commondata->chi1_lnhat.spline == NULL || commondata->chi1_lnhat.acc == NULL ||
    commondata->chi2_lnhat.spline == NULL || commondata->chi2_lnhat.acc == NULL ||
    commondata->chi1_l.spline == NULL || commondata->chi1_l.acc == NULL ||
    commondata->chi2_l.spline == NULL || commondata->chi2_l.acc == NULL ||
    commondata->chi1_x_spline.spline == NULL || commondata->chi1_x_spline.acc == NULL ||
    commondata->chi1_y_spline.spline == NULL || commondata->chi1_y_spline.acc == NULL ||
    commondata->chi1_z_spline.spline == NULL || commondata->chi1_z_spline.acc == NULL ||
    commondata->chi2_x_spline.spline == NULL || commondata->chi2_x_spline.acc == NULL ||
    commondata->chi2_y_spline.spline == NULL || commondata->chi2_y_spline.acc == NULL ||
    commondata->chi2_z_spline.spline == NULL || commondata->chi2_z_spline.acc == NULL ||
    commondata->lnhat_x.spline == NULL || commondata->lnhat_x.acc == NULL ||
    commondata->lnhat_y.spline == NULL || commondata->lnhat_y.acc == NULL ||
    commondata->lnhat_z.spline == NULL || commondata->lnhat_z.acc == NULL ||
    commondata->L_x.spline == NULL || commondata->L_x.acc == NULL ||
    commondata->L_y.spline == NULL || commondata->L_y.acc == NULL ||
    commondata->L_z.spline == NULL || commondata->L_z.acc == NULL) {
  fprintf(stderr, "Error: in SEOBNRv5_quasi_precessing_spin_dynamics(), spin spline allocation failed\\n");
  exit(1);
} // END IF: spin spline allocation failed

gsl_spline_init(commondata->chi1_lnhat.spline, omega, chi1_lnhat, nsteps);
gsl_spline_init(commondata->chi2_lnhat.spline, omega, chi2_lnhat, nsteps);
gsl_spline_init(commondata->chi1_l.spline, omega, chi1_l, nsteps);
gsl_spline_init(commondata->chi2_l.spline, omega, chi2_l, nsteps);
gsl_spline_init(commondata->chi1_x_spline.spline, omega, chi1_x, nsteps);
gsl_spline_init(commondata->chi1_y_spline.spline, omega, chi1_y, nsteps);
gsl_spline_init(commondata->chi1_z_spline.spline, omega, chi1_z, nsteps);
gsl_spline_init(commondata->chi2_x_spline.spline, omega, chi2_x, nsteps);
gsl_spline_init(commondata->chi2_y_spline.spline, omega, chi2_y, nsteps);
gsl_spline_init(commondata->chi2_z_spline.spline, omega, chi2_z, nsteps);
gsl_spline_init(commondata->lnhat_x.spline, omega, lnhat_x, nsteps);
gsl_spline_init(commondata->lnhat_y.spline, omega, lnhat_y, nsteps);
gsl_spline_init(commondata->lnhat_z.spline, omega, lnhat_z, nsteps);
gsl_spline_init(commondata->L_x.spline, omega, L_x, nsteps);
gsl_spline_init(commondata->L_y.spline, omega, L_y, nsteps);
gsl_spline_init(commondata->L_z.spline, omega, L_z, nsteps);

// Step 9: Free temporary spin-dynamics sample buffers.
free(chi1_lnhat);
free(chi2_lnhat);
free(chi1_l);
free(chi2_l);
free(chi1_x);
free(chi1_y);
free(chi1_z);
free(chi2_x);
free(chi2_y);
free(chi2_z);
free(lnhat_x);
free(lnhat_y);
free(lnhat_z);
free(L_x);
free(L_y);
free(L_z);
free(omega);
"""
    cfc.register_CFunction(
        subdirectory="dynamics",
        includes=includes,
        desc=desc,
        cfunc_type=cfunc_type,
        name=name,
        params=params,
        prefunc=prefunc,
        include_CodeParameters_h=False,
        body=body,
    )

    # Both orbital generation and numerical checks use this PN storage cleanup.
    desc = """
Release all SEOBNRv5 PN spin splines, accelerators, and frequency derivatives.

@param[in,out] commondata PN interpolation storage; freed pointers are reset to NULL.
"""
    cfunc_type = "void"
    name = "SEOBNRv5_quasi_precessing_spin_dynamics_free"
    params = "commondata_struct *restrict commondata"
    body = ""
    for spline in spline_names:
        body += rf"""
if (commondata->{spline}.spline != NULL)
  gsl_spline_free(commondata->{spline}.spline);
if (commondata->{spline}.acc != NULL)
  gsl_interp_accel_free(commondata->{spline}.acc);
commondata->{spline}.spline = NULL;
commondata->{spline}.acc = NULL;
"""
    body += r"""
free(commondata->spin_domega);
commondata->spin_domega = NULL;
"""
    cfc.register_CFunction(
        subdirectory="dynamics",
        includes=includes,
        desc=desc,
        cfunc_type=cfunc_type,
        name=name,
        params=params,
        include_CodeParameters_h=False,
        body=body,
    )
    return pcg.NRPyEnv()
