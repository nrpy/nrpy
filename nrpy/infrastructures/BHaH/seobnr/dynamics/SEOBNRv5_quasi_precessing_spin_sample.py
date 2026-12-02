"""
Register frequency sampling of the SEOBNRv5 PN spin and orbital-axis state.

The mean-axis selection uses local four-knot Hermite interpolation with PN
frequency derivatives at the retained ODE knots, then reconstructs reduced
Eq. (65) and all projections from the same vectors. The default returns the
separate natural-cubic spline values.
Equations refer to Khalil et al., https://arxiv.org/pdf/2303.18143v2.

Authors: Siddharth Mahesh
         sm0193 **at** mix **dot** wvu **dot** edu
         Zachariah B. Etienne
         zachetie **at** gmail **dot* com
"""

from inspect import currentframe as cfr
from types import FrameType as FT
from typing import Union, cast

import nrpy.c_function as cfc
import nrpy.helpers.parallel_codegen as pcg
from nrpy.infrastructures.BHaH.BHaH_defines_h import register_BHaH_defines


def register_CFunction_SEOBNRv5_quasi_precessing_spin_sample(
    enable_mean_axis: bool = False,
) -> Union[None, pcg.NRPyEnv_type]:
    """
    Register sampling of dimensionless spins, orbital axes, and spin projections.

    The central spin-dynamics registration supplies the splines and matching
    RHS selection. In mean-axis generation, local Hermite interpolation uses
    the stored values and dy/domega = y_dot/omega_dot for lnhat, chi1, and chi2
    at four consecutive retained knots enclosing the query. Their values and
    slopes define a unique polynomial of degree at most seven. Smaller
    initialized histories use all available knots and degree at most 2*N-1.
    All nine components share the same weights. Node offsets are centered on
    the query and scaled by the enclosing frequency interval width. Value
    weights are dimensionless; slope weights include that frequency width
    and multiply derivatives per dimensionless orbital frequency.

    The chirp must be invertible on the sampled interval, with nonzero
    omega_dot at its knots. For four knots, smooth frequency-indexed
    components, and exact values and slopes, the value error is eighth order
    in the stencil span; ODE and roundoff errors remain. Normalize lnhat and
    evaluate reduced Eq. (65) and the projections from that state. Spin norms
    retain their interpolation error, including for zero spins. All sixteen
    GSL splines remain the stored data and raw/diagnostic representation;
    the default sampler returns their values literally.

    :param enable_mean_axis: Reconstruct a consistent unit mean/model-axis state.
    :return: None if in registration phase, else the updated NRPy environment.
    """
    if pcg.pcg_registration_phase():
        pcg.register_func_call(f"{__name__}.{cast(FT, cfr()).f_code.co_name}", locals())
        return None

    register_BHaH_defines(
        __name__,
        """
// State at one orbital frequency: dimensionless chi_A and reduced Eq. (65) L/(M*mu).
// The sampler selects raw spline values or a consistent unit mean-axis state.
typedef struct {
  REAL chi1[3], chi2[3], lnhat[3], L[3];
  REAL chi1_lnhat, chi2_lnhat, chi1_l, chi2_l;
} SEOBNRv5_spin_state;
""",
    )
    includes = ["BHaH_defines.h", "BHaH_function_prototypes.h"]
    desc = """
Sample the SEOBNRv5 PN spin state at dimensionless orbital frequency omega.

Spins are dimensionless chi_A, with S_A = m_A^2 chi_A and m1 + m2 = 1.
L is the reduced canonical vector of Eq. (65), L/(M*mu).
"""
    if enable_mean_axis:
        desc += """
Interpolate the nine independent components with one local Hermite stencil
of four consecutive knots, or all knots for a smaller initialized history.
The values and PN frequency derivatives define a polynomial of degree at
most seven. Centered node offsets are scaled by the enclosing interval width;
dimensionless value weights and frequency-scaled slope weights are shared
by all components. Nonfinite frequencies and values outside the inclusive
stored interval are rejected with an error and EXIT_FAILURE.
Normalize the interpolated geometric mean/model axis and evaluate L and the
four spin projections from these same vectors. Spin magnitudes retain their
interpolation error. The model axis is an averaged state, not an instantaneous
unaveraged orbital direction.
"""
    else:
        desc += """
Return the sixteen independently interpolated spline values without changing
vector lengths or recomputing projections.
"""
    desc += """
@param[in,out] commondata PN splines, interpolation accelerators, and mass fractions.
@param omega Orbital frequency within the support established by the caller.
@param[out] spin Sampled spin vectors, orbital axes, and four projections.

@pre omega is within the initialized PN spline support.
"""
    if enable_mean_axis:
        desc += """
@pre All component arrays share at least two increasing, resolved frequency knots from the same PN integration.
@pre spin_domega contains PN frequency derivatives from an invertible chirp with nonzero omega_dot at the knots.
@pre The interpolated axis and reconstructed L are finite, resolved, and nonzero.
"""
    cfunc_type = "void"
    name = "SEOBNRv5_quasi_precessing_spin_sample"
    params = "commondata_struct *restrict commondata, const REAL omega, SEOBNRv5_spin_state *restrict spin"
    body = ""
    if enable_mean_axis:
        body += r"""
const REAL *restrict omega_knots = commondata->lnhat_x.spline->x;
const size_t nknots = commondata->lnhat_x.spline->size;
if (!isfinite(omega) || omega < omega_knots[0] || omega > omega_knots[nknots - 1]) {
  fprintf(stderr,
          "Error: in SEOBNRv5_quasi_precessing_spin_sample(), omega %.17g is nonfinite or outside PN support [%.17g, %.17g]\n",
          omega, omega_knots[0], omega_knots[nknots - 1]);
  exit(EXIT_FAILURE);
} // END IF: nonfinite or out-of-support frequency
// GSL selects the last interval at the inclusive final endpoint.
const size_t i = gsl_interp_accel_find(commondata->lnhat_x.acc, omega_knots, nknots, omega);
const REAL h = omega_knots[i + 1] - omega_knots[i];
// Select consecutive stored knots containing the enclosing interval.
const size_t npoints = nknots < 4 ? nknots : 4;
size_t first = i > 0 ? i - 1 : 0;
if (first > nknots - npoints)
  first = nknots - npoints;
size_t knot_index[4];
REAL offset[4], value_weight[4], slope_weight[4];
for (size_t a = 0; a < npoints; a++) {
  knot_index[a] = first + a;
  offset[a] = (omega_knots[knot_index[a]] - omega) / h;
} // END LOOP: selected knot indices and offsets
// Evaluate the Hermite basis at zero in these centered, scaled coordinates.
for (size_t a = 0; a < npoints; a++) {
  REAL lagrange = 1.0;
  REAL reciprocal_sum = 0.0;
  for (size_t b = 0; b < npoints; b++) {
    if (a != b) {
      const REAL separation = offset[a] - offset[b];
      lagrange *= -offset[b] / separation;
      reciprocal_sum += 1.0 / separation;
    } // END IF: distinct interpolation nodes
  } // END LOOP: other Hermite nodes
  const REAL lagrange_squared = lagrange * lagrange;
  value_weight[a] = (1.0 + 2.0 * offset[a] * reciprocal_sum) * lagrange_squared;
  // Restore the frequency width because stored slopes are dy/domega.
  slope_weight[a] = -h * offset[a] * lagrange_squared;
} // END LOOP: Hermite value and slope weights
"""
        for vector_index, vector in enumerate(("lnhat", "chi1", "chi2")):
            for index, axis in enumerate(("x", "y", "z")):
                spline = f"{vector}_{axis}" + ("_spline" if vector != "lnhat" else "")
                component = 3 * vector_index + index
                body += rf"""
spin->{vector}[{index}] = 0.0;
for (size_t a = 0; a < npoints; a++)
  spin->{vector}[{index}] += value_weight[a] * commondata->{spline}.spline->y[knot_index[a]]
    + slope_weight[a] * commondata->spin_domega[9 * knot_index[a] + {component}];
"""
        body += r"""
// Normalize only the returned axis; the interpolated dimensionless spins remain unchanged.
const REAL ln_mod_inv = 1./sqrt(spin->lnhat[0]*spin->lnhat[0] + spin->lnhat[1]*spin->lnhat[1] + spin->lnhat[2]*spin->lnhat[2]);
spin->lnhat[0] *= ln_mod_inv;
spin->lnhat[1] *= ln_mod_inv;
spin->lnhat[2] *= ln_mod_inv;

// Reduced Eq. (65) uses precisely the state returned by this sample.
REAL z[NUMVARS_SPIN];
z[LN_X] = spin->lnhat[0];
z[LN_Y] = spin->lnhat[1];
z[LN_Z] = spin->lnhat[2];
z[CHI1_X] = spin->chi1[0];
z[CHI1_Y] = spin->chi1[1];
z[CHI1_Z] = spin->chi1[2];
z[CHI2_X] = spin->chi2[0];
z[CHI2_Y] = spin->chi2[1];
z[CHI2_Z] = spin->chi2[2];
z[OMEGA_PN] = omega;
SEOBNRv5_quasi_precessing_spin_angular_momentum(z, spin->L, commondata);
const REAL L_mod_inv = 1./sqrt(spin->L[0]*spin->L[0] + spin->L[1]*spin->L[1] + spin->L[2]*spin->L[2]);
spin->chi1_lnhat = spin->chi1[0]*spin->lnhat[0] + spin->chi1[1]*spin->lnhat[1] + spin->chi1[2]*spin->lnhat[2];
spin->chi2_lnhat = spin->chi2[0]*spin->lnhat[0] + spin->chi2[1]*spin->lnhat[1] + spin->chi2[2]*spin->lnhat[2];
spin->chi1_l = (spin->chi1[0]*spin->L[0] + spin->chi1[1]*spin->L[1] + spin->chi1[2]*spin->L[2])*L_mod_inv;
spin->chi2_l = (spin->chi2[0]*spin->L[0] + spin->chi2[1]*spin->L[1] + spin->chi2[2]*spin->L[2])*L_mod_inv;
"""
    else:
        for vector in ("chi1", "chi2", "lnhat"):
            for index, axis in enumerate(("x", "y", "z")):
                spline = f"{vector}_{axis}" + ("_spline" if vector != "lnhat" else "")
                body += f"""
spin->{vector}[{index}] = gsl_spline_eval(commondata->{spline}.spline, omega, commondata->{spline}.acc);
"""
        for index, axis in enumerate(("x", "y", "z")):
            body += f"""
spin->L[{index}] = gsl_spline_eval(commondata->L_{axis}.spline, omega, commondata->L_{axis}.acc);
"""
        for projection in ("chi1_lnhat", "chi2_lnhat", "chi1_l", "chi2_l"):
            body += f"""
spin->{projection} = gsl_spline_eval(commondata->{projection}.spline, omega, commondata->{projection}.acc);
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
