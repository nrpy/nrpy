"""
Interpolate metric point values to cell faces with fourth-order accuracy on smooth data.

Author: Terrence Pierre Jacques
        terrencepierrej **at** gmail **dot* com
"""

from inspect import currentframe as cfr
from types import FrameType as FT
from typing import Union, cast

import nrpy.c_function as cfc
import nrpy.helpers.parallel_codegen as pcg
import nrpy.params as par
from nrpy.infrastructures.BHaH.GRoovy import fluid

_FACE_FIELDS = (
    "ALPHA_FACEGF",
    "VET_FACEU0GF",
    "VET_FACEU1GF",
    "VET_FACEU2GF",
    "H_FACEDD00GF",
    "H_FACEDD01GF",
    "H_FACEDD02GF",
    "H_FACEDD11GF",
    "H_FACEDD12GF",
    "H_FACEDD22GF",
    "CF_FACEGF",
)


def rescaled_metric_prefunc() -> str:
    """
    Generate the ADM metric in the rescaled orthogonal reference basis.

    :return: C helper checking the lapse and Sylvester's criterion before inversion.
    """
    cf_choice = par.parval_from_str("EvolvedConformalFactor_cf")
    exp4phi = {"W": "1.0/(cf*cf)", "chi": "1.0/cf", "phi": "exp(4.0*cf)"}[cf_choice]
    cf_check = "" if cf_choice == "phi" else "if (cf <= 0.0) return false;"
    return rf"""
static inline bool groovy_rescaled_metric(const double q[11], ghl_metric_quantities *metric) {{
  for (int n = 0; n < 11; ++n)
    if (!isfinite(q[n])) return false;

  const double alpha = q[0], cf = q[10];
  if (alpha <= 0.0) return false;
  {cf_check}
  const double scale = {exp4phi};
  if (!isfinite(scale) || scale <= 0.0) return false;

  // gamma_ij = exp(4 phi) (delta_ij + h_ij) in the rescaled basis.
  const double xx = scale*(1.0 + q[4]), xy = scale*q[5], xz = scale*q[6];
  const double yy = scale*(1.0 + q[7]), yz = scale*q[8], zz = scale*(1.0 + q[9]);
  const double minor = xx*yy - xy*xy;
  const double det = xx*(yy*zz - yz*yz) + xy*(yz*xz - xy*zz) + xz*(xy*yz - yy*xz);
  if (xx <= 0.0 || !isfinite(minor) || minor <= 0.0 || !isfinite(det) || det <= 0.0)
    return false;

  ghl_initialize_metric(alpha, q[1], q[2], q[3], xx, xy, xz, yy, yz, zz, metric);
  for (int i = 0; i < 3; ++i)
    for (int j = i; j < 3; ++j)
      if (!isfinite(metric->gammaUU[i][j])) return false;
  return isfinite(metric->lapseinv2) && metric->lapseinv2 > 0.0;
}}
"""


def read_face_metric() -> str:
    """
    Read the interpolated face fields at the current grid index.

    :return: C declarations of the face data and checked GRHayL metric.
    """
    reads = ", ".join(f"auxevol_gfs[IDX4pt({gf}, index)]" for gf in _FACE_FIELDS)
    return rf"""
    const double face[11] = {{{reads}}};
    ghl_metric_quantities metric;
    if (!groovy_rescaled_metric(face, &metric))
      ghl_error("Invalid face metric at index %d\n", index);
"""


def register_CFunction_interpolate_metric_gfs_to_cell_faces(
    evolving_spacetime: bool = True,
) -> Union[None, pcg.NRPyEnv_type]:
    """
    Register cubic interpolation of metric point values to the face at i-1/2.

    :param evolving_spacetime: Read evolving metric fields from in_gfs or fixed fields from auxevol_gfs.
    :return: None in the registration phase, otherwise the updated NRPy environment.
    """
    fluid.check_config()
    if pcg.pcg_registration_phase():
        pcg.register_func_call(f"{__name__}.{cast(FT, cfr()).f_code.co_name}", locals())
        return None

    fluid.require_metric("EVOL" if evolving_spacetime else "AUXEVOL")
    inputs = "in_gfs" if evolving_spacetime else "auxevol_gfs"
    cell_fields = ", ".join(gf.replace("_FACE", "") for gf in _FACE_FIELDS)
    body = rf"""
#if NGHOSTS < 2
#error "Cubic face interpolation requires at least two ghost layers"
#endif
    const int cell_gfs[11] = {{{cell_fields}}};
    const int face_gfs[11] = {{{", ".join(_FACE_FIELDS)}}};
    const int d0 = flux_dirn == 0, d1 = flux_dirn == 1, d2 = flux_dirn == 2;

    #pragma omp parallel for
    LOOP_REGION(NGHOSTS, Nxx_plus_2NGHOSTS0-NGHOSTS+d0,
                NGHOSTS, Nxx_plus_2NGHOSTS1-NGHOSTS+d1,
                NGHOSTS, Nxx_plus_2NGHOSTS2-NGHOSTS+d2) {{
      // A thread owns all fields on one face, including any linear retry.
      double face[11];
      bool valid = false;
      for (int order = 4; order >= 2 && !valid; order -= 2) {{
        for (int n = 0; n < 11; ++n) {{
          const int gf = cell_gfs[n];
          const double qm1 = {inputs}[IDX4(gf,i0-d0,i1-d1,i2-d2)];
          const double qp0 = {inputs}[IDX4(gf,i0,i1,i2)];
          if (order == 4) {{
            const double qm2 = {inputs}[IDX4(gf,i0-2*d0,i1-2*d1,i2-2*d2)];
            const double qp1 = {inputs}[IDX4(gf,i0+d0,i1+d1,i2+d2)];
            face[n] = (-qm2 + 9.0*qm1 + 9.0*qp0 - qp1)/16.0;
          }} else {{
            face[n] = 0.5*qm1 + 0.5*qp0;
          }}
        }}
        ghl_metric_quantities metric;
        valid = groovy_rescaled_metric(face, &metric);
      }}
      if (!valid)
        ghl_error("Invalid cubic and linear metric at (%d,%d,%d), direction %d\n", i0,i1,i2,flux_dirn);
      for (int n = 0; n < 11; ++n)
        auxevol_gfs[IDX4(face_gfs[n],i0,i1,i2)] = face[n];
    }}
"""
    cfc.register_CFunction(
        include_CodeParameters_h=True,
        includes=["BHaH_defines.h", "BHaH_function_prototypes.h"],
        desc="Interpolate metric point values to cell faces",
        cfunc_type="void",
        name="interpolate_metric_gfs_to_cell_faces",
        params="const commondata_struct *restrict commondata, const params_struct *params, const int flux_dirn, const REAL *restrict in_gfs, REAL *auxevol_gfs",
        prefunc=rescaled_metric_prefunc(),
        body=body,
    )
    return pcg.NRPyEnv()
