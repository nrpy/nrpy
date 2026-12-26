"""
Check GRoovy gridfunctions and generate metric, velocity and thermodynamic calculations.

Author: Zachariah B. Etienne
        zachetie **at** gmail **dot* com
"""

from typing import List

import nrpy.grid as gri
import nrpy.params as par
from nrpy.infrastructures.BHaH.BHaH_defines_h import register_BHaH_defines

FACE_METRIC_GFS = (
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
CELL_METRIC_GFS = tuple(gf.replace("_FACE", "") for gf in FACE_METRIC_GFS)


def check_config(coords: str = "") -> None:
    """
    Check the scalar GRHayL interface before registering a kernel.

    :param coords: Coordinate system, if the kernel depends on it.
    :raises ValueError: For unsupported precision, geometry or execution modes.
    """
    if par.parval_from_str("parallelization") == "cuda":
        raise ValueError("GRoovy requires scalar CPU kernels")
    if par.parval_from_str("fp_type") != "double":
        raise ValueError("GRoovy requires double precision for GRHayL")
    if coords.startswith("GeneralRFM"):
        raise ValueError("GRoovy requires an orthogonal reference metric")


def require_fields(names: List[str], group: str) -> None:
    """
    Verify gridfunction names and storage before emitting array accesses.

    :param names: Required gridfunction names.
    :param group: Expected storage group.
    :raises ValueError: When a gridfunction is absent or in the wrong group.
    """
    for name in names:
        field = gri.glb_gridfcs_dict.get(name)
        if field is None or field.group != group:
            raise ValueError(
                f"GRoovy requires {name} in {group}. Register gridfunctions first and reset cached BSSN quantities if clearing the registry."
            )


def require_metric(group: str) -> None:
    """
    Check lapse, shift and the conformal metric.

    :param group: Storage for the metric fields.
    """
    require_fields(
        [
            "alpha",
            "cf",
            "vetU0",
            "vetU1",
            "vetU2",
            "hDD00",
            "hDD01",
            "hDD02",
            "hDD11",
            "hDD12",
            "hDD22",
        ],
        group,
    )


def metric_array() -> str:
    """
    Choose the array used by the registered lapse, shift and metric.

    :return: C array name in a pointwise GRoovy kernel.
    """
    lapse = gri.glb_gridfcs_dict.get("alpha")
    fixed = lapse is not None and lapse.group == "AUXEVOL"
    require_metric("AUXEVOL" if fixed else "EVOL")
    return "auxevol_gfs" if fixed else "in_gfs"


def require_conservatives(temperature: bool, entropy: bool) -> None:
    """
    Check the fields read or written by the conservative basis transforms.

    :param temperature: Include electron density.
    :param entropy: Include densitized entropy.
    """
    names = [
        "rho_star",
        "tau_tilde",
        "rescaledstildeD0",
        "rescaledstildeD1",
        "rescaledstildeD2",
    ]
    if temperature:
        names.append("Ye_star")
    if entropy:
        names.append("S_star")
    require_fields(names, "EVOL")


def require_primitives(temperature: bool, entropy: bool) -> None:
    """
    Check the fields copied into a primitive state.

    :param temperature: Include tabulated composition and temperature.
    :param entropy: Include entropy.
    """
    names = ["rhob", "P", "rescaledvU0", "rescaledvU1", "rescaledvU2"]
    if temperature:
        names.extend(["Ye", "temperature"])
    if entropy:
        names.append("S")
    require_fields(names, "AUXEVOL")


def register_rescaled_metric() -> None:
    """
    Define the inline GRHayL metric initializer once in BHaH_defines.h.

    Call after parallel registration. The project's additional includes supply
    ghl.h before BHaH emits the GRoovy definitions.
    """
    if __name__ in par.glb_extras_dict.get("BHaH_defines", {}):
        return

    cf_choice = par.parval_from_str("EvolvedConformalFactor_cf")
    exp4phi = {"W": "1.0/(cf*cf)", "chi": "1.0/cf", "phi": "exp(4.0*cf)"}[cf_choice]
    cf_check = "" if cf_choice == "phi" else "if (cf <= 0.0) return false;"
    definition = rf"""
/**
 * Construct the ADM metric in the rescaled orthogonal basis.
 *
 * @param[in] q Lapse, rescaled shift, six independent hDD components and conformal variable.
 * @param[out] metric GRHayL metric and inverse on success.
 * @return True for a finite positive lapse, positive-definite spatial metric and finite inverse.
 */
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
}} // END FUNCTION: groovy_rescaled_metric
"""
    register_BHaH_defines(__name__, definition)


def read_face_metric() -> str:
    """
    Read the interpolated face fields at the current grid index.

    :return: C declarations of the face data and checked GRHayL metric.
    """
    reads = ", ".join(f"auxevol_gfs[IDX4pt({gf}, index)]" for gf in FACE_METRIC_GFS)
    return rf"""
    const double face[11] = {{{reads}}};
    ghl_metric_quantities metric;
    if (!groovy_rescaled_metric(face, &metric))
      ghl_error("Invalid face metric at index %d\n", index);
"""


def normalize_velocity(metric: str) -> str:
    """
    Limit the transport velocity and refresh u^0 using the current metric.

    :param metric: Array holding metric fields.
    :return: C call in the rescaled basis.
    """
    args = [f"{metric}[IDX4({gf},i0,i1,i2)]" for gf in CELL_METRIC_GFS]
    args.extend(
        f"&auxevol_gfs[IDX4({name}GF,i0,i1,i2)]"
        for name in ["RESCALEDVU0", "RESCALEDVU1", "RESCALEDVU2", "U4UT"]
    )
    return f"compute_up_index_velocity_time_component_pointwise(&commondata->ghl_params, {', '.join(args)});\n"


def cell_thermodynamics(temperature: bool, entropy: bool) -> str:
    """
    Evaluate the EOS before the generated expressions load cell data.

    :param temperature: Evaluate the tabulated EOS at the supplied temperature.
    :param entropy: Check the transported entropy.
    :return: C code to compute enthalpy and synchronize bounded EOS fields.
    """
    code = r"""
    ghl_primitive_quantities prims = {0};
    prims.rho = auxevol_gfs[IDX4(RHOBGF,i0,i1,i2)];
    if (!isfinite(prims.rho) || prims.rho <= 0)
      ghl_error("Invalid density at (%d,%d,%d)\n", i0,i1,i2);
"""
    if entropy:
        code += r"""
    if (!isfinite(auxevol_gfs[IDX4(SGF,i0,i1,i2)]))
      ghl_error("Invalid entropy at (%d,%d,%d)\n", i0,i1,i2);
"""
    if temperature:
        code += r"""
    prims.Y_e = auxevol_gfs[IDX4(YEGF,i0,i1,i2)];
    prims.temperature = auxevol_gfs[IDX4(TEMPERATUREGF,i0,i1,i2)];
    if (eos->eos_type != ghl_eos_tabulated || !isfinite(prims.Y_e) || !isfinite(prims.temperature))
      ghl_error("Invalid tabulated EOS state at (%d,%d,%d)\n", i0,i1,i2);
"""
    else:
        code += r"""
    prims.press = auxevol_gfs[IDX4(PGF,i0,i1,i2)];
    if (eos->eos_type == ghl_eos_tabulated || !isfinite(prims.press))
      ghl_error("Invalid pressure or EOS at (%d,%d,%d)\n", i0,i1,i2);
"""
    code += r"""
    double h, cs2;
    if (ghl_compute_h_and_cs2(eos,&prims,&h,&cs2) || !isfinite(h) || h <= 0 ||
        !isfinite(cs2) || !isfinite(prims.press))
      ghl_error("Enthalpy evaluation failed at (%d,%d,%d)\n", i0,i1,i2);
"""
    if temperature:
        code += r"""
    if (!isfinite(prims.eps))
      ghl_error("Invalid specific energy at (%d,%d,%d)\n", i0,i1,i2);
    auxevol_gfs[IDX4(RHOBGF,i0,i1,i2)] = prims.rho;
    auxevol_gfs[IDX4(YEGF,i0,i1,i2)] = prims.Y_e;
    auxevol_gfs[IDX4(TEMPERATUREGF,i0,i1,i2)] = prims.temperature;
    auxevol_gfs[IDX4(PGF,i0,i1,i2)] = prims.press;
"""
    return code
