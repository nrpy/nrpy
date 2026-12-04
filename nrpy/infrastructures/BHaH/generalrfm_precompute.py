# nrpy/infrastructures/BHaH/generalrfm_precompute.py
"""
Generate C functions that precompute GeneralRFM quantities into AUXEVOL gridfunctions.

Supports forward fisheye and inverse spheroidal fisheye GeneralRFM providers.

Design:
  * For GeneralRFM, ghat and derivatives are treated as fixed AUXEVOL gridfunctions.
  * Derived quantities (e.g., Gammahat*) are computed algebraically from ghat
    expressions and are not stored as AUXEVOL gridfunctions.
  * This module generates a C function that evaluates the analytic expressions
    (from the GeneralRFM provider) once per gridpoint and stores the results.

Note: CUDA is not yet supported for this precompute path.

Author: Nishita Jadoo
        njadoo@uidaho.edu
"""

from __future__ import annotations

from inspect import currentframe as cfr
from types import FrameType as FT
from typing import Iterator, Tuple, Union, cast

import nrpy.c_codegen as ccg
import nrpy.c_function as cfc
import nrpy.grid as gri
import nrpy.helpers.parallel_codegen as pcg
import nrpy.indexedexp as ixp
import nrpy.params as par
import nrpy.reference_metric as refmetric
from nrpy.infrastructures.BHaH import generalrfm_cart_to_xx, inverse_fisheye


def _access_auxevol_gf(
    name: str, i0: str = "i0", i1: str = "i1", i2: str = "i2"
) -> str:
    return (
        gri.BHaHGridFunction.access_gf(name, 0, 0, 0, gf_array_name="auxevol_gfs")
        .replace("i0", i0)
        .replace("i1", i1)
        .replace("i2", i2)
    )


def _metric_components() -> Iterator[Tuple[str, Tuple[int, ...]]]:
    """
    Enumerate the independent reference-metric components.

    :yields: Tensor name and component indices in forward code-generation order.
    """
    for i in range(3):
        for j in range(i, 3):
            yield "ghatDD", (i, j)
            yield "ghatUU", (i, j)
    yield "detgammahat", ()
    for i in range(3):
        for j in range(i, 3):
            for k in range(3):
                yield "ghatDDdD", (i, j, k)
                for l in range(k, 3):
                    yield "ghatDDdDD", (i, j, k, l)


def register_CFunction_generalrfm_precompute(
    CoordSystem: str,
) -> Union[None, pcg.NRPyEnv_type]:
    """
    Register a C function that precomputes GeneralRFM quantities into AUXEVOL gridfunctions.

    :param CoordSystem: Coordinate system name. Must be a supported GeneralRFM
        system.
    :return: `None` during the parallel-codegen registration phase; otherwise
        the current NRPy environment.
    :raises ValueError: If CUDA parallelization is requested, if CoordSystem is
        not a GeneralRFM coordinate system, or if the associated GeneralRFM
        provider is unsupported or missing.
    """
    if pcg.pcg_registration_phase():
        pcg.register_func_call(f"{__name__}.{cast(FT, cfr()).f_code.co_name}", locals())
        return None

    parallelization = par.parval_from_str("parallelization")
    if parallelization == "cuda":
        raise ValueError(
            "GeneralRFM precompute to AUXEVOL gridfunctions does not yet support CUDA."
        )

    rfm = refmetric.reference_metric[CoordSystem]
    if not CoordSystem.startswith("GeneralRFM"):
        raise ValueError(f"{CoordSystem} is not a GeneralRFM coordinate system.")
    provider_name = getattr(rfm, "general_rfm_provider_name", "")
    if provider_name not in {"fisheye", "spheroidal_fisheye", "inverse_fisheye"}:
        raise ValueError(
            f"GeneralRFM provider '{provider_name}' for {CoordSystem} is not yet supported in generalrfm_precompute."
        )
    fisheye = getattr(rfm, "general_rfm_provider", None)
    if fisheye is None:
        raise ValueError(f"GeneralRFM provider object missing for {CoordSystem}.")

    # Register gridfunctions (AUXEVOL) only if they are not already present.
    # ReferenceMetric (GeneralRFM branch) should have already registered these.
    if "ghatDD00" not in gri.glb_gridfcs_dict:
        _ = gri.register_gridfunctions_for_single_rankN(
            "ghatDD", rank=2, symmetry="sym01", group="AUXEVOL"
        )
    if "ghatUU00" not in gri.glb_gridfcs_dict:
        _ = gri.register_gridfunctions_for_single_rankN(
            "ghatUU", rank=2, symmetry="sym01", group="AUXEVOL"
        )
    if "detgammahat" not in gri.glb_gridfcs_dict:
        _ = gri.register_gridfunctions(["detgammahat"], group="AUXEVOL")
    if "ghatDDdD000" not in gri.glb_gridfcs_dict:
        _ = gri.register_gridfunctions_for_single_rankN(
            "ghatDDdD", rank=3, symmetry="sym01", group="AUXEVOL"
        )
    if "ghatDDdDD0000" not in gri.glb_gridfcs_dict:
        _ = gri.register_gridfunctions_for_single_rankN(
            "ghatDDdDD", rank=4, symmetry="sym01_sym23", group="AUXEVOL"
        )
    components = list(_metric_components())
    var_list = [
        _access_auxevol_gf(name + "".join(map(str, indices)))
        for name, indices in components
    ]
    if provider_name == "inverse_fisheye":
        num_transitions = rfm.general_rfm_provider_meta["num_transitions"]
        inverse_fisheye.register_CFunctions(num_transitions)
        arrays = {"ghatDD": "g", "ghatDDdD": "dg", "ghatDDdDD": "ddg"}
        stores = ""
        for target, (name, indices) in zip(var_list, components):
            if name == "detgammahat":
                value = "detK*detK"
            elif name == "ghatUU":
                i, j = indices
                value = "+".join(f"J[{i}][{a}]*J[{j}][{a}]" for a in range(3))
            else:
                value = arrays[name] + "".join(f"[{i}]" for i in indices)
            stores += f"{target} = {value};\n"
        body = inverse_fisheye.precompute_body(num_transitions, stores)
        desc = """Precompute inverse-fisheye reference geometry at all grid points, including ghost zones.

@param[in] commondata Common simulation parameters; unused by this grid loop.
@param[in] params Grid dimensions and normalized inverse-fisheye parameters.
@param[in] xx Computational coordinate arrays, including ghost zones.
@param[in,out] auxevol_gfs Write the reference metric, inverse metric, determinant, and first two metric derivatives; preserve other gridfunctions.

@warning A failed coordinate inversion terminates the program with exit(1) after the parallel grid loop.
"""
    else:
        ghatUU, detgammahat = ixp.symm_matrix_inverter3x3(fisheye.ghatDD)
        tensors = {
            "ghatDD": fisheye.ghatDD,
            "ghatUU": ghatUU,
            "detgammahat": detgammahat,
            "ghatDDdD": fisheye.ghatDDdD,
            "ghatDDdDD": fisheye.ghatDDdDD,
        }
        expr_list = []
        for name, indices in components:
            expr = tensors[name]
            for index in indices:
                expr = expr[index]
            expr_list.append(expr)
        # Parameter symbols
        # CodeParameters.h provides local definitions for these parameters.
        param_defs = ""

        fp_type = par.parval_from_str("fp_type")
        fp_type_alias = "DOUBLE" if fp_type == "float" else "REAL"

        ccode = ccg.c_codegen(
            expr_list,
            var_list,
            fp_type_alias=fp_type_alias,
            verbose=False,
            include_braces=False,
        )

        body = f"""
{param_defs}
for (int i2 = 0; i2 < params->Nxx_plus_2NGHOSTS2; i2++) {{
  for (int i1 = 0; i1 < params->Nxx_plus_2NGHOSTS1; i1++) {{
    for (int i0 = 0; i0 < params->Nxx_plus_2NGHOSTS0; i0++) {{
      const REAL xx0 = xx[0][i0];
      const REAL xx1 = xx[1][i1];
      const REAL xx2 = xx[2][i2];
{ccode}
    }} // END LOOP: for i0 including ghost points
  }} // END LOOP: for i1 including ghost points
}} // END LOOP: for i2 including ghost points
"""

        desc = f"Precompute GeneralRFM quantities for {CoordSystem}."

    name = "generalrfm_precompute"
    cfc.register_CFunction(
        includes=["BHaH_defines.h", "BHaH_function_prototypes.h"],
        desc=desc,
        cfunc_type="void",
        CoordSystem_for_wrapper_func=CoordSystem,
        name=name,
        params="const commondata_struct *restrict commondata, const params_struct *restrict params, const REAL *restrict xx[3], REAL *restrict auxevol_gfs",
        include_CodeParameters_h=provider_name != "inverse_fisheye",
        body=body,
    )
    return pcg.NRPyEnv()


def register_CFunctions_generalrfm_support(
    CoordSystem: str,
) -> Union[None, pcg.NRPyEnv_type]:
    """
    Register all GeneralRFM support C functions (precompute and Cart_to_xx).

    :param CoordSystem: Coordinate system name for which GeneralRFM support
        functions should be registered.
    :return: `None` during the parallel-codegen registration phase; otherwise
        the current NRPy environment.
    """
    if pcg.pcg_registration_phase():
        pcg.register_func_call(f"{__name__}.{cast(FT, cfr()).f_code.co_name}", locals())
        return None

    # Precompute.
    register_CFunction_generalrfm_precompute(CoordSystem)

    # Cart_to_xx numeric inverse.
    generalrfm_cart_to_xx.register_CFunction_generalrfm_Cart_to_xx(CoordSystem)

    return pcg.NRPyEnv()
