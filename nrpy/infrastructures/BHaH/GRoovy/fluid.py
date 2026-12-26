"""Shared checks for GRoovy gridfunctions and cell-centered fluid states."""

from typing import List

import nrpy.c_codegen as ccg
import nrpy.grid as gri
import nrpy.params as par
import nrpy.reference_metric as refmetric


def check_config(coords: str = "", simd: bool = False) -> None:
    """
    Check the scalar GRHayL interface before registering a kernel.

    :param coords: Coordinate system, if the kernel depends on it.
    :param simd: Whether the caller requested vectorized fluid operations.
    :raises ValueError: For unsupported precision, geometry or execution modes.
    """
    if simd or par.parval_from_str("parallelization") == "cuda":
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


def coordinate_scales(coords: str, golden: bool = False) -> str:
    """
    Evaluate the scale factors for boundary transport.

    :param coords: Orthogonal reference coordinate system.
    :param golden: Enable Golden Kernels for the scale factors.
    :return: C code evaluating the coordinate scale factors.
    """
    rfm = refmetric.reference_metric[coords]
    code = ccg.c_codegen(
        rfm.ReD,
        [f"scale[{i}]" for i in range(3)],
        enable_fd_codegen=False,
        enable_GoldenKernels=golden,
    )
    return "double scale[3];\n" + code


def normalize_velocity(metric: str, parameters: str = "&commondata->ghl_params") -> str:
    """
    Limit the transport velocity and refresh u^0 using the current metric.

    :param metric: Array holding metric fields.
    :param parameters: Pointer to the GRHayL parameters.
    :return: C call in the rescaled basis.
    """
    fields = [
        "ALPHA",
        "VETU0",
        "VETU1",
        "VETU2",
        "HDD00",
        "HDD01",
        "HDD02",
        "HDD11",
        "HDD12",
        "HDD22",
        "CF",
    ]
    args = [f"{metric}[IDX4({name}GF,i0,i1,i2)]" for name in fields]
    args.extend(
        f"&auxevol_gfs[IDX4({name}GF,i0,i1,i2)]"
        for name in ["RESCALEDVU0", "RESCALEDVU1", "RESCALEDVU2", "U4UT"]
    )
    return f"compute_up_index_velocity_time_component_pointwise(commondata, params, {parameters}, {', '.join(args)});\n"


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
