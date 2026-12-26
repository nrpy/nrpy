"""
C function registrations for GRHD primitive-variable reconstruction routines.

Author: Terrence Pierre Jacques
        terrencepierrej **at** gmail **dot** com
"""

import textwrap
from inspect import currentframe as cfr
from types import FrameType as FT
from typing import Sequence, Tuple, Union, cast

import nrpy.c_function as cfc
import nrpy.helpers.parallel_codegen as pcg
from nrpy.infrastructures.BHaH.GRoovy import fluid
from nrpy.infrastructures.BHaH.GRoovy.interpolate_metric_gfs_to_cell_faces import (
    read_face_metric,
    rescaled_metric_prefunc,
)

_INCLUDES = ["BHaH_defines.h", "BHaH_function_prototypes.h"]
_PARAMS = "const commondata_struct *restrict commondata, const params_struct *restrict params, const ghl_parameters *restrict ghl_params, "
_PARAMS += "const int flux_dir, const ghl_eos_parameters *restrict eos, "
_PARAMS += "REAL *restrict auxevol_gfs"

_LOOP_PREAMBLE = r"""

  // Include the upper face only in the direction of the stencil.
  const int xdir = (flux_dir == 0);
  const int ydir = (flux_dir == 1);
  const int zdir = (flux_dir == 2);

  const int imin = NGHOSTS;
  const int imax = Nxx_plus_2NGHOSTS0 - (NGHOSTS - xdir);
  const int jmin = NGHOSTS;
  const int jmax = Nxx_plus_2NGHOSTS1 - (NGHOSTS - ydir);
  const int kmin = NGHOSTS;
  const int kmax = Nxx_plus_2NGHOSTS2 - (NGHOSTS - zdir);
"""


def _limit_face_states(evolving_temperature: bool, evolving_entropy: bool) -> str:
    """
    Prepare both face states with the same metric and GRHayL primitive limits.

    :param evolving_temperature: Supply density, composition and temperature to the table.
    :param evolving_entropy: Retain reconstructed entropy unless thermodynamics change.
    :return: C code to limit the states or retry with adjacent cell data.
    """
    fields = {
        "rho": "RHOB",
        "vU[0]": "RESCALEDV0",
        "vU[1]": "RESCALEDV1",
        "vU[2]": "RESCALEDV2",
    }
    if evolving_temperature:
        fields.update(Y_e="YE", temperature="TEMPERATURE")
    else:
        fields.update(press="P")
    if evolving_entropy:
        fields.update(entropy="S")

    body = read_face_metric()
    for side, cell in (("R", "index"), ("L", "IDX3(i-xdir, j-ydir, k-zdir)")):
        body += rf"""
        {{
          const int adjacent = {cell};
          bool valid = false;
          for (int retry = 0; retry < 2 && !valid; ++retry) {{
            ghl_primitive_quantities state = {{0}};
"""
        stores = ""
        for member, field in fields.items():
            if field.startswith("RESCALEDV"):
                centered = f"RESCALEDVU{field[-1]}GF"
                face = f"RESCALEDV{side}U{field[-1]}GF"
            else:
                centered = f"{field}GF"
                face = f"{field}_{side}GF"
            body += f"""
            state.{member} = retry ? auxevol_gfs[IDX4pt({centered}, adjacent)]
                                   : auxevol_gfs[IDX4pt({face}, index)];
            if (!isfinite(state.{member})) continue;
"""
            stores += f"auxevol_gfs[IDX4pt({face}, index)] = state.{member};\n"
        body += """
            if (state.rho <= 0.0) continue;
"""
        if evolving_temperature:
            body += "if (state.temperature <= 0.0) continue;\n"
            stores += f"auxevol_gfs[IDX4pt(P_{side}GF, index)] = state.press;\n"
        else:
            body += "if (state.press < 0.0) continue;\n"
        if evolving_entropy:
            body += "const ghl_primitive_quantities original = state;\n"
        body += """
            bool limited = false;
            if (ghl_enforce_primitive_limits_and_compute_u0(ghl_params, eos, &metric, &state, &limited) != ghl_success ||
                !isfinite(state.rho) || state.rho <= 0.0 ||
                !isfinite(state.press) || state.press < 0.0 || !isfinite(state.eps) ||
                !isfinite(state.u0) || state.u0 <= 0.0 ||
                !isfinite(state.vU[0]) || !isfinite(state.vU[1]) || !isfinite(state.vU[2]))
              continue;
"""
        if evolving_entropy:
            unchanged = (
                "state.Y_e == original.Y_e && state.temperature == original.temperature"
                if evolving_temperature
                else "state.press == original.press"
            )
            body += f"""
            // Keep the advected entropy for an unchanged thermodynamic state.
            if (state.rho == original.rho && {unchanged})
              state.entropy = original.entropy;
            if (!isfinite(state.entropy)) continue;
"""
            if evolving_temperature:
                body += """
            ghl_tabulated_enforce_bounds_rho_Ye_S(eos, &state.rho, &state.Y_e, &state.entropy);
"""
            else:
                body += "if (state.entropy < 0.0) continue;\n"
        body += rf"""
            {stores}
            auxevol_gfs[IDX4pt(U4{side}UTGF, index)] = state.u0;
            valid = true;
          }}
          if (!valid)
            ghl_error("Invalid {side} state at (%d,%d,%d), direction %d after first-order retry\n", i,j,k,flux_dir);
        }}
"""
    return body


def _scheme_settings(reconstruction_scheme: str) -> Tuple[str, int, int]:
    """
    Return reconstruction call details for a named scheme.

    :param reconstruction_scheme: Reconstruction scheme name (`"wenoz"` or `"mc"`).

    :return: Tuple of (reconstruction_call, stencil_size, stencil_shift).

    :raises ValueError: If `reconstruction_scheme` is not a supported scheme.
    """
    if reconstruction_scheme == "wenoz":
        return "ghl_wenoz_reconstruction", 6, 3
    if reconstruction_scheme == "mc":
        return "ghl_mc_reconstruction", 4, 2
    raise ValueError(f"Unknown reconstruction scheme: {reconstruction_scheme}")


def _build_reconstruction_body(
    reconstruction_scheme: str,
    V_GFs: Sequence[str],
    VR_GFs: Sequence[str],
    VL_GFs: Sequence[str],
    post_reconstruction: str = "",
) -> str:
    """
    Generate a reconstruction loop body for a given scheme and set of gridfunctions.

    :param reconstruction_scheme: Reconstruction scheme name (`"wenoz"` or `"mc"`).
    :param V_GFs: Volume-centered gridfunctions to reconstruct.
    :param VR_GFs: Right-state interface gridfunctions.
    :param VL_GFs: Left-state interface gridfunctions.
    :param post_reconstruction: Optional C code block applied after reconstruction per point.

    :return: Full C body string for the reconstruction loop.

    :raises ValueError: If provided gridfunction sequences are empty or have mismatched lengths.
    """
    if len(V_GFs) != len(VR_GFs) or len(V_GFs) != len(VL_GFs):
        raise ValueError("V_GFs, VR_GFs, and VL_GFs must have identical lengths.")
    if not V_GFs:
        raise ValueError("At least one gridfunction must be provided.")

    reconstruction_call, stencil_size, stencil_shift = _scheme_settings(
        reconstruction_scheme
    )
    stencil_upper = stencil_size - stencil_shift - 1
    num_vars = len(V_GFs)

    post_block = ""
    if post_reconstruction.strip():
        post_block = (
            textwrap.indent(textwrap.dedent(post_reconstruction).strip(), "        ")
            + "\n"
        )

    return f"""
#if NGHOSTS < {stencil_shift}
#error "{reconstruction_scheme} reconstruction requires at least {stencil_shift} ghost layers"
#endif
{_LOOP_PREAMBLE}
  const int num_vars = {num_vars};
  const int V_GFs[{num_vars}] = {{{", ".join(V_GFs)}}};
  const int VR_GFs[{num_vars}] = {{{", ".join(VR_GFs)}}};
  const int VL_GFs[{num_vars}] = {{{", ".join(VL_GFs)}}};

#pragma omp parallel for
  for (int k = kmin; k < kmax; k++)
    for (int j = jmin; j < jmax; j++)
      for (int i = imin; i < imax; i++) {{
        const int index = IDX3(i, j, k);
        REAL var_data[{num_vars}][{stencil_size}];

        for (int gf = 0; gf < num_vars; gf++) {{
          for (int ind = 0; ind < {stencil_size}; ind++) {{
            // Stencil from -{stencil_shift} to +{stencil_upper} reconstructs to e.g. i-1/2
            const int stencil = IDX3(i + xdir * (ind - {stencil_shift}),
                                     j + ydir * (ind - {stencil_shift}),
                                     k + zdir * (ind - {stencil_shift}));
            var_data[gf][ind] = auxevol_gfs[IDX4pt(V_GFs[gf], stencil)];
          }}
          {reconstruction_call}(var_data[gf], &auxevol_gfs[IDX4pt(VR_GFs[gf], index)],
                                &auxevol_gfs[IDX4pt(VL_GFs[gf], index)]);
        }}
{post_block}      }}
"""


def _register_reconstruction_cfunc(
    CoordSystem: str,
    name: str,
    desc: str,
    body: str,
) -> None:
    """
    Register a reconstruction C function.

    :param CoordSystem: Coordinate system for wrapper generation.
    :param name: C function name to register.
    :param desc: Description string for function metadata.
    :param body: C function body string.
    """
    cfc.register_CFunction(
        include_CodeParameters_h=True,
        includes=_INCLUDES,
        desc=desc,
        cfunc_type="void",
        CoordSystem_for_wrapper_func=CoordSystem,
        name=name,
        params=_PARAMS,
        prefunc=rescaled_metric_prefunc() if name == "reconstruction_loop" else "",
        body=body,
    )


def _register_reconstruction_loops(
    CoordSystem: str,
    reconstruction_scheme: str,
    evolving_temperature: bool,
    evolving_entropy: bool,
) -> pcg.NRPyEnv_type:
    """
    Register the primitive reconstruction loop and optional entropy loop.

    Interpolate the metric and reconstruct entropy first. The primitive loop
    limits each complete face state and writes the corrected velocity and u^0.

    :param CoordSystem: Coordinate system for wrapper generation.
    :param reconstruction_scheme: Reconstruction scheme name (`"wenoz"` or `"mc"`).
    :param evolving_temperature: Whether primitives include temperature-based evolution fields.
    :param evolving_entropy: Whether to also register `reconstruction_entropy_loop`.

    :return: Updated NRPy environment.
    """
    scheme_label = reconstruction_scheme.upper()
    primitive_V = ["RHOBGF", "RESCALEDVU0GF", "RESCALEDVU1GF", "RESCALEDVU2GF"]
    primitive_VR = ["RHOB_RGF", "RESCALEDVRU0GF", "RESCALEDVRU1GF", "RESCALEDVRU2GF"]
    primitive_VL = ["RHOB_LGF", "RESCALEDVLU0GF", "RESCALEDVLU1GF", "RESCALEDVLU2GF"]
    for field in (("YE", "TEMPERATURE") if evolving_temperature else ("P",)):
        primitive_V.append(f"{field}GF")
        primitive_VR.append(f"{field}_RGF")
        primitive_VL.append(f"{field}_LGF")

    eos_check = (
        "eos->eos_type != ghl_eos_tabulated"
        if evolving_temperature
        else "eos->eos_type != ghl_eos_hybrid && eos->eos_type != ghl_eos_simple"
    )
    primitive_body = rf"""
    if ({eos_check})
      ghl_error("EOS family does not match the reconstructed fields\n");
"""
    if evolving_entropy:
        primitive_body += r"""
    if (!ghl_params->evolve_entropy)
      ghl_error("Entropy reconstruction requires GRHayL entropy evolution\n");
"""
    primitive_body += _build_reconstruction_body(
        reconstruction_scheme,
        primitive_V,
        primitive_VR,
        primitive_VL,
        _limit_face_states(evolving_temperature, evolving_entropy),
    )
    _register_reconstruction_cfunc(
        CoordSystem=CoordSystem,
        name="reconstruction_loop",
        desc=f"Reconstruct primitives using {scheme_label}",
        body=primitive_body,
    )

    if evolving_entropy:
        entropy_body = _build_reconstruction_body(
            reconstruction_scheme,
            ("SGF",),
            ("S_RGF",),
            ("S_LGF",),
        )
        _register_reconstruction_cfunc(
            CoordSystem=CoordSystem,
            name="reconstruction_entropy_loop",
            desc=f"Reconstruct entropy using {scheme_label}",
            body=entropy_body,
        )

    return pcg.NRPyEnv()


def register_CFunction_reconstruction_loop_wenoz(
    CoordSystem: str,
    evolving_temperature: bool = False,
    evolving_entropy: bool = False,
) -> Union[None, pcg.NRPyEnv_type]:
    """
    Register WENOZ reconstruction loop(s).

    :param CoordSystem: The coordinate system.
    :param evolving_temperature: Whether primitives include evolving temperature variables.
    :param evolving_entropy: Whether to also register entropy reconstruction.

    :return: None if in registration phase, else the updated NRPy environment.
    """
    fluid.check_config(CoordSystem)
    if pcg.pcg_registration_phase():
        pcg.register_func_call(f"{__name__}.{cast(FT, cfr()).f_code.co_name}", locals())
        return None

    return _register_reconstruction_loops(
        CoordSystem=CoordSystem,
        reconstruction_scheme="wenoz",
        evolving_temperature=evolving_temperature,
        evolving_entropy=evolving_entropy,
    )


def register_CFunction_reconstruction_loop_mc(
    CoordSystem: str,
    evolving_temperature: bool = False,
    evolving_entropy: bool = False,
) -> Union[None, pcg.NRPyEnv_type]:
    """
    Register MC reconstruction loop(s).

    :param CoordSystem: The coordinate system.
    :param evolving_temperature: Whether primitives include evolving temperature variables.
    :param evolving_entropy: Whether to also register entropy reconstruction.

    :return: None if in registration phase, else the updated NRPy environment.
    """
    fluid.check_config(CoordSystem)
    if pcg.pcg_registration_phase():
        pcg.register_func_call(f"{__name__}.{cast(FT, cfr()).f_code.co_name}", locals())
        return None

    return _register_reconstruction_loops(
        CoordSystem=CoordSystem,
        reconstruction_scheme="mc",
        evolving_temperature=evolving_temperature,
        evolving_entropy=evolving_entropy,
    )
