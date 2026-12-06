"""
Generate the J basis, complete inertial GW modes, and their observer projection.

Authors: Suchindram Dasgupta
         sd00113 at mix dot wvu dot edu
         Zachariah B. Etienne
         zachetie at gmail *dot com
"""

from inspect import currentframe as cfr
from types import FrameType as FT
from typing import List, Optional, Tuple, Union, cast

import sympy as sp

import nrpy.c_codegen as ccg
import nrpy.c_function as cfc
import nrpy.equations.seobnr.SEOBNRv5_coprecessing_rotations_quantities as seobnr_rot
import nrpy.helpers.parallel_codegen as pcg


def register_CFunction_SEOBNRv5_J_frame() -> Union[None, pcg.NRPyEnv_type]:
    """
    Register the symbolic J-frame calculation shared by frame and mode rotations.

    Call this registrar explicitly before generating a project that uses the
    coprecessing-frame constructor or the mode rotation. B=R_IJ has basis columns;
    J must be nonzero, with representable squared norm and normalized components.
    Dimensionless inspiral angular momenta satisfy the intended scale assumption.
    No J=0 frame is defined by this calculation.

    :return: None in registration phase, otherwise the updated NRPy environment.
    """
    if pcg.pcg_registration_phase():
        pcg.register_func_call(f"{__name__}.{cast(FT, cfr()).f_code.co_name}", locals())
        return None

    desc = r"""Construct B=R_IJ from the nonzero inertial angular momentum J_f.

The columns are e3=J_f/|J_f|, e1=normalized projected seed, and e2=e3 cross e1,
stored in the order (e1,e2,e3). The seed is e_x for |e3_x|<0.9, otherwise e_y.
This fixes the J-frame axial gauge; J_f=0 is undefined.
Squared norms and normalized components must be representable in REAL arithmetic.

@param[in] J_f_x Inertial x component of J_f.
@param[in] J_f_y Inertial y component of J_f.
@param[in] J_f_z Inertial z component of J_f.
@param[out] B J basis columns in the inertial basis.
"""
    cfunc_type = "void"
    name = "SEOBNRv5_J_frame"
    params = "const REAL J_f_x, const REAL J_f_y, const REAL J_f_z, REAL B[3][3]"
    B = seobnr_rot.SEOBNRv5_Coprecessing_Rotations.j_frame(
        list(sp.symbols("J_f_x J_f_y J_f_z", real=True))
    )
    # Predeclare CSE temporaries: a Piecewise assignment cannot carry a const declaration.
    intermediates, expressions = sp.cse(
        [B[i][j] for i in range(3) for j in range(3)],
        symbols=sp.numbered_symbols("Jtmp"),
    )
    body = ""
    for symbol, expression in intermediates:
        body += f"REAL {symbol};\n"
        body += ccg.c_codegen(
            expression,
            str(symbol),
            verbose=False,
            include_braces=False,
            enable_cse=False,
        )
    body += ccg.c_codegen(
        expressions,
        [f"B[{i}][{j}]" for i in range(3) for j in range(3)],
        verbose=False,
        include_braces=False,
        enable_cse=False,
    )
    cfc.register_CFunction(
        includes=["BHaH_defines.h"],
        desc=desc,
        cfunc_type=cfunc_type,
        name=name,
        params=params,
        include_CodeParameters_h=False,
        body=body,
    )
    return pcg.NRPyEnv()


def register_CFunction_SEOBNRv5_coprecessing_rotations(
    modes: Optional[List[Tuple[int, int]]] = None,
) -> Union[None, pcg.NRPyEnv_type]:
    """
    Register complete inertial mode rotation and a separate observer projection.

    Arrays are sample-major. Each input quaternion contains w,x,y,z and represents
    Q=R_JP by the active Hamilton action q v q*. hP contains the selected
    nonnegative modes in the supplied order, with implicit symmetric negative
    partners. An explicit m=0 is included once without a reality restriction.
    hI contains the full signed ranges sorted by l and then m=-l..l. The equation
    class exposes these orders as ``modes`` and ``inertial_modes``.

    The same registration emits SEOBNRv5_observer_strain, which accepts arbitrary
    full inertial coefficients in that order and computes h_plus-i*h_cross.
    Register SEOBNRv5_J_frame separately; both frame construction and this mode
    calculation then use its single symbolic definition.

    :param modes: Selected coprecessing modes, or the default seven positive modes.
    :return: None in registration phase, otherwise the updated NRPy environment.
    """
    if pcg.pcg_registration_phase():
        pcg.register_func_call(f"{__name__}.{cast(FT, cfr()).f_code.co_name}", locals())
        return None

    rot = seobnr_rot.SEOBNRv5_Coprecessing_Rotations(modes=modes)
    n_input = len(rot.modes)
    n_output = len(rot.inertial_modes)
    desc = rf"""Rotate sparse coprecessing modes to every signed inertial mode.

R_AB maps B components to A components. With B=R_IJ and Q=R_JP, hI=D(BQ)hP.
Input mode order: {rot.modes}. Output mode order: {rot.inertial_modes}.
Negative coprecessing modes obey hP_l,-m=(-1)^l conjugate(hP_lm).
An explicitly selected m=0 input is used once; absent coprecessing modes are zero.

@param[in] nsteps Number of samples.
@param[in] J_f_x Inertial x component of nonzero J_f with representable squared norm.
@param[in] J_f_y Inertial y component of J_f.
@param[in] J_f_z Inertial z component of J_f.
@param[in] quat_JP_array Unit active Hamilton quaternions, sample-major w,x,y,z.
@param[in] hP_array Sample-major coprecessing inputs, stride {n_input}.
@param[out] hI_array Sample-major full inertial outputs, stride {n_output}.
"""
    cfunc_type = "void"
    name = "SEOBNRv5_coprecessing_rotations"
    params = "const size_t nsteps, const REAL J_f_x, const REAL J_f_y, const REAL J_f_z, const REAL *restrict quat_JP_array, const COMPLEX *restrict hP_array, COMPLEX *restrict hI_array"
    body = r"""
REAL B[3][3];
SEOBNRv5_J_frame(J_f_x, J_f_y, J_f_z, B);
REAL qB_w, qB_x, qB_y, qB_z;
"""
    # Keep each quaternion chart inside its Piecewise branch, including its atan2 calls.
    body += ccg.c_codegen(
        rot.quat_IJ,
        [f"qB_{component}" for component in ("w", "x", "y", "z")],
        verbose=False,
        include_braces=False,
        enable_cse=False,
    )
    body += r"""
for (size_t i = 0; i < nsteps; i++) {
"""
    for index, component in enumerate(("w", "x", "y", "z")):
        body += f"const REAL qQ_{component} = quat_JP_array[4*i+{index}];\n"
    body += ccg.c_codegen(
        rot.quat_IP,
        [f"const REAL qI_{component}" for component in ("w", "x", "y", "z")],
        verbose=False,
        include_braces=False,
        cse_varprefix="qtmp",
    )
    for index, (l, m) in enumerate(rot.modes):
        body += rf"""
const REAL hP_l{l}m{m}_Re = creal(hP_array[{n_input}*i+{index}]);
const REAL hP_l{l}m{m}_Im = cimag(hP_array[{n_input}*i+{index}]);
"""
    body += ccg.c_codegen(
        [rot.hI[mode] for mode in rot.inertial_modes],
        [f"hI_array[{n_output}*i+{index}]" for index in range(n_output)],
        verbose=False,
        include_braces=False,
        fp_type="double complex",
        fp_type_alias="COMPLEX",
    )
    body += "\n} // END LOOP: inertial mode samples\n"
    cfc.register_CFunction(
        includes=["BHaH_defines.h", "BHaH_function_prototypes.h"],
        desc=desc,
        cfunc_type=cfunc_type,
        name=name,
        params=params,
        include_CodeParameters_h=False,
        body=body,
    )

    # Step 2: Project the stored full hI, reusing one set of observer weights per call.
    desc = rf"""Project full inertial modes using h_plus-i*h_cross=sum(hI_lm * _-2Y_lm).

The polarization basis is (e_theta,e_phi), with its azimuth-dependent limit at
the poles. No symmetry is imposed on the input inertial coefficients.
Mode order: {rot.inertial_modes}.

@param[in] nsteps Number of samples.
@param[in] iota Observer inclination.
@param[in] varphi_0 Observer azimuth defining the polarization basis.
@param[in] hI_array Sample-major full inertial coefficients, stride {n_output}.
@param[out] h_plus_I_array Plus polarization at each sample.
@param[out] h_cross_I_array Cross polarization, minus the imaginary part of strain.
"""
    name = "SEOBNRv5_observer_strain"
    params = "const size_t nsteps, const REAL iota, const REAL varphi_0, const COMPLEX *restrict hI_array, REAL *restrict h_plus_I_array, REAL *restrict h_cross_I_array"
    body = f"COMPLEX Y[{n_output}];\n"
    body += ccg.c_codegen(
        [rot.harmonics[mode] for mode in rot.inertial_modes],
        [f"Y[{index}]" for index in range(n_output)],
        verbose=False,
        include_braces=False,
        fp_type="double complex",
        fp_type_alias="COMPLEX",
    )
    body += rf"""
for (size_t i = 0; i < nsteps; i++) {{
  COMPLEX strain = 0.0;
  for (size_t mode = 0; mode < {n_output}; mode++) {{
    strain += hI_array[{n_output}*i+mode] * Y[mode];
  }} // END LOOP: full signed inertial modes
  h_plus_I_array[i] = creal(strain);
  h_cross_I_array[i] = -cimag(strain);
}} // END LOOP: observer strain samples
"""
    cfc.register_CFunction(
        includes=["BHaH_defines.h"],
        desc=desc,
        cfunc_type=cfunc_type,
        name=name,
        params=params,
        include_CodeParameters_h=False,
        body=body,
    )
    return pcg.NRPyEnv()
