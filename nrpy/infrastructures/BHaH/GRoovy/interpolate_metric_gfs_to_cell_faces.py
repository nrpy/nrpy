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
from nrpy.infrastructures.BHaH.GRoovy import fluid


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

    desc = "Interpolate metric point values to cell faces"
    cfunc_type = "void"
    name = "interpolate_metric_gfs_to_cell_faces"
    params = "const commondata_struct *restrict commondata, const params_struct *params, const int flux_dirn, const REAL *restrict in_gfs, REAL *auxevol_gfs"

    fluid.require_metric("EVOL" if evolving_spacetime else "AUXEVOL")
    fluid.register_rescaled_metric()
    inputs = "in_gfs" if evolving_spacetime else "auxevol_gfs"
    body = rf"""
#if NGHOSTS < 2
#error "Cubic face interpolation requires at least two ghost layers"
#endif
    const int cell_gfs[11] = {{{", ".join(fluid.CELL_METRIC_GFS)}}};
    const int face_gfs[11] = {{{", ".join(fluid.FACE_METRIC_GFS)}}};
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
        }} // END LOOP: for n over metric fields
        ghl_metric_quantities metric;
        valid = groovy_rescaled_metric(face, &metric);
      }} // END LOOP: try cubic then linear interpolation
      if (!valid)
        ghl_error("Invalid cubic and linear metric at (%d,%d,%d), direction %d\n", i0,i1,i2,flux_dirn);
      for (int n = 0; n < 11; ++n)
        auxevol_gfs[IDX4(face_gfs[n],i0,i1,i2)] = face[n];
    }} // END LOOP: interpolate metric on flux faces
"""
    cfc.register_CFunction(
        include_CodeParameters_h=True,
        includes=["BHaH_defines.h", "BHaH_function_prototypes.h"],
        desc=desc,
        cfunc_type=cfunc_type,
        name=name,
        params=params,
        body=body,
    )
    return pcg.NRPyEnv()
