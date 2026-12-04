# nrpy/infrastructures/BHaH/general_relativity/geodesics/photon/handle_non_terminal_plane_intersection.py
"""
Defines the C engine that handles a nonterminal-plane intersection.

The generated C function projects a refined photon state onto the nonterminal
plane. It uses that plane's center, normal, and up seed to compute local
coordinates. The crossing result leaves the photon trajectory unchanged.

Author: Dalton J. Moone
        daltonmoone **at** gmail **dot** com
"""

import nrpy.c_function as cfc
import nrpy.infrastructures.BHaH.BHaH_defines_h as Bdefines_h
import nrpy.params as par
from nrpy.infrastructures.BHaH.general_relativity.geodesics.photon.handle_terminal_plane_intersection import (
    register_photon_plane_projection,
)


def register_non_terminal_plane_crossing_result() -> None:
    """Register the state and measured quantities at a nonterminal crossing."""
    if "non_terminal_plane_crossing_result" in par.glb_extras_dict.get(
        "BHaH_defines", {}
    ):
        return
    Bdefines_h.register_BHaH_defines(
        "non_terminal_plane_crossing_result",
        r"""
    typedef struct {
        bool found;
        double state[9];
        double integration_param;
        double coordinate_time;
        double physical_lambda;
        double y_local;
        double z_local;
        double plane_distance;
        int brent_iterations;
        double Lz;
    } non_terminal_plane_crossing_result_t;
""",
    )


def register_non_terminal_plane_parameters() -> None:
    """Register the independent nonterminal-plane geometry parameters."""
    par.register_CodeParameters(
        "REAL",
        __name__,
        [
            "non_terminal_plane_center_x",
            "non_terminal_plane_center_y",
            "non_terminal_plane_center_z",
            "non_terminal_plane_normal_x",
            "non_terminal_plane_normal_y",
            "non_terminal_plane_normal_z",
            "non_terminal_plane_up_x",
            "non_terminal_plane_up_y",
            "non_terminal_plane_up_z",
        ],
        [50.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0, 0.0, 1.0],
        commondata=True,
        add_to_parfile=True,
    )


def handle_non_terminal_plane_intersection(normalized_eom: bool = False) -> None:
    """
    Register the nonterminal plane projection on the host.

    :param normalized_eom: Whether coordinate time is the integration parameter.
    """
    register_non_terminal_plane_crossing_result()
    register_non_terminal_plane_parameters()
    register_photon_plane_projection(normalized_eom)

    body = r"""
    *result = (non_terminal_plane_crossing_result_t){0};
    double normal[3] = {
        commondata->non_terminal_plane_normal_x,
        commondata->non_terminal_plane_normal_y,
        commondata->non_terminal_plane_normal_z
    };
    double up[3] = {
        commondata->non_terminal_plane_up_x,
        commondata->non_terminal_plane_up_y,
        commondata->non_terminal_plane_up_z
    };
    const double center[3] = {
        commondata->non_terminal_plane_center_x,
        commondata->non_terminal_plane_center_y,
        commondata->non_terminal_plane_center_z
    };
    if (!project_photon_plane_coordinates(
            root, normal, up, center, &result->y_local, &result->z_local,
            &result->coordinate_time, &result->physical_lambda))
        return false;

    result->found = true;
    result->integration_param = root->parameter;
    result->plane_distance = root->plane_distance;
    result->brent_iterations = root->iterations;
    result->Lz = NAN;
    memcpy(result->state, root->state, sizeof(result->state));
    return true;
"""
    cfc.register_CFunction(
        includes=["BHaH_defines.h", "BHaH_function_prototypes.h"],
        desc="""Project a refined photon state onto the nonterminal plane.

@param[in] root Refined plane crossing and photon state.
@param[out] result Projected coordinates and crossing diagnostics.
@param[in] commondata Plane geometry and photon parameters.
@return True when the crossing can be projected.
""",
        cfunc_type="bool",
        name="handle_non_terminal_plane_intersection",
        params=(
            "const photon_plane_crossing_root_t *restrict root, "
            "non_terminal_plane_crossing_result_t *restrict result, "
            "const commondata_struct *restrict commondata"
        ),
        include_CodeParameters_h=False,
        body=body,
    )


if __name__ == "__main__":
    import doctest
    import sys

    results = doctest.testmod()
    if results.failed > 0:
        print(f"Doctest failed: {results.failed} of {results.attempted} test(s)")
        sys.exit(1)
    else:
        print(f"Doctest passed: All {results.attempted} test(s) passed")
