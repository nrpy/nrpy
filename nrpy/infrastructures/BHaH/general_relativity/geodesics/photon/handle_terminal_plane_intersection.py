# nrpy/infrastructures/BHaH/general_relativity/geodesics/photon/handle_terminal_plane_intersection.py
"""
Defines the computation for impact parameters on the physical terminal plane.

The generated C function projects a refined photon state onto the terminal
plane. It constructs the plane basis from its normal and up vector, computes
local coordinates, and records whether the crossing lies inside the radial
bounds. The wrapper selects one in-range crossing for each photon.

Author: Dalton J. Moone
        daltonmoone **at** gmail **dot** com
"""

import nrpy.c_function as cfc
import nrpy.infrastructures.BHaH.BHaH_defines_h as Bdefines_h
import nrpy.params as par


def register_terminal_plane_crossing_result() -> None:
    """Register the selected terminal crossing and its plane quantities."""
    if "terminal_plane_crossing_result" in par.glb_extras_dict.get("BHaH_defines", {}):
        return
    Bdefines_h.register_BHaH_defines(
        "terminal_plane_crossing_result",
        r"""
    typedef struct {
        bool found;
        bool inside_radial_bounds;
        int selected_candidate_number; // Zero means no terminal candidate selected.
        double state[9];
        double integration_param;
        double coordinate_time;
        double physical_lambda;
        double y_local;
        double z_local;
        double plane_distance;
        int brent_iterations;
        double Lz;
    } terminal_plane_crossing_result_t;
""",
    )


def register_terminal_plane_parameters() -> None:
    """Register the independent terminal-plane geometry parameters."""
    par.register_CodeParameters(
        "REAL",
        __name__,
        [
            "terminal_plane_normal_x",
            "terminal_plane_normal_y",
            "terminal_plane_normal_z",
            "terminal_plane_center_x",
            "terminal_plane_center_y",
            "terminal_plane_center_z",
            "terminal_plane_up_x",
            "terminal_plane_up_y",
            "terminal_plane_up_z",
            "terminal_plane_min_coord_radius",
            "terminal_plane_max_coord_radius",
        ],
        [0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 6.0, 25.0],
        commondata=True,
        add_to_parfile=True,
    )


def register_photon_plane_validation() -> None:
    """Register the parameter-file check for enabled photon event planes."""
    if "validate_photon_event_planes" in cfc.CFunction_dict:
        return
    cfc.register_CFunction(
        includes=["BHaH_defines.h"],
        desc="""Validate enabled photon plane normals and up vectors.

@param[in,out] commondata Plane geometry. Normals may be normalized in place.
@param normalize_normals Whether to normalize the enabled plane normals.
@return True when the enabled planes have valid normal and up vectors.
""",
        cfunc_type="bool",
        name="validate_photon_event_planes",
        params="commondata_struct *restrict commondata, const bool normalize_normals",
        include_CodeParameters_h=False,
        body=r"""
    const bool plane_enabled[2] = {
        commondata->non_terminal_plane_enabled,
        commondata->terminal_plane_enabled
    };
    const char *plane_name[2] = {"nonterminal", "terminal"};
    const double plane_normal[2][3] = {
        {commondata->non_terminal_plane_normal_x,
          commondata->non_terminal_plane_normal_y,
          commondata->non_terminal_plane_normal_z},
        {commondata->terminal_plane_normal_x,
          commondata->terminal_plane_normal_y,
          commondata->terminal_plane_normal_z}
    };
    const double plane_up[2][3] = {
        {commondata->non_terminal_plane_up_x,
          commondata->non_terminal_plane_up_y,
          commondata->non_terminal_plane_up_z},
        {commondata->terminal_plane_up_x,
          commondata->terminal_plane_up_y,
          commondata->terminal_plane_up_z}
    };
    for (int plane = 0; plane < 2; ++plane) {
        if (!plane_enabled[plane]) continue;
        const double nx = plane_normal[plane][0];
        const double ny = plane_normal[plane][1];
        const double nz = plane_normal[plane][2];
        const double ux = plane_up[plane][0];
        const double uy = plane_up[plane][1];
        const double uz = plane_up[plane][2];
        const double normal_mag = sqrt(nx * nx + ny * ny + nz * nz);
        const double up_mag = sqrt(ux * ux + uy * uy + uz * uz);
        if (!isfinite(normal_mag) || !isfinite(up_mag) ||
            normal_mag < 1.0e-2 || up_mag < 1.0e-2) {
            fprintf(stderr,
                "ERROR: %s plane requires finite normal and up magnitudes >= 1e-2. normal=(%.17g, %.17g, %.17g), up=(%.17g, %.17g, %.17g).\n",
                plane_name[plane], nx, ny, nz, ux, uy, uz);
            return false;
        } // END IF: invalid plane vector magnitude
        const double alignment = fabs((nx * ux + ny * uy + nz * uz) /
                                      (normal_mag * up_mag));
        if (!isfinite(alignment) || alignment > 0.25) {
            fprintf(stderr,
                "ERROR: %s plane requires |normal dot up|/(|normal||up|) <= 0.25. value=%.17g, normal=(%.17g, %.17g, %.17g), up=(%.17g, %.17g, %.17g).\n",
                plane_name[plane], alignment, nx, ny, nz, ux, uy, uz);
            return false;
        } // END IF: plane vectors insufficiently perpendicular
        if (!normalize_normals) continue;
        if (plane == 0) {
            commondata->non_terminal_plane_normal_x = nx / normal_mag;
            commondata->non_terminal_plane_normal_y = ny / normal_mag;
            commondata->non_terminal_plane_normal_z = nz / normal_mag;
        } // END IF: normalize nonterminal plane normal
        else {
            commondata->terminal_plane_normal_x = nx / normal_mag;
            commondata->terminal_plane_normal_y = ny / normal_mag;
            commondata->terminal_plane_normal_z = nz / normal_mag;
        } // END ELSE: normalize terminal plane normal
    } // END LOOP: enabled plane validation
    return true;
""",
    )


def register_photon_plane_projection(normalized_eom: bool) -> None:
    """
    Register projection of a refined photon state onto a Cartesian plane.

    :param normalized_eom: Whether coordinate time is the integration parameter.
    """
    if "project_photon_plane_coordinates" in cfc.CFunction_dict:
        return

    body = r"""
    if (!root->found) return false;
    *time = @TIME@;
    *affine_parameter = @LAMBDA@;

    const double normal_sq = normal[0]*normal[0] + normal[1]*normal[1] + normal[2]*normal[2];
    if (!isfinite(normal_sq) || normal_sq <= 1.0e-28) return false;
    const double inverse_normal_norm = 1.0 / sqrt(normal_sq);
    for (int i = 0; i < 3; ++i) normal[i] *= inverse_normal_norm;

    const double up_dot_normal = up[0]*normal[0] + up[1]*normal[1] + up[2]*normal[2];
    for (int i = 0; i < 3; ++i) up[i] -= up_dot_normal * normal[i];
    const double up_sq = up[0]*up[0] + up[1]*up[1] + up[2]*up[2];
    if (!isfinite(up_sq) || up_sq <= 1.0e-18) return false;
    const double inverse_up_norm = 1.0 / sqrt(up_sq);
    for (int i = 0; i < 3; ++i) up[i] *= inverse_up_norm;

    const double right[3] = {
        up[1]*normal[2] - up[2]*normal[1],
        up[2]*normal[0] - up[0]*normal[2],
        up[0]*normal[1] - up[1]*normal[0]
    };
    const double dx = root->state[1] - center[0];
    const double dy = root->state[2] - center[1];
    const double dz = root->state[3] - center[2];
    *y_local = dx*right[0] + dy*right[1] + dz*right[2];
    *z_local = dx*up[0] + dy*up[1] + dz*up[2];
    return true;
""".replace(
        "@TIME@", "root->parameter" if normalized_eom else "root->state[0]"
    ).replace("@LAMBDA@", "root->state[0]" if normalized_eom else "root->parameter")
    cfc.register_CFunction(
        includes=["BHaH_defines.h"],
        desc="""Project a refined photon crossing onto a Cartesian plane.

@param[in] root Refined plane crossing and photon state.
@param[in,out] normal Plane normal to normalize.
@param[in,out] up Plane up vector to orthonormalize.
@param[in] center Plane center in Cartesian coordinates.
@param[out] y_local Coordinate along the plane's right vector.
@param[out] z_local Coordinate along the plane's up vector.
@param[out] time Coordinate time at the crossing.
@param[out] affine_parameter Affine parameter at the crossing.
@return True when the plane vectors define a projection and the root was found.
""",
        cfunc_type="bool",
        name="project_photon_plane_coordinates",
        params=(
            "const photon_plane_crossing_root_t *restrict root, "
            "double normal[3], double up[3], const double center[3], "
            "double *restrict y_local, double *restrict z_local, "
            "double *restrict time, double *restrict affine_parameter"
        ),
        include_CodeParameters_h=False,
        body=body,
    )


def handle_terminal_plane_intersection(normalized_eom: bool = False) -> None:
    """
    Register the terminal plane projection on the host.

    :param normalized_eom: Whether coordinate time is the integration parameter.
    """
    register_terminal_plane_crossing_result()
    register_terminal_plane_parameters()
    register_photon_plane_projection(normalized_eom)

    body = r"""
    *result = (terminal_plane_crossing_result_t){0};
    double normal[3] = {
        commondata->terminal_plane_normal_x,
        commondata->terminal_plane_normal_y,
        commondata->terminal_plane_normal_z
    };
    double up[3] = {
        commondata->terminal_plane_up_x,
        commondata->terminal_plane_up_y,
        commondata->terminal_plane_up_z
    };
    const double center[3] = {
        commondata->terminal_plane_center_x,
        commondata->terminal_plane_center_y,
        commondata->terminal_plane_center_z
    };
    if (!project_photon_plane_coordinates(
            root, normal, up, center, &result->y_local, &result->z_local,
            &result->coordinate_time, &result->physical_lambda))
        return false;

    const double radius_sq = result->y_local * result->y_local + result->z_local * result->z_local;
    const double r_min = commondata->terminal_plane_min_coord_radius;
    const double r_max = commondata->terminal_plane_max_coord_radius;
    result->inside_radial_bounds = radius_sq >= r_min*r_min && radius_sq <= r_max*r_max;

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
        desc="""Project a refined photon state onto the terminal plane.

@param[in] root Refined plane crossing and photon state.
@param[out] result Projected coordinates and crossing diagnostics.
@param[in] commondata Plane geometry and photon parameters.
@return True when the crossing can be projected.
""",
        cfunc_type="bool",
        name="handle_terminal_plane_intersection",
        params=(
            "const photon_plane_crossing_root_t *restrict root, "
            "terminal_plane_crossing_result_t *restrict result, "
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
