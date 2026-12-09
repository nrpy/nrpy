"""
Register azimuthal-symmetry spatial Lagrange interpolation.

This module emits the spatial stage of the numerical-spacetime interpolation
pipeline used by the geodesic integrators. The generated C API evaluates one
spatial position ``(x, y, z)`` against caller-supplied mapped time-slice
payloads. The selected interpolation method is fixed when the C code is
generated: metric methods write ``g4DD_dD`` and ``GammaUDD`` writes
``Gamma4UDD``.

The metric derivative bundle is serialized in symmetric metric-component order,
with derivative direction fastest. For metric pairs
``(00, 01, 02, 03, 11, 12, 13, 22, 23, 33)``, each four-value group is
``(d/dt, d/dx, d/dy, d/dz)``. This spatial helper sets every time derivative
to zero for ``g4DD``; ``g4DD_d0`` supplies its ten stored time derivatives.
Both metric methods fill the three Cartesian spatial derivatives.

The target spatial position is converted from Cartesian to the dataset's
native coordinates with the generated BHaH inverse map. Metric values and the
two non-azimuthal native derivatives are obtained from one two-dimensional
Lagrange reconstruction, optionally excluding selected stencil nodes.
The metric is rotated from the selected stored reference-phi plane to the
target azimuth, and the native phi derivative of its fixed Cartesian
components is obtained analytically by differentiating that rotation.

Finally, the native derivative index is transformed to Cartesian with the
inverse coordinate Jacobian generated directly from
``reference_metric[CoordSystem].Jac_dUrfm_dDCartUD``. Thus nonlinear mappings
such as ``SinhCylindricalv2n2`` inherit their stretching factors from the
reference-metric definition rather than from duplicated handwritten formulas.

The selected payload record contains three Cartesian coordinates, ten metric
values, and either ten stored metric time derivatives or forty stored
Christoffel components. The spatial helper skips the coordinate prefix and
uses the full ghost-zone-inclusive payload directly.

Author: Dalton J. Moone
        daltonmoone **at** gmail **dot** com
"""

from inspect import currentframe as cfr
from types import FrameType as FT
from typing import Dict, List, Tuple, Union, cast

import sympy as sp

import nrpy.c_function as cfc
import nrpy.helpers.parallel_codegen as pcg
import nrpy.infrastructures.BHaH.BHaH_defines_h as Bdefines_h
import nrpy.params as par
from nrpy.c_codegen import c_codegen
from nrpy.helpers.generic import copy_files
from nrpy.infrastructures.BHaH.general_relativity.geodesics.interpolation.time_window_manager_numerical import (
    register_numerical_interpolation_types,
)
from nrpy.infrastructures.BHaH.xx_tofrom_Cart import (
    register_CFunction_Cart_to_xx_and_nearest_i0i1i2_assume_valid,
)
from nrpy.reference_metric import reference_metric

AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_INTERP_DEFINES = r"""
// Constants for azimuthal-symmetry spatial Lagrange interpolation.
#define AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_INTERP_PI 3.14159265358979323846264338327950288
#define AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_RT_G4_COMPONENT_COUNT 10
#define AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_RT_G4_DT_COMPONENT_COUNT 10
#define AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_RT_METRIC_DERIVATIVE_COMPONENT_COUNT 40
#define AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_RT_GAMMA_COMPONENT_COUNT 40
#define AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_RT_RECORD_COMPONENT_COUNT {record_component_count}
#define AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_INTERP_MAX_HALF_WIDTH 32
// Status codes returned by the azimuthal-symmetry spatial Lagrange helper.
typedef enum {
  AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_INTERP_SUCCESS = 0,
  AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_INTERP_INVALID_TARGET = 1,
  AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_INTERP_UNSUPPORTED_STENCIL = 2
} azimuthal_symmetry_spatial_lagrange_interp_status; // END ENUM: azimuthal_symmetry_spatial_lagrange_interp_status

"""

_METRIC_COMPONENT_ORDER: Tuple[Tuple[int, int], ...] = (
    (0, 0),
    (0, 1),
    (0, 2),
    (0, 3),
    (1, 1),
    (1, 2),
    (1, 3),
    (2, 2),
    (2, 3),
    (3, 3),
)
_GAMMA_COMPONENT_ORDER: Tuple[Tuple[int, int, int], ...] = tuple(
    (alpha, mu, nu) for alpha in range(4) for mu in range(4) for nu in range(mu, 4)
)

_MASKED_SPATIAL_WEIGHTS = r"""
/**
 * Calculate nonuniform Lagrange values and derivatives, including exact nodes.
 *
 * @param count Number of distinct retained nodes, at least two.
 * @param target Native interpolation coordinate.
 * @param[in] nodes Retained native coordinates in ascending order.
 * @param[out] values Lagrange basis values.
 * @param[out] derivatives Native-coordinate basis derivatives.
 */
static void spatial_lagrange_masked_basis(
    const int count, const REAL target, const REAL nodes[count],
    REAL values[count], REAL derivatives[count]) {
  const REAL scale = nodes[count - 1] - nodes[0];
  REAL weights[count];
  int exact_node = -1;
  for (int i = 0; i < count; ++i) {
    weights[i] = 1.0;
    for (int j = 0; j < count; ++j)
      if (i != j)
        weights[i] /= (nodes[i] - nodes[j]) / scale;
    values[i] = 0.0;
    derivatives[i] = 0.0;
    if (target == nodes[i])
      exact_node = i;
  } // END LOOP: form barycentric weights
  if (exact_node >= 0) {
    values[exact_node] = 1.0;
    for (int i = 0; i < count; ++i) {
      if (i == exact_node)
        continue;
      derivatives[i] = weights[i] /
          (weights[exact_node] * (nodes[exact_node] - nodes[i]));
      derivatives[exact_node] -= derivatives[i];
    } // END LOOP: differentiate at exact node
    return;
  } // END IF: target equals retained node
  REAL denominator = 0.0;
  for (int i = 0; i < count; ++i) {
    const REAL delta = (target - nodes[i]) / scale;
    values[i] = weights[i] / delta;
    denominator += values[i];
  } // END LOOP: accumulate barycentric denominator
  for (int i = 0; i < count; ++i)
    values[i] /= denominator;
  // Pairwise differences avoid subtracting two nearly equal reciprocal
  // distances when the target is very close to a retained node.
  for (int i = 0; i < count; ++i) {
    REAL slope = 0.0;
    for (int j = 0; j < count; ++j)
      if (i != j)
        slope += values[j] * (nodes[j] - nodes[i]) /
            ((target - nodes[j]) * (target - nodes[i]));
    derivatives[i] = values[i] * slope;
  } // END LOOP: normalize basis and derivatives
} // END FUNCTION: nonuniform Lagrange basis

/**
 * Form rho-then-z weights using the retained nodes of each spatial row.
 *
 * @param count Original number of nodes per spatial direction.
 * @param target0 Native rho interpolation coordinate.
 * @param target2 Native z interpolation coordinate.
 * @param[in] nodes0 Original native rho nodes.
 * @param[in] nodes2 Original native z nodes.
 * @param[in] mask Row-major exclusion bytes, one for each original node.
 * @param[out] value Two-dimensional interpolation weights.
 * @param[out] derivative0 Native rho derivative weights.
 * @param[out] derivative2 Native z derivative weights.
 * @return SUCCESS or UNSUPPORTED_STENCIL when fewer than two rows remain.
 */
static int spatial_lagrange_masked_weights(
    const int count, const REAL target0, const REAL target2,
    const REAL nodes0[count], const REAL nodes2[count],
    const unsigned char *restrict mask,
    REAL value[count][count], REAL derivative0[count][count],
    REAL derivative2[count][count]) {
  int usable_count = 0;
  int usable_rows[count];
  REAL usable_z[count];
  for (int v = 0; v < count; ++v) {
    int retained_count = 0;
    int retained_indices[count];
    REAL retained_nodes[count];
    for (int u = 0; u < count; ++u) {
      value[v][u] = derivative0[v][u] = derivative2[v][u] = 0.0;
      if (mask[v * count + u] == 0) {
        retained_indices[retained_count] = u;
        retained_nodes[retained_count++] = nodes0[u];
      } // END IF: retain rho node
    } // END LOOP: gather retained rho nodes
    if (retained_count < 2)
      continue;
    REAL row_values[retained_count], row_derivatives[retained_count];
    spatial_lagrange_masked_basis(
        retained_count, target0, retained_nodes, row_values, row_derivatives);
    for (int k = 0; k < retained_count; ++k) {
      const int u = retained_indices[k];
      value[v][u] = row_values[k];
      derivative0[v][u] = row_derivatives[k];
    } // END LOOP: scatter row basis weights
    usable_rows[usable_count] = v;
    usable_z[usable_count++] = nodes2[v];
  } // END LOOP: interpolate retained rho rows
  if (usable_count < 2)
    return AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_INTERP_UNSUPPORTED_STENCIL;
  REAL z_values[usable_count], z_derivatives[usable_count];
  spatial_lagrange_masked_basis(
      usable_count, target2, usable_z, z_values, z_derivatives);
  for (int j = 0; j < usable_count; ++j) {
    const int v = usable_rows[j];
    for (int u = 0; u < count; ++u) {
      derivative2[v][u] = value[v][u] * z_derivatives[j];
      derivative0[v][u] *= z_values[j];
      value[v][u] *= z_values[j];
    } // END LOOP: combine rho and z weights
  } // END LOOP: combine usable z rows
  return AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_INTERP_SUCCESS;
} // END FUNCTION: masked spatial polynomial weights
"""


def register_CFunction_azimuthal_symmetry_spatial_lagrange_interpolation(
    CoordSystem: str,
    interpolation_method: str = "g4DD",
    enable_simd: bool = False,
    project_dir: str = ".",
) -> Union[None, pcg.NRPyEnv_type]:
    """
    Register the azimuthal-symmetry spatial Lagrange interpolation helper.

    This is the first stage of the numerical-spacetime interpolation pipeline.
    For one requested photon position and one set of already-mapped numerical
    time slices, it computes the selected Cartesian-basis geometry quantities
    on each supplied slice. ``g4DD`` reconstructs spatial metric derivatives,
    ``g4DD_d0`` reads the ten stored metric time derivatives and reconstructs
    the spatial derivatives, and ``GammaUDD`` interpolates and rotates the
    stored four-dimensional connection.

    :param CoordSystem: Coordinate system used by the source dataset; must be
        `"SinhCylindricalv2n2"`.
    :param interpolation_method: Geometry payload method to generate.
    :param enable_simd: Whether SIMD helper headers are already available.
    :param project_dir: Destination project directory for copied headers.
    :return: None if in registration phase, else the updated NRPy environment.
    :raises ValueError: If the coordinate system or interpolation method is not
        supported.

    Doctests:
    >>> import contextlib
    >>> import io
    >>> import os
    >>> import tempfile
    >>> import nrpy.c_function as cfc
    >>> from nrpy.helpers.generic import clang_format, validate_strings
    >>> sympy_1_15 = tuple(int(v) for v in sp.__version__.split(".")[:2]) >= (1, 15)
    >>> reference_name = "azimuthal_symmetry_spatial_lagrange_interpolation__rfm__SinhCylindricalv2n2"
    >>> if sympy_1_15:
    ...     reference_name += "__sympy_1_15"
    >>> cfc.CFunction_dict.clear()
    >>> with tempfile.TemporaryDirectory(dir=os.getcwd()) as project_dir:
    ...     old_cache_home = os.environ.get("XDG_CACHE_HOME")
    ...     _ = os.environ.__setitem__("XDG_CACHE_HOME", project_dir)
    ...     with contextlib.redirect_stdout(io.StringIO()):
    ...         _ = register_CFunction_azimuthal_symmetry_spatial_lagrange_interpolation(
    ...             "SinhCylindricalv2n2", enable_simd=True, project_dir=project_dir
    ...         )
    ...         generated = clang_format(
    ...             cfc.CFunction_dict[
    ...                 "azimuthal_symmetry_spatial_lagrange_interpolation__rfm__SinhCylindricalv2n2"
    ...             ].full_function
    ...         )
    ...         _ = validate_strings(
    ...             generated,
    ...             reference_name,
    ...             file_ext="c",
    ...         )
    ...     if old_cache_home is None:
    ...         _ = os.environ.pop("XDG_CACHE_HOME", None)
    ...     else:
    ...         _ = os.environ.__setitem__("XDG_CACHE_HOME", old_cache_home)
    """
    # Step 1: Validate the coordinate system and interpolation-array layout.
    if CoordSystem != "SinhCylindricalv2n2":
        raise ValueError(
            "azimuthal_symmetry_spatial_lagrange_interpolation is currently "
            "implemented only for CoordSystem='SinhCylindricalv2n2'; found "
            f"'{CoordSystem}'."
        )
    if interpolation_method not in ("g4DD", "g4DD_d0", "GammaUDD"):
        raise ValueError(
            "interpolation_method must be one of ('g4DD', 'g4DD_d0', 'GammaUDD'); "
            f"found '{interpolation_method}'."
        )
    if pcg.pcg_registration_phase():
        pcg.register_func_call(f"{__name__}.{cast(FT, cfr()).f_code.co_name}", locals())
        return None

    phi_dim, interp_dim0, interp_dim1 = 1, 0, 2
    is_gamma_method = interpolation_method == "GammaUDD"
    is_metric_time_derivative_method = interpolation_method == "g4DD_d0"
    record_component_count = {
        "g4DD": 13,
        "g4DD_d0": 23,
        "GammaUDD": 53,
    }[interpolation_method]

    _ = par.register_CodeParameter(
        "int",
        __name__,
        "numerical_spacetime_spatial_interp_half_width",
        2,
        commondata=True,
        add_to_parfile=True,
        description=(
            "Centered spatial Lagrange interpolation half-width n; the generated "
            "helper uses 2*n+1 stencil points in each interpolation direction."
        ),
    )
    register_numerical_interpolation_types()
    Bdefines_h.register_BHaH_defines(
        "azimuthal_symmetry_spatial_lagrange_interpolation",
        AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_INTERP_DEFINES.replace(
            "{record_component_count}", str(record_component_count)
        ),
    )

    # Step 2: Ensure required helper headers are copied into the project.
    if not enable_simd:
        copy_files(
            package="nrpy.helpers",
            filenames_list=["simd_intrinsics.h"],
            project_dir=project_dir,
            subdirectory="intrinsics",
        )
    copy_files(
        package="nrpy.infrastructures.BHaH.interpolation",
        filenames_list=[
            "differentiate_interpolation_lagrange_uniform.h",
            "interpolation_lagrange_uniform.h",
            "interpolation_lagrange_uniform_scalar.h",
        ],
        project_dir=project_dir,
        subdirectory="interpolation",
    )
    if (
        f"Cart_to_xx_and_nearest_i0i1i2_assume_valid__rfm__{CoordSystem}"
        not in cfc.CFunction_dict
    ):
        register_CFunction_Cart_to_xx_and_nearest_i0i1i2_assume_valid(
            CoordSystem, use_numerical_spacetime_nghosts=True
        )
    storage_exprs = {
        interp_dim0: "interp_0_storage_stencil[u]",
        interp_dim1: "interp_1_storage_stencil[v]",
        phi_dim: "phi_plane_storage_index",
    }

    includes = [
        "BHaH_defines.h",
        "BHaH_function_prototypes.h",
        "<math.h>",
        "<stdint.h>",
        "interpolation/differentiate_interpolation_lagrange_uniform.h",
        "interpolation/interpolation_lagrange_uniform.h",
    ]
    # Step 3: Emit the shared payload-index helper, then build only the
    # selected method's remaining generated helpers.
    point_index_prefunc = r"""
/**
 * Map one full-payload storage-grid index triplet to the serialized point order.
 *
 * @param[in] params Generated BHaH parameter struct.
 * @param i0_storage Storage-grid x0 index, including ghost zones.
 * @param i1_storage Storage-grid x1 index, including ghost zones.
 * @param i2_storage Storage-grid x2 index, including ghost zones.
 * @param[out] point_index Serialized zero-based point-record index.
 * @return Interpolation status code.
 */
int azimuthal_symmetry_spatial_lagrange_point_index_from_full_payload_indices(
    const params_struct *restrict params,
    const int i0_storage,
    const int i1_storage,
    const int i2_storage,
    uint64_t *restrict point_index) {
  const int payload_i0_count = params->Nxx_plus_2NGHOSTS0;
  const int payload_i1_count = params->Nxx_plus_2NGHOSTS1;
  const int payload_i2_count = params->Nxx_plus_2NGHOSTS2;

  if (i0_storage < 0 || i0_storage >= payload_i0_count ||
      i1_storage < 0 || i1_storage >= payload_i1_count ||
      i2_storage < 0 || i2_storage >= payload_i2_count)
    return AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_INTERP_UNSUPPORTED_STENCIL;

  *point_index =
      (uint64_t)i0_storage +
      (uint64_t)payload_i0_count *
          ((uint64_t)i1_storage +
           (uint64_t)payload_i1_count * (uint64_t)i2_storage);
  return AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_INTERP_SUCCESS;
} // END FUNCTION: azimuthal_symmetry_spatial_lagrange_point_index_from_full_payload_indices
"""

    rotation_angle = sp.Symbol("rotation_angle", real=True)
    cos_rotation = sp.cos(rotation_angle)
    sin_rotation = sp.sin(rotation_angle)
    rotation_matrix = sp.eye(4)
    rotation_matrix[1, 1] = cos_rotation
    rotation_matrix[1, 2] = -sin_rotation
    rotation_matrix[2, 1] = sin_rotation
    rotation_matrix[2, 2] = cos_rotation
    trigonometric_symbols = {
        cos_rotation: sp.Symbol("cos_delta", real=True),
        sin_rotation: sp.Symbol("sin_delta", real=True),
    }

    metric_rotation_assignments: Dict[str, str] = {}
    metric_phi_derivative_assignments = ""
    for source_array, output_array in (
        ("g4dd_ref", "g4dd_rot"),
        ("g4dd_interp_0_ref", f"g4dd_native_derivatives_rot[{interp_dim0}]"),
        ("g4dd_interp_1_ref", f"g4dd_native_derivatives_rot[{interp_dim1}]"),
    ):
        source_metric: List[List[sp.Expr]] = [
            [sp.sympify(0) for _ in range(4)] for _ in range(4)
        ]
        for source_idx, (source_mu, source_nu) in enumerate(_METRIC_COMPONENT_ORDER):
            source_symbol = sp.Symbol(f"{source_array}[{source_idx}]", real=True)
            source_metric[source_mu][source_nu] = source_symbol
            source_metric[source_nu][source_mu] = source_symbol

        rotated_metric_expressions: List[sp.Expr] = []
        metric_output_names: List[str] = []
        phi_derivative_expressions: List[sp.Expr] = []
        phi_derivative_names: List[str] = []
        for output_idx, (mu, nu) in enumerate(_METRIC_COMPONENT_ORDER):
            rotated_expression = sp.sympify(0)
            for source_mu in range(4):
                for source_nu in range(4):
                    rotated_expression += (
                        rotation_matrix[mu, source_mu]
                        * rotation_matrix[nu, source_nu]
                        * source_metric[source_mu][source_nu]
                    )
            rotated_expression = sp.expand(rotated_expression)
            rotated_metric_expressions.append(
                rotated_expression.xreplace(trigonometric_symbols)
            )
            metric_output_names.append(f"{output_array}[{output_idx}]")
            if source_array == "g4dd_ref":
                phi_derivative_expressions.append(
                    sp.expand(sp.diff(rotated_expression, rotation_angle)).xreplace(
                        trigonometric_symbols
                    )
                )
                phi_derivative_names.append(
                    f"g4dd_native_derivatives_rot[{phi_dim}][{output_idx}]"
                )

        metric_rotation_assignments[source_array] = c_codegen(
            rotated_metric_expressions,
            metric_output_names,
            enable_cse=False,
            include_braces=False,
            verbose=False,
        ).rstrip()
        if source_array == "g4dd_ref":
            metric_phi_derivative_assignments = c_codegen(
                phi_derivative_expressions,
                phi_derivative_names,
                enable_cse=False,
                include_braces=False,
                verbose=False,
            ).rstrip()

    if is_gamma_method:
        direct_gamma_metric_assignments = metric_rotation_assignments["g4dd_ref"]
        source_gamma: List[List[List[sp.Expr]]] = [
            [[sp.sympify(0) for _ in range(4)] for _ in range(4)] for _ in range(4)
        ]
        for source_idx, (source_alpha, source_mu, source_nu) in enumerate(
            _GAMMA_COMPONENT_ORDER
        ):
            source_symbol = sp.Symbol(f"gamma_ref[{source_idx}]", real=True)
            source_gamma[source_alpha][source_mu][source_nu] = source_symbol
            source_gamma[source_alpha][source_nu][source_mu] = source_symbol

        gamma_rotation_expressions: List[sp.Expr] = []
        gamma_output_names: List[str] = []
        for idx, (alpha, mu, nu) in enumerate(_GAMMA_COMPONENT_ORDER):
            rotated_expression = sp.sympify(0)
            for source_alpha in range(4):
                for source_mu in range(4):
                    for source_nu in range(4):
                        rotated_expression += (
                            rotation_matrix[alpha, source_alpha]
                            * rotation_matrix[mu, source_mu]
                            * rotation_matrix[nu, source_nu]
                            * source_gamma[source_alpha][source_mu][source_nu]
                        )
            gamma_rotation_expressions.append(
                sp.expand(rotated_expression).xreplace(trigonometric_symbols)
            )
            gamma_output_names.append(f"gamma_rot[{idx}]")
        direct_gamma_assignments = c_codegen(
            gamma_rotation_expressions,
            gamma_output_names,
            enable_cse=False,
            include_braces=False,
            verbose=False,
        ).rstrip()
        prefunc = (
            point_index_prefunc
            + r"""
/**
 * Accumulate metric and Christoffel components from one payload record.
 *
 * @param weight Two-dimensional Lagrange value weight.
 * @param[in] tensor_record Serialized payload record beginning at metric fields.
 * @param[in,out] g4dd_ref Interpolated metric on the selected stored phi plane.
 * @param[in,out] gamma_ref Interpolated Christoffel components on that plane.
 */
static void azimuthal_symmetry_spatial_lagrange_accumulate_gamma_record_direct(
    const REAL weight,
    const double *restrict tensor_record,
    REAL g4dd_ref[AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_RT_G4_COMPONENT_COUNT],
    REAL gamma_ref[AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_RT_GAMMA_COMPONENT_COUNT]) {
  for (int comp = 0;
       comp < AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_RT_G4_COMPONENT_COUNT;
       comp++)
    g4dd_ref[comp] += weight * (REAL)tensor_record[comp];
  for (int comp = 0;
       comp < AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_RT_GAMMA_COMPONENT_COUNT;
       comp++)
    gamma_ref[comp] +=
        weight * (REAL)tensor_record[
            AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_RT_G4_COMPONENT_COUNT + comp];
} // END FUNCTION: azimuthal_symmetry_spatial_lagrange_accumulate_gamma_record_direct

/**
 * Rotate metric and four-dimensional Christoffel components about the z axis.
 *
 * The rotation is constant and Cartesian, so no inhomogeneous connection
 * term is present in the Christoffel transformation.
 *
 * @param delta_phi Active rotation angle from stored plane to target azimuth.
 * @param[in] g4dd_ref Metric components on the selected stored phi plane.
 * @param[in] gamma_ref Christoffel components on the selected stored phi plane.
 * @param[out] g4dd_rot Metric components at the target azimuth.
 * @param[out] gamma_rot Christoffel components at the target azimuth.
 */
static void azimuthal_symmetry_spatial_lagrange_rotate_gamma_about_z(
    const REAL delta_phi,
    const REAL g4dd_ref[AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_RT_G4_COMPONENT_COUNT],
    const REAL gamma_ref[AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_RT_GAMMA_COMPONENT_COUNT],
    REAL g4dd_rot[AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_RT_G4_COMPONENT_COUNT],
    REAL gamma_rot[AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_RT_GAMMA_COMPONENT_COUNT]) {
  const REAL cos_delta = cos(delta_phi);
  const REAL sin_delta = sin(delta_phi);

{direct_gamma_metric_assignments}
{direct_gamma_assignments}
} // END FUNCTION: azimuthal_symmetry_spatial_lagrange_rotate_gamma_about_z
        """.replace(
                "{direct_gamma_metric_assignments}", direct_gamma_metric_assignments
            ).replace(
                "{direct_gamma_assignments}", direct_gamma_assignments
            )
        )
    else:
        rfm = reference_metric[CoordSystem]
        expressions: List[sp.Expr] = []
        output_names: List[str] = []
        for native_direction in range(3):
            for cartesian_direction in range(3):
                expressions.append(
                    sp.sympify(
                        rfm.Jac_dUrfm_dDCartUD[native_direction][cartesian_direction]
                    )
                )
                output_names.append(
                    f"inverse_jacobian[{native_direction}][{cartesian_direction}]"
                )

        substitutions: Dict[sp.Basic, sp.Basic] = {}
        for expression in expressions:
            for symbol in expression.free_symbols:
                symbol_name = str(symbol)
                if symbol_name not in ("xx0", "xx1", "xx2"):
                    substitutions[symbol] = sp.Symbol(f"params->{symbol_name}")
        expressions = [expression.xreplace(substitutions) for expression in expressions]
        inverse_jacobian_assignments = c_codegen(
            expressions,
            output_names,
            include_braces=False,
            verbose=False,
        ).rstrip()
        direct_metric_assignments = metric_rotation_assignments["g4dd_ref"]
        direct_interp_0_derivative_assignments = metric_rotation_assignments[
            "g4dd_interp_0_ref"
        ]
        direct_phi_derivative_assignments = metric_phi_derivative_assignments
        direct_interp_1_derivative_assignments = metric_rotation_assignments[
            "g4dd_interp_1_ref"
        ]
        metric_time_derivative_argument = (
            """    REAL g4dd_dt_ref[AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_RT_G4_DT_COMPONENT_COUNT],"""
            if is_metric_time_derivative_method
            else ""
        )
        metric_time_derivative_code = (
            """    const REAL metric_time_derivative =
        (REAL)tensor_record[
            AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_RT_G4_COMPONENT_COUNT + comp];
    g4dd_dt_ref[comp] += value_weight * metric_time_derivative;
"""
            if is_metric_time_derivative_method
            else ""
        )
        prefunc = (
            point_index_prefunc
            + r"""
/**
 * Evaluate the inverse reference-metric coordinate Jacobian at one native point.
 *
 * The generated entries satisfy
 * `inverse_jacobian[native_direction][cartesian_direction] =
 * d xx^native_direction / d xCart^cartesian_direction`.
 *
 * @param[in] params Generated BHaH parameter struct.
 * @param[in] xx Native target coordinates.
 * @param[out] inverse_jacobian Native-with-respect-to-Cartesian Jacobian.
 */
static void azimuthal_symmetry_spatial_lagrange_inverse_jacobian(
    const params_struct *restrict params,
    const REAL xx[3],
    REAL inverse_jacobian[3][3]) {
  const REAL xx0 = xx[0];
  const REAL xx1 = xx[1];
  const REAL xx2 = xx[2];
{inverse_jacobian_assignments}
} // END FUNCTION: azimuthal_symmetry_spatial_lagrange_inverse_jacobian

/**
 * Accumulate metric values and two native derivatives from one payload record.
 *
 * The record begins with the ten Cartesian-basis metric components after its
 * three Cartesian coordinate values have been skipped by the caller.
 *
 * @param value_weight Two-dimensional Lagrange value weight.
 * @param interp_0_derivative_weight Derivative weight in the first native interpolation direction.
 * @param interp_1_derivative_weight Derivative weight in the second native interpolation direction.
 * @param[in] tensor_record Serialized payload record beginning at the metric fields.
 * @param[in,out] g4dd_ref Interpolated metric on the selected stored phi plane.
{metric_time_derivative_doc} * @param[in,out] g4dd_interp_0_ref First native interpolation-direction derivative.
 * @param[in,out] g4dd_interp_1_ref Second native interpolation-direction derivative.
 */
static void azimuthal_symmetry_spatial_lagrange_accumulate_metric_record_direct(
    const REAL value_weight,
    const REAL interp_0_derivative_weight,
    const REAL interp_1_derivative_weight,
    const double *restrict tensor_record,
    REAL g4dd_ref[AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_RT_G4_COMPONENT_COUNT],
{metric_time_derivative_argument}
    REAL g4dd_interp_0_ref[AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_RT_G4_COMPONENT_COUNT],
    REAL g4dd_interp_1_ref[AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_RT_G4_COMPONENT_COUNT]) {
  for (int comp = 0;
       comp < AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_RT_G4_COMPONENT_COUNT;
       comp++) {
    const REAL metric_value = (REAL)tensor_record[comp];
    g4dd_ref[comp] += value_weight * metric_value;
{metric_time_derivative_code}
    g4dd_interp_0_ref[comp] += interp_0_derivative_weight * metric_value;
    g4dd_interp_1_ref[comp] += interp_1_derivative_weight * metric_value;
  } // END LOOP: for comp over serialized metric
} // END FUNCTION: azimuthal_symmetry_spatial_lagrange_accumulate_metric_record_direct

/**
 * Rotate the metric and native metric derivatives about the z axis.
 *
 * The two differentiated Lagrange reconstructions rotate as ordinary metric
 * tensors. The native phi derivative is generated analytically by
 * differentiating the same z-axis rotation used for the metric values. No
 * interpolation in phi is performed.
 *
 * @param delta_phi Active rotation angle from stored plane to target azimuth.
 * @param[in] g4dd_ref Metric components on the selected stored phi plane.
 * @param[in] g4dd_interp_0_ref First interpolated native derivative on that plane.
 * @param[in] g4dd_interp_1_ref Second interpolated native derivative on that plane.
 * @param[out] g4dd_rot Metric components at the target azimuth.
 * @param[out] g4dd_native_derivatives_rot Native derivatives at the target azimuth.
 */
static void azimuthal_symmetry_spatial_lagrange_rotate_metric_and_derivatives_about_z(
    const REAL delta_phi,
    const REAL g4dd_ref[AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_RT_G4_COMPONENT_COUNT],
    const REAL g4dd_interp_0_ref[AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_RT_G4_COMPONENT_COUNT],
    const REAL g4dd_interp_1_ref[AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_RT_G4_COMPONENT_COUNT],
    REAL g4dd_rot[AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_RT_G4_COMPONENT_COUNT],
    REAL g4dd_native_derivatives_rot[3][AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_RT_G4_COMPONENT_COUNT]) {
  const REAL cos_delta = cos(delta_phi);
  const REAL sin_delta = sin(delta_phi);

  for (int native_direction = 0; native_direction < 3; native_direction++)
    for (int comp = 0;
         comp < AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_RT_G4_COMPONENT_COUNT;
         comp++)
      g4dd_native_derivatives_rot[native_direction][comp] = 0.0;

{direct_metric_assignments}
{direct_interp_0_derivative_assignments}
{direct_phi_derivative_assignments}
{direct_interp_1_derivative_assignments}
} // END FUNCTION: azimuthal_symmetry_spatial_lagrange_rotate_metric_and_derivatives_about_z
""".replace("{inverse_jacobian_assignments}", inverse_jacobian_assignments)
            .replace("{direct_metric_assignments}", direct_metric_assignments)
            .replace(
                "{direct_interp_0_derivative_assignments}",
                direct_interp_0_derivative_assignments,
            )
            .replace(
                "{direct_phi_derivative_assignments}", direct_phi_derivative_assignments
            )
            .replace(
                "{direct_interp_1_derivative_assignments}",
                direct_interp_1_derivative_assignments,
            )
            .replace(
                "{metric_time_derivative_argument}", metric_time_derivative_argument
            )
            .replace(
                "{metric_time_derivative_doc}",
                (
                    " * @param[in,out] g4dd_dt_ref Interpolated coordinate-time metric derivative.\n"
                    if interpolation_method == "g4DD_d0"
                    else ""
                ),
            )
            .replace("{metric_time_derivative_code}", metric_time_derivative_code)
        )

    prefunc += _MASKED_SPATIAL_WEIGHTS

    cfunc_type = "int"
    name = "azimuthal_symmetry_spatial_lagrange_interpolation"
    params = """const NumericalSpatialContext *restrict context,
                const commondata_struct *restrict commondata,
                const params_struct *restrict params,
                const REAL x, const REAL y, const REAL z,
                const NumericalSpatialStencilCenter *restrict fixed_spatial_center,
                const int num_target_slices,
                const double *const *restrict slice_payloads,
                REAL *restrict g4dd_out,
                REAL *restrict rhs_geometry_out,
                const unsigned char *restrict spatial_mask"""

    if is_gamma_method:
        derivative_coefficient_declarations = ""
        derivative_coefficient_calculation = ""
        inverse_jacobian_setup = ""
        metric_time_declarations = ""
        metric_accumulation_call = """        azimuthal_symmetry_spatial_lagrange_accumulate_gamma_record_direct(
            value_weight, tensor_record, g4dd_ref, gamma_ref);"""
        metric_slice_processing = """
  // Step 5: Interpolate and rotate each requested time slice.
  for (int which_slice = 0; which_slice < num_target_slices; which_slice++) {
    const double *restrict slice_payload = slice_payloads[which_slice];
    REAL g4dd_ref[AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_RT_G4_COMPONENT_COUNT] = {0};
    REAL gamma_ref[AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_RT_GAMMA_COMPONENT_COUNT] = {0};
    REAL g4dd_rot[AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_RT_G4_COMPONENT_COUNT];
    REAL gamma_rot[AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_RT_GAMMA_COMPONENT_COUNT];

    if (slice_payload == NULL)
      return AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_INTERP_UNSUPPORTED_STENCIL;

    for (int v = 0; v < interp_order; v++) {
      for (int u = 0; u < interp_order; u++) {
        if (spatial_mask != NULL && value_weights[v][u] == 0.0 &&
            rho_weights[v][u] == 0.0 && z_weights[v][u] == 0.0)
          continue;
        const double *restrict tensor_record =
            slice_payload +
            mapped_point_index[v][u] *
                (uint64_t)
                    AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_RT_RECORD_COMPONENT_COUNT +
            3ULL;
        const REAL value_weight = value_weights[v][u];

        azimuthal_symmetry_spatial_lagrange_accumulate_gamma_record_direct(
            value_weight, tensor_record, g4dd_ref, gamma_ref);
      } // END LOOP: for u over first interpolation-dimension
    } // END LOOP: for v over second interpolation-dimension

    azimuthal_symmetry_spatial_lagrange_rotate_gamma_about_z(
        target_phi - phi_ref, g4dd_ref, gamma_ref, g4dd_rot, gamma_rot);

    REAL *restrict g4dd_slice_out =
        &g4dd_out[which_slice *
                  AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_RT_G4_COMPONENT_COUNT];
    REAL *restrict gamma_slice_out =
        &rhs_geometry_out[
            which_slice *
            AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_RT_GAMMA_COMPONENT_COUNT];
    for (int comp = 0;
         comp < AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_RT_G4_COMPONENT_COUNT;
         comp++)
      g4dd_slice_out[comp] = g4dd_rot[comp];
    for (int comp = 0;
         comp < AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_RT_GAMMA_COMPONENT_COUNT;
         comp++)
      gamma_slice_out[comp] = gamma_rot[comp];
  } // END LOOP: for which_slice over requested slice
"""
    else:
        derivative_coefficient_declarations = """  REAL derivative_coeff_interp_0[interp_order];
  REAL derivative_coeff_interp_1[interp_order];"""
        derivative_coefficient_calculation = """  compute_lagrange_basis_derivative_coeffs_xi(
      interp_order, inv_denom, diffs_interp_0, derivative_coeff_interp_0);
  compute_lagrange_basis_derivative_coeffs_xi(
      interp_order, inv_denom, diffs_interp_1, derivative_coeff_interp_1);"""
        inverse_jacobian_setup = """
  // Step 4: Evaluate the native-with-respect-to-Cartesian Jacobian once for
  // this target position. It is common to every requested time slice.
  REAL inverse_jacobian[3][3];
  azimuthal_symmetry_spatial_lagrange_inverse_jacobian(
      params, xx_target, inverse_jacobian);
  for (int native_direction = 0; native_direction < 3; native_direction++)
    for (int cartesian_direction = 0; cartesian_direction < 3;
         cartesian_direction++)
      if (!isfinite((double)inverse_jacobian[native_direction][cartesian_direction]))
        return AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_INTERP_INVALID_TARGET;
"""
        metric_time_declarations = (
            """    REAL g4dd_dt_ref[AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_RT_G4_DT_COMPONENT_COUNT] = {0};
    REAL g4dd_dt_rot[AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_RT_G4_DT_COMPONENT_COUNT];
    const REAL g4dd_dt_zero[AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_RT_G4_COMPONENT_COUNT] = {0};
    REAL g4dd_dt_native_derivatives_rot[3][AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_RT_G4_COMPONENT_COUNT];
"""
            if is_metric_time_derivative_method
            else ""
        )
        metric_accumulation_call = (
            """        azimuthal_symmetry_spatial_lagrange_accumulate_metric_record_direct(
            value_weight, interp_0_derivative_weight,
            interp_1_derivative_weight, tensor_record, g4dd_ref,
            g4dd_dt_ref, g4dd_interp_0_ref, g4dd_interp_1_ref);"""
            if is_metric_time_derivative_method
            else """        azimuthal_symmetry_spatial_lagrange_accumulate_metric_record_direct(
            value_weight, interp_0_derivative_weight,
            interp_1_derivative_weight, tensor_record, g4dd_ref,
            g4dd_interp_0_ref, g4dd_interp_1_ref);"""
        )
        metric_time_rotation = (
            """    azimuthal_symmetry_spatial_lagrange_rotate_metric_and_derivatives_about_z(
        target_phi - phi_ref, g4dd_dt_ref, g4dd_dt_zero, g4dd_dt_zero,
        g4dd_dt_rot, g4dd_dt_native_derivatives_rot);
"""
            if is_metric_time_derivative_method
            else ""
        )
        metric_time_output = (
            """      metric_derivative_slice_out[4 * metric_component] =
          g4dd_dt_rot[metric_component];"""
            if is_metric_time_derivative_method
            else """      metric_derivative_slice_out[4 * metric_component] = 0.0;"""
        )
        metric_slice_processing = (
            """
  // Step 5: Interpolate and differentiate each requested time slice.
  for (int which_slice = 0; which_slice < num_target_slices; which_slice++) {
    const double *restrict slice_payload = slice_payloads[which_slice];
    REAL g4dd_ref[AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_RT_G4_COMPONENT_COUNT] = {0};
    REAL g4dd_interp_0_ref[AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_RT_G4_COMPONENT_COUNT] = {0};
    REAL g4dd_interp_1_ref[AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_RT_G4_COMPONENT_COUNT] = {0};
{metric_time_declarations}    REAL g4dd_rot[AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_RT_G4_COMPONENT_COUNT];
    REAL g4dd_native_derivatives_rot[3][AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_RT_G4_COMPONENT_COUNT];

    if (slice_payload == NULL)
      return AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_INTERP_UNSUPPORTED_STENCIL;

    for (int v = 0; v < interp_order; v++) {
      for (int u = 0; u < interp_order; u++) {
        if (spatial_mask != NULL && value_weights[v][u] == 0.0 &&
            rho_weights[v][u] == 0.0 && z_weights[v][u] == 0.0)
          continue;
        const double *restrict tensor_record =
            slice_payload +
            mapped_point_index[v][u] *
                (uint64_t)
                    AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_RT_RECORD_COMPONENT_COUNT +
            3ULL;
        const REAL value_weight = value_weights[v][u];
        const REAL interp_0_derivative_weight = rho_weights[v][u];
        const REAL interp_1_derivative_weight = z_weights[v][u];

{metric_accumulation_call}
      } // END LOOP: for u over first interpolation-dimension
    } // END LOOP: for v over second interpolation-dimension

    azimuthal_symmetry_spatial_lagrange_rotate_metric_and_derivatives_about_z(
        target_phi - phi_ref, g4dd_ref, g4dd_interp_0_ref,
        g4dd_interp_1_ref, g4dd_rot, g4dd_native_derivatives_rot);
{metric_time_rotation}
    REAL *restrict g4dd_slice_out =
        &g4dd_out[which_slice *
                  AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_RT_G4_COMPONENT_COUNT];
    REAL *restrict metric_derivative_slice_out =
        &rhs_geometry_out[
            which_slice *
            AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_RT_METRIC_DERIVATIVE_COMPONENT_COUNT];

    // Step 5.a: Transform only the derivative index from native coordinates
    // to Cartesian coordinates, with direction order (dt, dx, dy, dz).
    for (int metric_component = 0;
         metric_component < AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_RT_G4_COMPONENT_COUNT;
         metric_component++) {
      g4dd_slice_out[metric_component] = g4dd_rot[metric_component];
{metric_time_output}
      for (int cartesian_direction = 0; cartesian_direction < 3;
           cartesian_direction++) {
        REAL cartesian_derivative = 0.0;
        for (int native_direction = 0; native_direction < 3;
             native_direction++)
          cartesian_derivative +=
              inverse_jacobian[native_direction][cartesian_direction] *
              g4dd_native_derivatives_rot[native_direction][metric_component];
        metric_derivative_slice_out[
            4 * metric_component + cartesian_direction + 1] =
            cartesian_derivative;
      } // END LOOP: Cartesian directions x y z
    } // END LOOP: for metric_component over symmetric g4DD
  } // END LOOP: for which_slice over requested slice
""".replace("{metric_time_declarations}", metric_time_declarations)
            .replace("{metric_accumulation_call}", metric_accumulation_call)
            .replace("{metric_time_rotation}", metric_time_rotation)
            .replace("{metric_time_output}", metric_time_output)
        )

    derivative_weights = (
        """        rho_weights[v][u] = normalization_2d * coeff_interp_1[v] * derivative_coeff_interp_0[u];
        z_weights[v][u] = normalization_2d * derivative_coeff_interp_1[v] * coeff_interp_0[u];"""
        if not is_gamma_method
        else """        rho_weights[v][u] = z_weights[v][u] = 0.0;"""
    )
    coefficient_calculation = (
        r"""
  REAL value_weights[interp_order][interp_order];
  REAL rho_weights[interp_order][interp_order];
  REAL z_weights[interp_order][interp_order];
  if (spatial_mask != NULL) {
    const int status = spatial_lagrange_masked_weights(
        interp_order, target_interp_0, target_interp_1, src_interp_0_stencil,
        src_interp_1_stencil, spatial_mask, value_weights, rho_weights, z_weights);
    if (status != AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_INTERP_SUCCESS)
      return status;
  } else {
    REAL inv_denom[interp_order];
    REAL diffs_interp_0[interp_order], diffs_interp_1[interp_order];
    REAL coeff_interp_0[interp_order], coeff_interp_1[interp_order];
{derivative_coefficient_declarations}
    compute_inv_denom(interp_order, inv_denom);
    compute_diffs_xi(
        interp_order, target_interp_0, src_interp_0_stencil, diffs_interp_0);
    compute_diffs_xi(
        interp_order, target_interp_1, src_interp_1_stencil, diffs_interp_1);
    compute_lagrange_basis_coeffs_xi(
        interp_order, inv_denom, diffs_interp_0, coeff_interp_0);
    compute_lagrange_basis_coeffs_xi(
        interp_order, inv_denom, diffs_interp_1, coeff_interp_1);
{derivative_coefficient_calculation}
    const REAL normalization_2d =
        pow((REAL)(params->dxx0 * params->dxx2), -(interp_order - 1));
    for (int v = 0; v < interp_order; v++) {
      for (int u = 0; u < interp_order; u++) {
        value_weights[v][u] = normalization_2d * coeff_interp_1[v] * coeff_interp_0[u];
{derivative_weights}
      } // END LOOP: rho stencil
    } // END LOOP: z stencil
  } // END ELSE: ordinary Lagrange weights
""".replace(
            "{derivative_coefficient_declarations}", derivative_coefficient_declarations
        )
        .replace(
            "{derivative_coefficient_calculation}", derivative_coefficient_calculation
        )
        .replace("{derivative_weights}", derivative_weights)
    )

    # Step 4: Use placeholder replacement for generated symbols so the raw C
    # body can keep ordinary braces instead of escaped f-string braces.
    body = (
        r"""
  // Step 1: Validate pointers, then convert the target Cartesian point to
  // native coordinates.
  if (context == NULL || commondata == NULL || params == NULL ||
      slice_payloads == NULL || g4dd_out == NULL || rhs_geometry_out == NULL ||
      num_target_slices <= 0)
    return AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_INTERP_INVALID_TARGET;

  const REAL xCart[3] = {x, y, z};
  REAL xx_target[3];
  int automatic_center_idx[3];
  int selected_center_idx[3];
  if (time_window_manager_numerical_resolve_spatial_target_and_stencil(
          params, xCart, fixed_spatial_center, xx_target,
          automatic_center_idx, selected_center_idx) !=
      TIME_WINDOW_MANAGER_NUMERICAL_SUCCESS)
    return AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_INTERP_INVALID_TARGET;

  const REAL target_interp_0 = xx_target[{interp_dim0}];
  const REAL target_interp_1 = xx_target[{interp_dim1}];
  REAL target_phi = xx_target[{phi_dim}];
  const REAL x_local = x - params->Cart_originx, y_local = y - params->Cart_originy;
  const REAL rho_sq = x_local * x_local + y_local * y_local;
  const REAL origin_epsilon = 1.0e-14;
  const REAL axis_rho_epsilon = 1.0e-14;
  const int n_interp_ghosts = commondata->numerical_spacetime_spatial_interp_half_width;
  const long int interp_order_long = 2L * (long int)n_interp_ghosts + 1L;
  const REAL phi0 = (REAL)context->stored_phi_samples[0];
  const REAL phi1 = (REAL)context->stored_phi_samples[1];
  REAL phi_delta = phi1 - phi0;

  if (!isfinite((double)target_interp_0) ||
      !isfinite((double)target_interp_1) || !isfinite((double)target_phi))
    return AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_INTERP_INVALID_TARGET;
  if (target_phi >= (REAL)AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_INTERP_PI - (REAL)1.0e-12 &&
      target_phi <= (REAL)AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_INTERP_PI + (REAL)1.0e-12)
    target_phi -= (REAL)(2.0 * AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_INTERP_PI);
  if (target_phi < (REAL)(-AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_INTERP_PI - 1.0e-12) ||
      target_phi > (REAL)(AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_INTERP_PI + 1.0e-12))
    return AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_INTERP_INVALID_TARGET;

  // The azimuthal rotation and inverse cylindrical/spherical Jacobians are
  // singular on the symmetry axis, so retain the existing axis rejection.
  if (target_interp_0 <= origin_epsilon ||
      rho_sq <= axis_rho_epsilon * axis_rho_epsilon)
    return AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_INTERP_INVALID_TARGET;
  while (phi_delta <= (REAL)(-AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_INTERP_PI))
    phi_delta += (REAL)(2.0 * AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_INTERP_PI);
  while (phi_delta > (REAL)AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_INTERP_PI)
    phi_delta -= (REAL)(2.0 * AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_INTERP_PI);
  if (params->Nxx{phi_dim} != 2 || !isfinite((double)phi0) ||
      !isfinite((double)phi1) ||
      fabs((double)(fabs((double)phi_delta) -
                    AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_INTERP_PI)) > 1.0e-12)
    return AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_INTERP_UNSUPPORTED_STENCIL;
  if (n_interp_ghosts < 0 ||
      n_interp_ghosts > AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_INTERP_MAX_HALF_WIDTH ||
      interp_order_long > (long int)params->Nxx_plus_2NGHOSTS{interp_dim0} ||
      interp_order_long > (long int)params->Nxx_plus_2NGHOSTS{interp_dim1})
    return AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_INTERP_UNSUPPORTED_STENCIL;

  // Step 2: Select one stored phi plane and construct value and derivative
  // coefficients on the two-dimensional native stencil.
  const int interp_order = (int)interp_order_long;
  const int phi_plane = target_phi < (REAL)0.0 ? 0 : 1;
  const int phi_plane_storage_index = params->numerical_spacetime_nghosts + phi_plane;
  const REAL phi_ref = (REAL)context->stored_phi_samples[phi_plane];

  REAL src_interp_0_stencil[interp_order];
  REAL src_interp_1_stencil[interp_order];
  uint64_t mapped_point_index[interp_order][interp_order];
  int interp_0_storage_stencil[interp_order];
  int interp_1_storage_stencil[interp_order];

  for (int u = 0; u < interp_order; u++) {
    const int interp_0_raw = selected_center_idx[{interp_dim0}] + (u - n_interp_ghosts);
    interp_0_storage_stencil[u] = interp_0_raw;
    src_interp_0_stencil[u] =
        (REAL)(params->xxmin{interp_dim0} +
               (((interp_0_raw - params->numerical_spacetime_nghosts) + 0.5) * params->dxx{interp_dim0}));
  } // END LOOP: for u over first interpolation-dimension
  for (int v = 0; v < interp_order; v++) {
    const int interp_1_raw = selected_center_idx[{interp_dim1}] + (v - n_interp_ghosts);
    interp_1_storage_stencil[v] = interp_1_raw;
    src_interp_1_stencil[v] =
        (REAL)(params->xxmin{interp_dim1} +
               (((interp_1_raw - params->numerical_spacetime_nghosts) + 0.5) * params->dxx{interp_dim1}));
  } // END LOOP: for v over second interpolation-dimension

{coefficient_calculation}

  // Step 3: Convert each raw storage-grid stencil node to one payload index.
  for (int v = 0; v < interp_order; v++) {
    for (int u = 0; u < interp_order; u++) {
      const int i0_storage = {i0_storage_expr};
      const int i1_storage = {i1_storage_expr};
      const int i2_storage = {i2_storage_expr};
      const int index_status =
          azimuthal_symmetry_spatial_lagrange_point_index_from_full_payload_indices(
              params, i0_storage, i1_storage, i2_storage,
              &mapped_point_index[v][u]);
      if (index_status != AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_INTERP_SUCCESS)
        return index_status;
    } // END LOOP: for u over first interpolation-dimension
  } // END LOOP: for v over second interpolation-dimension

{inverse_jacobian_setup}

{metric_slice_processing}

  return AZIMUTHAL_SYMMETRY_SPATIAL_LAGRANGE_INTERP_SUCCESS;
""".replace("{phi_dim}", str(phi_dim))
        .replace("{interp_dim0}", str(interp_dim0))
        .replace("{interp_dim1}", str(interp_dim1))
        .replace("{i0_storage_expr}", storage_exprs[0])
        .replace("{i1_storage_expr}", storage_exprs[1])
        .replace("{i2_storage_expr}", storage_exprs[2])
        .replace("{coefficient_calculation}", coefficient_calculation)
        .replace("{inverse_jacobian_setup}", inverse_jacobian_setup)
        .replace("{metric_slice_processing}", metric_slice_processing)
    )

    desc = r"""Interpolate the selected Cartesian geometry bundle.

The helper reads the ten metric values and the selected secondary payload from
the full ghost-zone-inclusive records. ``g4DD`` reconstructs all spatial metric
derivatives and sets the ten temporal slots to zero. ``g4DD_d0`` reads and
rotates the ten stored temporal metric derivatives while reconstructing the
spatial derivatives. ``GammaUDD`` interpolates and rotates the forty stored
Christoffel components.

Axisymmetry is handled without phi interpolation. The interpolated Cartesian
quantities are rotated from one stored reference-phi plane to the target
azimuth. The metric derivative index is transformed to Cartesian with the
inverse Jacobian generated from
`reference_metric[CoordSystem].Jac_dUrfm_dDCartUD` for the two metric methods.
The Christoffel rotation uses the constant Cartesian z-axis transformation.

The neutral `rhs_geometry_out` buffer contains forty values per slice. Its
meaning is fixed by the selected code-generation method: metric derivatives
for the two metric methods or Christoffel components for ``GammaUDD``.

@param[in] context Trusted spatial context.
@param[in] commondata Common interpolation parameters.
@param[in] params Generated BHaH grid and reference-metric parameters.
@param x Cartesian x coordinate.
@param y Cartesian y coordinate.
@param z Cartesian z coordinate.
@param[in] fixed_spatial_center Optional trial-locked native centers.
@param num_target_slices Number of mapped slice payload pointers.
@param[in] slice_payloads Mapped ghost-zone-inclusive slice payload pointers.
@param[out] g4dd_out Flat metric output, ten values per slice.
@param[out] rhs_geometry_out Forty metric-derivative or Christoffel values per slice, as selected at generation time.
@param[in] spatial_mask Optional row-major spatial exclusion bytes.
@return Interpolation status code.
"""

    cfc.register_CFunction(
        includes=includes,
        prefunc=prefunc,
        desc=desc,
        cfunc_type=cfunc_type,
        CoordSystem_for_wrapper_func=CoordSystem,
        name=name,
        params=params,
        include_CodeParameters_h=False,
        body=body,
    )
    return pcg.NRPyEnv()


if __name__ == "__main__":
    import doctest
    import sys

    results = doctest.testmod()

    if results.failed > 0:
        print(f"Doctest failed: {results.failed} of {results.attempted} test(s)")
        sys.exit(1)
    else:
        print(f"Doctest passed: All {results.attempted} test(s) passed")
