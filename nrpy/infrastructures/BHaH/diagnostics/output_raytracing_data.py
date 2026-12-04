"""
Register a C function that exports Cartesian-output-basis raytracing data.

This module generates a BHaH diagnostics helper that, on each scheduled output
step, evaluates the Cartesian covariant four-metric from the native BSSN
evolution state using the transformed symbolic recipe in
``nrpy.equations.general_relativity.geodesics.geodesics``, and writes a stable
binary spacetime slice for later raytracing.

Depending on ``raytracing_data_mode``, each slice stores the Cartesian metric
alone, the metric plus its time derivative, or the metric plus Christoffels.
The reader reconstructs geometry absent from the selected slice format.

Author: Dalton J. Moone
        daltonmoone **at** gmail **dot** com
"""

from inspect import currentframe as cfr
from types import FrameType as FT
from typing import List, Tuple, Union, cast

import sympy as sp

import nrpy.c_codegen as ccg
import nrpy.c_function as cfc
import nrpy.helpers.parallel_codegen as pcg
import nrpy.params as par
from nrpy.helpers.expression_utils import (
    generate_definition_header,
    get_params_commondata_symbols_from_expr_list,
)
from nrpy.infrastructures import BHaH

SUPPORTED_RAYTRACING_DATA_MODES = ("g4DD", "g4DD_d0", "GammaUDD", "all")

METRIC_COMPONENTS: List[Tuple[Tuple[int, int], str]] = [
    ((0, 0), "g4DD00"),
    ((0, 1), "g4DD01"),
    ((0, 2), "g4DD02"),
    ((0, 3), "g4DD03"),
    ((1, 1), "g4DD11"),
    ((1, 2), "g4DD12"),
    ((1, 3), "g4DD13"),
    ((2, 2), "g4DD22"),
    ((2, 3), "g4DD23"),
    ((3, 3), "g4DD33"),
]

METRIC_D0_COMPONENTS: List[Tuple[Tuple[int, int], str]] = [
    ((mu, nu), f"g4DDdt{mu}{nu}") for (mu, nu), _ in METRIC_COMPONENTS
]

CHRISTOFFEL_COMPONENTS: List[Tuple[Tuple[int, int, int], str]] = [
    ((alpha, mu, nu), f"Gamma4UDD{alpha}{mu}{nu}")
    for alpha in range(4)
    for mu in range(4)
    for nu in range(mu, 4)
]


def _validate_fixed_width_string(text: str, field_bytes: int, label: str) -> None:
    """
    Validate that a fixed-width on-disk string fits its serialized field.

    The binary writer stores null-padded strings and rejects any text whose
    encoded length would fill or exceed the field. Checking this at Python
    code-generation time is cheaper than discovering the mismatch during a run.

    :param text: String that will be serialized into the fixed-width field.
    :param field_bytes: Exact field width in bytes.
    :param label: Human-readable label for error reporting.
    :raises ValueError: If the string cannot fit in the fixed-width field.
    """
    if len(text.encode("ascii")) >= field_bytes:
        raise ValueError(
            f"String '{text}' for {label} exceeds fixed-width field size "
            f"{field_bytes}."
        )


def register_CFunction_output_raytracing_data(
    CoordSystem: str,
    enable_rfm_precompute: bool,
    raytracing_data_mode: str = "g4DD",
    enable_RbarDD_gridfunctions: bool = False,
    enable_static_christoffels: bool = False,
) -> Union[None, pcg.NRPyEnv_type]:
    """
    Construct and register the Cartesian-output-basis raytracing binary exporter.

    The generated C helper writes one binary file per diagnostics output in a
    method-specific directory. Each file contains
    a fixed-size self-describing header, the physical simulation time, and one
    point record per full logical-grid point, including ghost zones. Each
    point record stores:

    1. Cartesian coordinates ``(x, y, z)``.
    2. The 10 unique covariant four-metric components ``g4DD`` in a fixed
       upper-triangular order.
    3. Ten metric time derivatives in ``g4DD_d0`` or forty Christoffels in
       ``GammaUDD``. Mode ``all`` writes a file in each format.

    The exporter evaluates Cartesian metric expressions only on interior
    points. Cartesian coordinates are evaluated on the full logical grid.
    Ghost-zone tensor records are then filled using the existing BHaH
    boundary ordering: pure outer ghost zones are extrapolated first, and
    inner-boundary records are copied from their mapped source records in
    ``bcstruct``. The file stores point records in zero-based array order
    and records the logical-grid interval ``[-NGHOSTS, Nxx + NGHOSTS)``.

    :param CoordSystem: Coordinate system used by the evolved BSSN state.
    :param enable_rfm_precompute: Whether the generated project uses
        reference-metric precomputation.
    :param raytracing_data_mode: Data written by the generated exporter.
    :param enable_RbarDD_gridfunctions: Whether the generated project registers
        the Ricci path needed by derivative/Christoffel output.
    :param enable_static_christoffels: Whether the last scheduled qualifying
        GammaUDD output may use static-spacetime Christoffels. The diagnostics
        scheduler supplies the per-call selection flag; the option is
        disabled by default.
    :return: None if in registration phase, else the updated NRPy environment.
    :raises ValueError: If ``CoordSystem`` is not a string.
    :raises ValueError: If ``enable_rfm_precompute`` is not a bool.
    :raises ValueError: If ``raytracing_data_mode`` is unsupported.
    :raises ValueError: If a method requiring RHS data is used without the
        required Ricci/RHS setup.
    :raises ValueError: If the generated project uses CUDA parallelization.
    """
    if not isinstance(CoordSystem, str):
        raise ValueError(
            f"CoordSystem must be a string, got {type(CoordSystem).__name__}"
        )
    if not isinstance(enable_rfm_precompute, bool):
        raise ValueError(
            "enable_rfm_precompute must be a bool, "
            f"got {type(enable_rfm_precompute).__name__}"
        )
    if raytracing_data_mode not in SUPPORTED_RAYTRACING_DATA_MODES:
        raise ValueError(
            f"raytracing_data_mode must be one of {SUPPORTED_RAYTRACING_DATA_MODES}, "
            f"got '{raytracing_data_mode}'."
        )
    if not isinstance(enable_RbarDD_gridfunctions, bool):
        raise ValueError(
            "enable_RbarDD_gridfunctions must be a bool, "
            f"got {type(enable_RbarDD_gridfunctions).__name__}"
        )
    if not isinstance(enable_static_christoffels, bool):
        raise ValueError(
            "enable_static_christoffels must be a bool, "
            f"got {type(enable_static_christoffels).__name__}"
        )
    if raytracing_data_mode in ("g4DD_d0", "GammaUDD", "all"):
        if not enable_rfm_precompute:
            raise ValueError(
                f"{raytracing_data_mode} output requires enable_rfm_precompute=True."
            )
        if not enable_RbarDD_gridfunctions:
            raise ValueError(
                f"{raytracing_data_mode} output requires "
                "enable_RbarDD_gridfunctions=True."
            )
    if enable_static_christoffels and raytracing_data_mode not in (
        "GammaUDD",
        "all",
    ):
        raise ValueError(
            "enable_static_christoffels is valid only for GammaUDD or all output."
        )
    if pcg.pcg_registration_phase():
        pcg.register_func_call(f"{__name__}.{cast(FT, cfr()).f_code.co_name}", locals())
        return None

    parallelization = cast(str, par.parval_from_str("parallelization"))
    if parallelization == "cuda":
        raise ValueError(
            "Raytracing binary exporters currently support only host/OpenMP builds."
        )

    # Import the BSSN quantities module so the conformal-factor parameter is registered.
    # pylint: disable-next=import-outside-toplevel
    __import__("nrpy.equations.general_relativity.BSSN_quantities")

    # pylint: disable-next=import-outside-toplevel
    from nrpy.equations.general_relativity.geodesics.geodesics import (
        symbolic_christoffel_recipe_from_bssn_grid_basis,
        symbolic_g4DD_dt_recipe_from_bssn_grid_basis,
        symbolic_g4DD_recipe_from_bssn_grid_basis,
    )

    # Step 1: Build the transformed symbolic recipes required by the selected mode.
    g4DD = symbolic_g4DD_recipe_from_bssn_grid_basis(
        bssn_coord_system=CoordSystem,
        target_basis="Cartesian",
        enable_bssn_rfm_precompute=enable_rfm_precompute,
    )
    g4DD_d0 = None
    Gamma4UDD = None
    Gamma4UDD_static = None
    if raytracing_data_mode in ("g4DD_d0", "all"):
        g4DD_d0 = symbolic_g4DD_dt_recipe_from_bssn_grid_basis(
            bssn_coord_system=CoordSystem,
            target_basis="Cartesian",
            enable_bssn_rfm_precompute=enable_rfm_precompute,
        )
    if raytracing_data_mode in ("GammaUDD", "all"):
        Gamma4UDD = symbolic_christoffel_recipe_from_bssn_grid_basis(
            bssn_coord_system=CoordSystem,
            target_basis="Cartesian",
            enable_bssn_rfm_precompute=enable_rfm_precompute,
        )
        if enable_static_christoffels:
            Gamma4UDD_static = symbolic_christoffel_recipe_from_bssn_grid_basis(
                bssn_coord_system=CoordSystem,
                target_basis="Cartesian",
                enable_bssn_rfm_precompute=enable_rfm_precompute,
                use_static_time_derivatives=True,
            )

    # Generate only the fields written by the requested slice files.
    expr_list: List[sp.Expr] = [g4DD[mu][nu] for (mu, nu), _ in METRIC_COMPONENTS]
    lhs_list = [f"REAL {name}" for _, name in METRIC_COMPONENTS]
    if g4DD_d0 is not None:
        expr_list.extend(g4DD_d0[mu][nu] for (mu, nu), _ in METRIC_D0_COMPONENTS)
        lhs_list.extend(f"REAL {name}" for _, name in METRIC_D0_COMPONENTS)
    if Gamma4UDD is not None:
        expr_list.extend(
            Gamma4UDD[alpha][mu][nu] for (alpha, mu, nu), _ in CHRISTOFFEL_COMPONENTS
        )
        lhs_list.extend(f"REAL {name}" for _, name in CHRISTOFFEL_COMPONENTS)
    static_gamma = (
        [
            Gamma4UDD_static[alpha][mu][nu]
            for (alpha, mu, nu), _ in CHRISTOFFEL_COMPONENTS
        ]
        if Gamma4UDD_static is not None
        else []
    )

    # Generate local bindings for parameters used by either point calculation.
    params_symbols, commondata_symbols = get_params_commondata_symbols_from_expr_list(
        expr_list + static_gamma
    )
    params_definitions = generate_definition_header(
        params_symbols,
        enable_intrinsics=False,
        var_access="params->",
    )
    commondata_definitions = generate_definition_header(
        commondata_symbols,
        enable_intrinsics=False,
        var_access="commondata->",
    )

    # Each file shares the coordinate and metric fields, with optional tensor fields.
    modes = {
        "g4DD": ("NRPYRTMETRIC1", "NRPy RT metric data", "Cartesian g4DD", ()),
        "g4DD_d0": (
            "NRPYRTMETRIC2",
            "NRPy RT metric and dt data",
            "Cartesian g4DD+g4DDdt",
            tuple(name for _, name in METRIC_D0_COMPONENTS),
        ),
        "GammaUDD": (
            "NRPYRTDATA4D",
            "NRPy RT spacetime data",
            "Cartesian g4DD+Gamma4UDD",
            tuple(name for _, name in CHRISTOFFEL_COMPONENTS),
        ),
    }
    selected_modes = (
        tuple(modes) if raytracing_data_mode == "all" else (raytracing_data_mode,)
    )
    metric_names = tuple(name for _, name in METRIC_COMPONENTS)
    cf_convention = cast(str, par.parval_from_str("EvolvedConformalFactor_cf"))
    _validate_fixed_width_string(CoordSystem, 32, "source_coord_system")
    _validate_fixed_width_string(cf_convention, 32, "cf_convention")
    for mode in selected_modes:
        _, label, format_name, secondary_names = modes[mode]
        _validate_fixed_width_string(label, 32, "header_label")
        _validate_fixed_width_string(format_name, 32, "format_name")
        for name in metric_names + secondary_names:
            _validate_fixed_width_string(name, 24, "record_component_names")
        for name in metric_names + (secondary_names if mode == "GammaUDD" else ()):
            _validate_fixed_width_string(name, 16, "tensor_component_names")

    rhs_bindings = ""
    if raytracing_data_mode != "g4DD":
        rhs_bindings = """
  MAYBE_UNUSED const REAL alpha_d0 = rhs_gfs[IDX4pt(ALPHAGF, idx3)];
  MAYBE_UNUSED const REAL vetU_d00 = rhs_gfs[IDX4pt(VETU0GF, idx3)];
  MAYBE_UNUSED const REAL vetU_d01 = rhs_gfs[IDX4pt(VETU1GF, idx3)];
  MAYBE_UNUSED const REAL vetU_d02 = rhs_gfs[IDX4pt(VETU2GF, idx3)];
"""

    point_bindings = rf"""
{commondata_definitions}
{params_definitions}
  MAYBE_UNUSED const REAL invdxx0 = params->invdxx0;
  MAYBE_UNUSED const REAL invdxx1 = params->invdxx1;
  MAYBE_UNUSED const REAL invdxx2 = params->invdxx2;
  MAYBE_UNUSED const REAL xx0 = xx[0][i0];
  MAYBE_UNUSED const REAL xx1 = xx[1][i1];
  MAYBE_UNUSED const REAL xx2 = xx[2][i2];
  MAYBE_UNUSED const int idx3 = IDX3(i0, i1, i2);
  const uint64_t point_index = raytracing_data_point_index_from_logical_indices(
      i0 - NGHOSTS, i1 - NGHOSTS, i2 - NGHOSTS, payload_i0_start,
      payload_i1_start, payload_i2_start, (uint64_t)Nxx_plus_2NGHOSTS0_u32,
      (uint64_t)Nxx_plus_2NGHOSTS1_u32, (uint64_t)Nxx_plus_2NGHOSTS2_u32);
{rhs_bindings}
  const REAL *restrict in_gfs = y_n_gfs;
"""
    point_output = ""
    for channel in selected_modes:
        field_names = modes[channel][3]
        suffix = f"_{channel}"
        buffer_name = f"payload{suffix}"
        point_bindings += (
            f"  const uint64_t base_index{suffix} = "
            f"point_index * (uint64_t)point_record_real_count{suffix};\n"
        )
        component_names = tuple(name for _, name in METRIC_COMPONENTS) + field_names
        for index, name in enumerate(component_names, start=3):
            point_output += (
                f"  {buffer_name}[base_index{suffix} + {index}] = (double){name};\n"
            )

    # Select the Christoffel calculation before entering the OpenMP grid loop.
    expression_variants = [expr_list]
    if static_gamma:
        expression_variants.append(expr_list[: -len(static_gamma)] + static_gamma)
    loops = []
    for expressions in expression_variants:
        point_calculation = ccg.c_codegen(
            expressions,
            lhs_list,
            enable_fd_codegen=True,
            enable_simd=False,
            enable_fd_functions=False,
            include_braces=False,
        )
        loops.append(
            BHaH.simple_loop.simple_loop(
                loop_body=point_bindings + point_calculation + "\n" + point_output,
                loop_region="interior",
                enable_intrinsics=False,
                CoordSystem=CoordSystem,
                enable_rfm_precompute=enable_rfm_precompute,
                read_xxs=not enable_rfm_precompute,
                OMP_collapse=1,
            )
        )
    interior_loop = loops[0]
    if static_gamma:
        interior_loop = (
            f"  if (use_static_christoffels) {{\n{loops[1]}\n"
            f"  }} else {{\n{loops[0]}\n  }}\n"
        )

    # Step 8: Register the generated C exporter and its helper functions.
    includes = [
        "<errno.h>",
        "<float.h>",
        "<inttypes.h>",
        "<math.h>",
        "<stdint.h>",
        "<stdio.h>",
        "<stdlib.h>",
        "<string.h>",
        "<sys/stat.h>",
        "<unistd.h>",
        "BHaH_defines.h",
        "BHaH_function_prototypes.h",
    ]
    desc = """
Export final Cartesian-basis raytracing data for the selected storage mode.

For a single mode, this function writes one binary file per diagnostics output
to ``./raytracing_slices/<mode>/``. In ``all`` mode it writes one file in each
of the three method directories during the same grid traversal.

The established slice identifiers and point-record layout are retained for each method:
g4DD stores 13 doubles per point, g4DD_d0 stores 23, and GammaUDD stores 53.

The eight-digit filename index is the diagnostics output index. Each file is
written to a unique temporary sibling path and then installed at the final
path without overwriting an existing file. Each slice stores the physical
simulation time and one point record per full logical-grid point, including
ghost zones.

Each point record starts with Cartesian coordinates x, y, z and the 10 unique
covariant four-metric components. The selected method then appends either the
10 coordinate-time metric derivatives or the 40 four-Christoffel components.
The Cartesian metric expressions are evaluated directly from the transformed
symbolic recipes in geodesics.py. The exporter does not perform a second
runtime tensor basis transformation after importing those recipes.

The exporter evaluates Cartesian coordinates on the full logical grid and
evaluates the Cartesian metric only on interior logical-grid points.
It then fills pure outer ghost-zone tensor fields using the existing BHaH
2nd-order extrapolation ordering and copies inner-boundary ghost-zone tensor
fields from their mapped source records in bcstruct. Point records are
first assembled into an array using the
documented logical-grid ordering, then written to disk after the ghost-fill
phase completes. The slice header records the logical-grid
half-open interval [-NGHOSTS, Nxx + NGHOSTS) while preserving the
underlying zero-based storage order.

@param[in] commondata  Global simulation metadata used in output naming and headers
@param[in] griddata  Host-side per-grid runtime state to export
@param time_output_index  Diagnostics output index used in the emitted filename
"""
    cfunc_type = "void"
    name = "output_raytracing_data"
    params = (
        "const commondata_struct *restrict commondata, "
        "const griddata_struct *restrict griddata, "
        "const int time_output_index"
    )
    if enable_static_christoffels:
        params += ", const int use_static_christoffels"
        desc += "@param use_static_christoffels Whether to compute Christoffels with zero metric time derivatives.\n"

    prefunc = r"""
/**
 * Abort the program with a message.
 *
 * @param[in] message  Error message to print before aborting.
 */
static void raytracing_data_abort_with_message(const char *restrict message) {
  fprintf(stderr, "%s\n", message);
  exit(1);
} // END FUNCTION: raytracing_data_abort_with_message

static void raytracing_data_set_output_permissions(const int temporary_fd, const char *temporary_filename) {
  const mode_t current_umask = umask((mode_t)0);
  umask(current_umask);
  if (fchmod(temporary_fd, (mode_t)(0666 & ~current_umask)) != 0) {
    const int saved_errno = errno;
    const int close_result = close(temporary_fd);
    const int close_errno = close_result == 0 ? 0 : errno;
    const int cleanup_result = remove(temporary_filename);
    const int cleanup_errno = cleanup_result == 0 ? 0 : errno;
    if (close_result != 0 || cleanup_result != 0) {
      fprintf(stderr,
              "Error: output_raytracing_data could not adjust permissions on %s and cleanup was incomplete. fchmod errno=%d close result=%d close errno=%d cleanup result=%d cleanup errno=%d\n",
              temporary_filename,
              saved_errno,
              close_result,
              close_errno,
              cleanup_result,
              cleanup_errno);
      exit(1);
    } // END IF: cleanup after fchmod failure failed
    fprintf(stderr,
            "Error: output_raytracing_data could not adjust permissions on %s. errno=%d\n",
            temporary_filename,
            saved_errno);
    exit(1);
  } // END IF: temporary output permissions failed
} // END FUNCTION: set output slice permissions


/**
 * Cast a nonnegative integer to uint32_t, aborting on invalid input.
 *
 * @param value  Integer value to convert.
 * @param[in] label  Label for the error message.
 * @return Safely casted uint32_t value.
 */
static uint32_t raytracing_data_u32_from_nonnegative_int_or_abort(
    const int value,
    const char *restrict label
) {
  if (value < 0) {
    fprintf(stderr,
            "Error: output_raytracing_data received negative %s=%d.\n",
            label,
            value);
    exit(1);
  } // END IF: negative integers cannot be serialized
  if ((uint64_t)value > (uint64_t)UINT32_MAX) {
    fprintf(stderr,
            "Error: output_raytracing_data %s=%d does not fit in uint32_t.\n",
            label,
            value);
    exit(1);
  } // END IF: value exceeds uint64 range
  return (uint32_t)value;
} // END FUNCTION: raytracing_data_u32_from_nonnegative_int_or_abort

/**
 * Add two uint64_t values, aborting on overflow.
 *
 * @param a  First value.
 * @param b  Second value.
 * @param[in] label  Label for the error message.
 * @return The sum a + b.
 */
MAYBE_UNUSED static uint64_t raytracing_data_add_u64_or_abort(
    const uint64_t a,
    const uint64_t b,
    const char *restrict label
) {
  if (UINT64_MAX - a < b) {
    fprintf(stderr,
            "Error: output_raytracing_data uint64 overflow while computing %s.\n",
            label);
    exit(1);
  } // END IF: addition would overflow
  return a + b;
} // END FUNCTION: raytracing_data_add_u64_or_abort

/**
 * Multiply two uint64_t values, aborting on overflow.
 *
 * @param a  First value.
 * @param b  Second value.
 * @param[in] label  Label for the error message.
 * @return The product a * b.
 */
static uint64_t raytracing_data_mul_u64_or_abort(
    const uint64_t a,
    const uint64_t b,
    const char *restrict label
) {
  if (a != 0ULL && b > UINT64_MAX / a) {
    fprintf(stderr,
            "Error: output_raytracing_data uint64 overflow while computing %s.\n",
            label);
    exit(1);
  } // END IF: multiplication would overflow
  return a * b;
} // END FUNCTION: raytracing_data_mul_u64_or_abort

/**
 * Cast a uint64_t value to size_t, aborting on overflow.
 *
 * @param value  Integer value to convert.
 * @param[in] label  Label for the error message.
 * @return Safely casted size_t value.
 */
static size_t raytracing_data_size_t_from_u64_or_abort(
    const uint64_t value,
    const char *restrict label
) {
  if (value > (uint64_t)SIZE_MAX) {
    fprintf(stderr,
            "Error: output_raytracing_data %s=%" PRIu64 " does not fit in size_t.\n",
            label,
            value);
    exit(1);
  } // END IF: value exceeds size_t range
  return (size_t)value;
} // END FUNCTION: raytracing_data_size_t_from_u64_or_abort

/**
 * Write elements to a file, aborting on failure.
 *
 * @param[in,out] fp  File pointer.
 * @param[in] data  Data to write.
 * @param element_size  Size of each element.
 * @param count  Number of elements.
 * @param[in] label  Label for the error message.
 */
static void raytracing_data_write_or_abort(
    FILE *restrict fp,
    const void *restrict data,
    const size_t element_size,
    const size_t count,
    const char *restrict label
) {
  if (count != 0 && element_size > SIZE_MAX / count) {
    fprintf(stderr,
            "Error: output_raytracing_data size_t overflow before writing %s.\n",
            label);
    fclose(fp);
    exit(1);
  } // END IF: fwrite byte count would overflow
  if (fwrite(data, element_size, count, fp) != count) {
    fprintf(stderr,
            "Error: output_raytracing_data failed while writing %s.\n",
            label);
    fclose(fp);
    exit(1);
  } // END IF: fwrite failed
} // END FUNCTION: raytracing_data_write_or_abort

/**
 * Write a uint32_t value in little-endian byte order.
 *
 * @param[in,out] fp  File pointer.
 * @param value  Value to write.
 * @param[in] label  Label for the error message.
 */
static void raytracing_data_write_u32_or_abort(
    FILE *restrict fp,
    const uint32_t value,
    const char *restrict label
) {
  uint8_t buffer[4];
  buffer[0] = (uint8_t)(value & 0xffU);
  buffer[1] = (uint8_t)((value >> 8U) & 0xffU);
  buffer[2] = (uint8_t)((value >> 16U) & 0xffU);
  buffer[3] = (uint8_t)((value >> 24U) & 0xffU);
  raytracing_data_write_or_abort(fp, buffer, sizeof(uint8_t), 4, label);
} // END FUNCTION: raytracing_data_write_u32_or_abort

/**
 * Write a uint64_t value in little-endian byte order.
 *
 * @param[in,out] fp  File pointer.
 * @param value  Value to write.
 * @param[in] label  Label for the error message.
 */
static void raytracing_data_write_u64_or_abort(
    FILE *restrict fp,
    const uint64_t value,
    const char *restrict label
) {
  uint8_t buffer[8];
  buffer[0] = (uint8_t)(value & 0xffULL);
  buffer[1] = (uint8_t)((value >> 8U) & 0xffULL);
  buffer[2] = (uint8_t)((value >> 16U) & 0xffULL);
  buffer[3] = (uint8_t)((value >> 24U) & 0xffULL);
  buffer[4] = (uint8_t)((value >> 32U) & 0xffULL);
  buffer[5] = (uint8_t)((value >> 40U) & 0xffULL);
  buffer[6] = (uint8_t)((value >> 48U) & 0xffULL);
  buffer[7] = (uint8_t)((value >> 56U) & 0xffULL);
  raytracing_data_write_or_abort(fp, buffer, sizeof(uint8_t), 8, label);
} // END FUNCTION: raytracing_data_write_u64_or_abort

/**
 * Write an int64_t value in little-endian byte order.
 *
 * @param[in,out] fp  File pointer.
 * @param value  Value to write.
 * @param[in] label  Label for the error message.
 */
static void raytracing_data_write_i64_or_abort(
    FILE *restrict fp,
    const int64_t value,
    const char *restrict label
) {
  raytracing_data_write_u64_or_abort(fp, (uint64_t)value, label);
} // END FUNCTION: raytracing_data_write_i64_or_abort

/**
 * Write a binary64 value in little-endian byte order.
 *
 * @param[in,out] fp  File pointer.
 * @param value  Value to write.
 * @param[in] label  Label for the error message.
 */
static void raytracing_data_write_f64_or_abort(
    FILE *restrict fp,
    const double value,
    const char *restrict label
) {
  uint64_t bits = 0ULL;
  memcpy(&bits, &value, sizeof(bits));
  raytracing_data_write_u64_or_abort(fp, bits, label);
} // END FUNCTION: raytracing_data_write_f64_or_abort

/**
 * Write an array of binary64 values in little-endian byte order.
 *
 * @param[in,out] fp  File pointer.
 * @param[in] values  Contiguous binary64 point-record values.
 * @param count  Number of binary64 values to write.
 * @param[in] label  Label for the error message.
 */
static void raytracing_data_write_f64_array_or_abort(
    FILE *restrict fp,
    const double *restrict values,
    const size_t count,
    const char *restrict label
) {
  const uint16_t endianness_probe = 1U;
  if (((const uint8_t *restrict)&endianness_probe)[0] == 1U) {
    raytracing_data_write_or_abort(fp, values, sizeof(double), count, label);
    return;
  } // END IF: host memory matches little-endian layout

  for (size_t i = 0; i < count; i++) {
    raytracing_data_write_f64_or_abort(fp, values[i], label);
  } // END LOOP: for i over values
} // END FUNCTION: raytracing_data_write_f64_array_or_abort

/**
 * Validate the binary64 output assumptions before serialization.
 */
static void raytracing_data_validate_binary64_output_or_abort(void) {
#if FLT_RADIX != 2 || DBL_MANT_DIG != 53 || DBL_MAX_EXP != 1024 || DBL_MIN_EXP != -1021
  raytracing_data_abort_with_message(
      "Error: raytracing output requires C double to match IEEE-754 binary64 semantics.");
#endif
  if (sizeof(double) != 8)
    raytracing_data_abort_with_message(
        "Error: raytracing output requires 8-byte C double for binary64 serialization.");
  if (sizeof(REAL) > sizeof(double))
    raytracing_data_abort_with_message(
        "Error: raytracing output refuses to silently down-convert REAL values wider than binary64.");
} // END FUNCTION: raytracing_data_validate_binary64_output_or_abort

/**
 * Write a fixed-width string, null-padded to the requested size.
 *
 * @param[in,out] fp  File pointer.
 * @param[in] text  Text to write.
 * @param field_bytes  Exact field width in bytes.
 * @param[in] label  Label for the error message.
 */
static void raytracing_data_write_fixed_length_string_or_abort(
    FILE *restrict fp,
    const char *restrict text,
    const size_t field_bytes,
    const char *restrict label
) {
  char buffer[128];
  const size_t text_len = strlen(text);
  if (field_bytes > sizeof(buffer))
    raytracing_data_abort_with_message(
        "Error: raytracing header string field exceeds the internal serialization buffer.");
  if (field_bytes == 0 || text_len >= field_bytes) {
    fprintf(stderr,
            "Error: output_raytracing_data string field %s is too long for its fixed header field.\n",
            label);
    fclose(fp);
    exit(1);
  } // END IF: fixed-width string would be truncated
  memset(buffer, 0, sizeof(buffer));
  memcpy(buffer, text, text_len);
  raytracing_data_write_or_abort(fp, buffer, sizeof(char), field_bytes, label);
} // END FUNCTION: raytracing_data_write_fixed_length_string_or_abort

/**
 * Map logical-grid indices to the point-record order.
 *
 * @param i0  Signed logical x0 index in the stored grid.
 * @param i1  Signed logical x1 index in the stored grid.
 * @param i2  Signed logical x2 index in the stored grid.
 * @param payload_i0_start  Logical x0 start index of the stored grid.
 * @param payload_i1_start  Logical x1 start index of the stored grid.
 * @param payload_i2_start  Logical x2 start index of the stored grid.
 * @param payload_i0_count  Full logical-grid point count in the x0 direction.
 * @param payload_i1_count  Full logical-grid point count in the x1 direction.
 * @param payload_i2_count  Full logical-grid point count in the x2 direction.
 * @return The zero-based point-record index in i2-major, i0-fast order.
 */
static uint64_t raytracing_data_point_index_from_logical_indices(
    const int i0,
    const int i1,
    const int i2,
    const int64_t payload_i0_start,
    const int64_t payload_i1_start,
    const int64_t payload_i2_start,
    const uint64_t payload_i0_count,
    const uint64_t payload_i1_count,
    const uint64_t payload_i2_count
) {
  const int64_t j0_signed = (int64_t)i0 - payload_i0_start;
  const int64_t j1_signed = (int64_t)i1 - payload_i1_start;
  const int64_t j2_signed = (int64_t)i2 - payload_i2_start;
  if (j0_signed < 0 || j1_signed < 0 || j2_signed < 0) {
    raytracing_data_abort_with_message(
        "Error: output_raytracing_data logical indices fell below the stored grid.");
  } // END IF: lower logical index bound
  const uint64_t j0 = (uint64_t)j0_signed;
  const uint64_t j1 = (uint64_t)j1_signed;
  const uint64_t j2 = (uint64_t)j2_signed;
  if (j0 >= payload_i0_count || j1 >= payload_i1_count ||
      j2 >= payload_i2_count) {
    raytracing_data_abort_with_message(
        "Error: output_raytracing_data logical indices exceeded the stored grid.");
  } // END IF: upper logical index bound
  return j0 + payload_i0_count * (j1 + payload_i1_count * j2);
} // END FUNCTION: raytracing_data_point_index_from_logical_indices

"""

    prefunc += r"""
/**
 * Write one ray-tracing slice and install it without replacing existing data.
 *
 * @param[in] params Logical grid dimensions and coordinate parameters.
 * @param time_output_index Scheduled slice index.
 * @param simulation_time Coordinate time of the grid data.
 * @param[in] mode Name of the storage format directory.
 * @param[in] magic File identifier padded to sixteen bytes.
 * @param[in] label Human-readable file label.
 * @param[in] format Storage format name.
 * @param record_component_count Number of coordinate and tensor fields per point.
 * @param christoffel_component_count Number of Christoffels in a GammaUDD record.
 * @param[in] record_names Names of the coordinate and tensor fields.
 * @param[in] payload Cartesian coordinate and tensor records, including ghost zones.
 */
static void raytracing_data_write_slice(
    const params_struct *params, const int time_output_index, const double simulation_time,
    const char *mode, const char magic[16], const char *label, const char *format,
    const uint32_t record_component_count, const uint32_t christoffel_component_count,
    const char *const *record_names, const double *payload) {
  const uint32_t num_grids = 1U;
  const uint32_t metric_component_count = 10U;
  const uint32_t point_record_real_count = record_component_count;
  const uint32_t point_record_bytes = 8U * record_component_count;
  const uint32_t header_size =
      16U + 18U * 4U + 30U * 8U + 160U + 24U * record_component_count
      + 16U * metric_component_count
      + (christoffel_component_count ? 4U + 16U * christoffel_component_count : 0U);
  const uint32_t output_index =
      raytracing_data_u32_from_nonnegative_int_or_abort(
          time_output_index, "time_output_index");
  const uint32_t serialized_real_bytes = 8U;
  const uint32_t payload_includes_ghost_zones = 1U;
  const uint32_t file_is_little_endian = 1U;
  const uint32_t time_variable_is_f64 = 1U;
  const uint32_t reserved_u32 = 0U;
  const uint32_t Nxx0 =
      raytracing_data_u32_from_nonnegative_int_or_abort(params->Nxx0, "Nxx0");
  const uint32_t Nxx1 =
      raytracing_data_u32_from_nonnegative_int_or_abort(params->Nxx1, "Nxx1");
  const uint32_t Nxx2 =
      raytracing_data_u32_from_nonnegative_int_or_abort(params->Nxx2, "Nxx2");
  const uint32_t Nxx_plus_2NGHOSTS0_u32 =
      raytracing_data_u32_from_nonnegative_int_or_abort(
          params->Nxx_plus_2NGHOSTS0, "Nxx_plus_2NGHOSTS0");
  const uint32_t Nxx_plus_2NGHOSTS1_u32 =
      raytracing_data_u32_from_nonnegative_int_or_abort(
          params->Nxx_plus_2NGHOSTS1, "Nxx_plus_2NGHOSTS1");
  const uint32_t Nxx_plus_2NGHOSTS2_u32 =
      raytracing_data_u32_from_nonnegative_int_or_abort(
          params->Nxx_plus_2NGHOSTS2, "Nxx_plus_2NGHOSTS2");
  const uint64_t point_record_count = raytracing_data_mul_u64_or_abort(
      raytracing_data_mul_u64_or_abort(
          (uint64_t)Nxx_plus_2NGHOSTS0_u32,
          (uint64_t)Nxx_plus_2NGHOSTS1_u32,
          "Nxx_plus_2NGHOSTS0*Nxx_plus_2NGHOSTS1"),
      (uint64_t)Nxx_plus_2NGHOSTS2_u32,
      "full logical-grid point count");
  const uint64_t point_records_bytes = raytracing_data_mul_u64_or_abort(
      point_record_count,
      (uint64_t)point_record_bytes,
      "point-record byte count");
  const uint64_t payload_value_count_u64 = raytracing_data_mul_u64_or_abort(
      point_record_count,
      (uint64_t)point_record_real_count,
      "number of stored doubles");
  const uint64_t simulation_time_offset = (uint64_t)header_size;
  const uint64_t point_records_offset = raytracing_data_add_u64_or_abort(
      simulation_time_offset, 8ULL, "point-record file offset");
  const uint64_t total_file_bytes = raytracing_data_add_u64_or_abort(
      point_records_offset, point_records_bytes, "total file bytes");
  const size_t payload_value_count =
      raytracing_data_size_t_from_u64_or_abort(
          payload_value_count_u64, "number of stored doubles");
  const int64_t payload_i0_start = -(int64_t)NGHOSTS;
  const int64_t payload_i1_start = -(int64_t)NGHOSTS;
  const int64_t payload_i2_start = -(int64_t)NGHOSTS;
  const int64_t payload_i0_end = (int64_t)Nxx0 + (int64_t)NGHOSTS;
  const int64_t payload_i1_end = (int64_t)Nxx1 + (int64_t)NGHOSTS;
  const int64_t payload_i2_end = (int64_t)Nxx2 + (int64_t)NGHOSTS;
  const double dxx[3] = {
      (double)params->dxx0,
      (double)params->dxx1,
      (double)params->dxx2,
  };
  const double invdxx[3] = {
      (double)params->invdxx0,
      (double)params->invdxx1,
      (double)params->invdxx2,
  };
  const double xxmin[3] = {
      (double)params->xxmin0,
      (double)params->xxmin1,
      (double)params->xxmin2,
  };
  const double xxmax[3] = {
      (double)params->xxmax0,
      (double)params->xxmax1,
      (double)params->xxmax2,
  };
  const double cart_origin[3] = {
      (double)params->Cart_originx,
      (double)params->Cart_originy,
      (double)params->Cart_originz,
  };
  char final_filename[256];
  char temporary_filename[256];
  if (mkdir("raytracing_slices", (mode_t)0777) != 0 && errno != EEXIST)
    raytracing_data_abort_with_message(
        "Error: output_raytracing_data could not create raytracing_slices.");
  char mode_directory[64];
  snprintf(mode_directory, sizeof(mode_directory), "raytracing_slices/%s", mode);
  if (mkdir(mode_directory, (mode_t)0777) != 0 &&
      errno != EEXIST)
    raytracing_data_abort_with_message(
        "Error: output_raytracing_data could not create the method directory.");
  snprintf(final_filename, sizeof(final_filename),
           "%s/raytracing_data_t%08d.bin",
           mode_directory, time_output_index);
  snprintf(
      temporary_filename,
      sizeof(temporary_filename),
      "%s/raytracing_data_t%08d.bin.tmp.XXXXXX",
      mode_directory, time_output_index);

  const int temporary_fd = mkstemp(temporary_filename);
  if (temporary_fd == -1) {
    fprintf(stderr,
            "Error: output_raytracing_data could not create temporary file %s. errno=%d\n",
            temporary_filename,
            errno);
    exit(1);
  } // END IF: temporary output file unavailable

  raytracing_data_set_output_permissions(temporary_fd, temporary_filename);

  FILE *restrict fp = fdopen(temporary_fd, "wb");
  if (fp == NULL) {
    const int saved_errno = errno;
    const int close_result = close(temporary_fd);
    const int close_errno = close_result == 0 ? 0 : errno;
    const int cleanup_result = remove(temporary_filename);
    const int cleanup_errno = cleanup_result == 0 ? 0 : errno;
    if (close_result != 0 || cleanup_result != 0) {
      fprintf(stderr,
              "Error: output_raytracing_data could not open %s for writing and cleanup was incomplete. fdopen errno=%d close result=%d close errno=%d cleanup result=%d cleanup errno=%d\n",
              temporary_filename,
              saved_errno,
              close_result,
              close_errno,
              cleanup_result,
              cleanup_errno);
      exit(1);
    } // END IF: cleanup after fdopen failure failed
    fprintf(stderr,
            "Error: output_raytracing_data could not open %s for writing. errno=%d\n",
            temporary_filename,
            saved_errno);
    exit(1);
  } // END IF: fdopen failed

  // Step 1: Write the fixed-size file header in documented little-endian field order.
  raytracing_data_write_or_abort(fp, magic, sizeof(char), 16, "magic");
  raytracing_data_write_u32_or_abort(fp, header_size, "header_size");
  raytracing_data_write_u32_or_abort(fp, output_index, "output_index");
  raytracing_data_write_u32_or_abort(fp, num_grids, "num_grids");
  raytracing_data_write_u32_or_abort(fp, serialized_real_bytes, "serialized_real_bytes");
  raytracing_data_write_u32_or_abort(fp, record_component_count, "record_component_count");
  raytracing_data_write_u32_or_abort(fp, metric_component_count, "metric_component_count");
  if (christoffel_component_count != 0)
    raytracing_data_write_u32_or_abort(fp, christoffel_component_count, "christoffel_component_count");
  raytracing_data_write_u32_or_abort(fp, point_record_real_count, "point_record_real_count");
  raytracing_data_write_u32_or_abort(fp, point_record_bytes, "point_record_bytes");
  raytracing_data_write_u32_or_abort(
      fp, payload_includes_ghost_zones, "payload_includes_ghost_zones");
  raytracing_data_write_u32_or_abort(
      fp, file_is_little_endian, "file_is_little_endian");
  raytracing_data_write_u32_or_abort(
      fp, time_variable_is_f64, "time_variable_is_f64");
  raytracing_data_write_u32_or_abort(fp, reserved_u32, "reserved_u32");
  raytracing_data_write_u32_or_abort(fp, Nxx0, "Nxx0");
  raytracing_data_write_u32_or_abort(fp, Nxx1, "Nxx1");
  raytracing_data_write_u32_or_abort(fp, Nxx2, "Nxx2");
  raytracing_data_write_u32_or_abort(fp, Nxx_plus_2NGHOSTS0_u32, "Nxx_plus_2NGHOSTS0");
  raytracing_data_write_u32_or_abort(fp, Nxx_plus_2NGHOSTS1_u32, "Nxx_plus_2NGHOSTS1");
  raytracing_data_write_u32_or_abort(fp, Nxx_plus_2NGHOSTS2_u32, "Nxx_plus_2NGHOSTS2");
  raytracing_data_write_u64_or_abort(fp, point_record_count, "point_record_count");
  raytracing_data_write_u64_or_abort(fp, simulation_time_offset, "simulation_time_offset");
  raytracing_data_write_u64_or_abort(fp, point_records_offset, "point_records_offset");
  raytracing_data_write_u64_or_abort(fp, point_records_bytes, "point_records_bytes");
  raytracing_data_write_u64_or_abort(fp, total_file_bytes, "total_file_bytes");
  raytracing_data_write_u64_or_abort(fp, (uint64_t)NGHOSTS, "NGHOSTS");
  raytracing_data_write_u64_or_abort(
      fp, (uint64_t)Nxx_plus_2NGHOSTS0_u32, "payload_i0_count");
  raytracing_data_write_u64_or_abort(
      fp, (uint64_t)Nxx_plus_2NGHOSTS1_u32, "payload_i1_count");
  raytracing_data_write_u64_or_abort(
      fp, (uint64_t)Nxx_plus_2NGHOSTS2_u32, "payload_i2_count");
  raytracing_data_write_i64_or_abort(fp, payload_i0_start, "payload_i0_start");
  raytracing_data_write_i64_or_abort(fp, payload_i1_start, "payload_i1_start");
  raytracing_data_write_i64_or_abort(fp, payload_i2_start, "payload_i2_start");
  raytracing_data_write_i64_or_abort(fp, payload_i0_end, "payload_i0_end");
  raytracing_data_write_i64_or_abort(fp, payload_i1_end, "payload_i1_end");
  raytracing_data_write_i64_or_abort(fp, payload_i2_end, "payload_i2_end");

  for (int i = 0; i < 3; i++)
    raytracing_data_write_f64_or_abort(fp, dxx[i], "dxx");
  for (int i = 0; i < 3; i++)
    raytracing_data_write_f64_or_abort(fp, invdxx[i], "invdxx");
  for (int i = 0; i < 3; i++)
    raytracing_data_write_f64_or_abort(fp, xxmin[i], "xxmin");
  for (int i = 0; i < 3; i++)
    raytracing_data_write_f64_or_abort(fp, xxmax[i], "xxmax");
  for (int i = 0; i < 3; i++)
    raytracing_data_write_f64_or_abort(fp, cart_origin[i], "cart_origin");


  raytracing_data_write_fixed_length_string_or_abort(fp, label, 32, "header_label");
  raytracing_data_write_fixed_length_string_or_abort(fp, format, 32, "format_name");
  raytracing_data_write_fixed_length_string_or_abort(fp, "Cartesian", 16, "target_basis");
  raytracing_data_write_fixed_length_string_or_abort(fp, "@COORD_SYSTEM@", 32, "source_coord_system");
  raytracing_data_write_fixed_length_string_or_abort(fp, "i2maj_i0fast", 16, "loop_order");
  raytracing_data_write_fixed_length_string_or_abort(fp, "@CF_CONVENTION@", 32, "cf_convention");
  for (uint32_t i = 0; i < record_component_count; ++i)
    raytracing_data_write_fixed_length_string_or_abort(fp, record_names[i], 24, "record_component_names");
  for (uint32_t i = 0; i < metric_component_count; ++i)
    raytracing_data_write_fixed_length_string_or_abort(fp, record_names[3 + i], 16, "metric_component_names");
  for (uint32_t i = 0; i < christoffel_component_count; ++i)
    raytracing_data_write_fixed_length_string_or_abort(
        fp, record_names[3 + metric_component_count + i], 16, "christoffel_component_names");
  raytracing_data_write_f64_or_abort(fp, simulation_time, "simulation_time");
  raytracing_data_write_f64_array_or_abort(fp, payload, payload_value_count, "point-record payload");
  if (fflush(fp) != 0) {
    const int saved_errno = errno;
    fclose(fp);
    remove(temporary_filename);
    fprintf(stderr,
            "Error: output_raytracing_data failed while flushing %s. errno=%d\n",
            temporary_filename,
            saved_errno);
    exit(1);
  } // END IF: fflush failed
  if (fclose(fp) != 0) {
    const int saved_errno = errno;
    remove(temporary_filename);
    fprintf(stderr,
            "Error: output_raytracing_data failed while closing %s. errno=%d\n",
            temporary_filename,
            saved_errno);
    exit(1);
  } // END IF: fclose failed
  if (link(temporary_filename, final_filename) != 0) {
    const int saved_errno = errno;
    if (remove(temporary_filename) != 0) {
      fprintf(stderr,
              "Error: output_raytracing_data could not install %s at %s and could not remove %s. link errno=%d cleanup errno=%d\n",
              temporary_filename,
              final_filename,
              temporary_filename,
              saved_errno,
              errno);
      exit(1);
    } // END IF: cleanup failed after installation failure
    if (saved_errno == EEXIST)
      return;
    fprintf(stderr,
            "Error: output_raytracing_data could not install %s at %s. errno=%d\n",
            temporary_filename,
            final_filename,
            saved_errno);
    exit(1);
  } // END IF: final output file unavailable
  if (remove(temporary_filename) != 0) {
    fprintf(stderr,
            "Error: output_raytracing_data installed %s but could not remove %s. errno=%d\n",
            final_filename,
            temporary_filename,
            errno);
    exit(1);
  } // END IF: temporary output file unavailable
} // END FUNCTION: write one ray-tracing slice
""".replace("@COORD_SYSTEM@", CoordSystem).replace("@CF_CONVENTION@", cf_convention)

    body = r"""
  if (commondata->NUMGRIDS != 1)
    raytracing_data_abort_with_message(
    "Error: output_raytracing_data currently requires commondata->NUMGRIDS == 1.");
  if (time_output_index < 0)
    raytracing_data_abort_with_message(
    "Error: output_raytracing_data received a negative output index.");

  raytracing_data_validate_binary64_output_or_abort();

  const params_struct *restrict params = &griddata[0].params;
  const bc_struct *restrict bcstruct = &griddata[0].bcstruct;
  const rfm_struct *restrict rfmstruct = griddata[0].rfmstruct;
  const REAL *restrict y_n_gfs = griddata[0].gridfuncs.y_n_gfs;
  REAL *restrict xx[3] = {
      griddata[0].xx[0],
      griddata[0].xx[1],
      griddata[0].xx[2],
  };
  const uint32_t Nxx0 =
      raytracing_data_u32_from_nonnegative_int_or_abort(params->Nxx0, "Nxx0");
  const uint32_t Nxx1 =
      raytracing_data_u32_from_nonnegative_int_or_abort(params->Nxx1, "Nxx1");
  const uint32_t Nxx2 =
      raytracing_data_u32_from_nonnegative_int_or_abort(params->Nxx2, "Nxx2");
  const uint32_t Nxx_plus_2NGHOSTS0_u32 =
      raytracing_data_u32_from_nonnegative_int_or_abort(
      params->Nxx_plus_2NGHOSTS0, "Nxx_plus_2NGHOSTS0");
  const uint32_t Nxx_plus_2NGHOSTS1_u32 =
      raytracing_data_u32_from_nonnegative_int_or_abort(
      params->Nxx_plus_2NGHOSTS1, "Nxx_plus_2NGHOSTS1");
  const uint32_t Nxx_plus_2NGHOSTS2_u32 =
      raytracing_data_u32_from_nonnegative_int_or_abort(
      params->Nxx_plus_2NGHOSTS2, "Nxx_plus_2NGHOSTS2");
  const uint64_t point_record_count = raytracing_data_mul_u64_or_abort(
      raytracing_data_mul_u64_or_abort(
      (uint64_t)Nxx_plus_2NGHOSTS0_u32,
      (uint64_t)Nxx_plus_2NGHOSTS1_u32,
      "Nxx_plus_2NGHOSTS0*Nxx_plus_2NGHOSTS1"),
      (uint64_t)Nxx_plus_2NGHOSTS2_u32,
      "full logical-grid point count");
  const int64_t payload_i0_start = -(int64_t)NGHOSTS;
  const int64_t payload_i1_start = -(int64_t)NGHOSTS;
  const int64_t payload_i2_start = -(int64_t)NGHOSTS;
  const int64_t payload_i0_end = (int64_t)Nxx0 + (int64_t)NGHOSTS;
  const int64_t payload_i1_end = (int64_t)Nxx1 + (int64_t)NGHOSTS;
  const int64_t payload_i2_end = (int64_t)Nxx2 + (int64_t)NGHOSTS;
  SET_NXX_PLUS_2NGHOSTS_VARS(0);
"""
    for mode_name in selected_modes:
        record_count = 3 + len(metric_names) + len(modes[mode_name][3])
        body += rf"""
  const uint32_t point_record_real_count_{mode_name} = {record_count}U;
  const uint64_t point_records_bytes_{mode_name} = raytracing_data_mul_u64_or_abort(
      point_record_count, 8ULL * point_record_real_count_{mode_name}, "point-record byte count");
  double *restrict payload_{mode_name};
  BHAH_MALLOC(payload_{mode_name}, raytracing_data_size_t_from_u64_or_abort(
      point_records_bytes_{mode_name}, "point-record byte count"));
  if (payload_{mode_name} == NULL)
    raytracing_data_abort_with_message(
        "Error: output_raytracing_data could not allocate a payload buffer.");
"""
    if raytracing_data_mode != "g4DD":
        body += r"""
  REAL *restrict auxevol_gfs = griddata[0].gridfuncs.auxevol_gfs;
  const uint64_t Nxx_plus_2NGHOSTS_tot = raytracing_data_mul_u64_or_abort(
      raytracing_data_mul_u64_or_abort(
      (uint64_t)params->Nxx_plus_2NGHOSTS0,
      (uint64_t)params->Nxx_plus_2NGHOSTS1,
      "Nxx_plus_2NGHOSTS_tot"),
      (uint64_t)params->Nxx_plus_2NGHOSTS2,
      "Nxx_plus_2NGHOSTS_tot");
  const uint64_t rhs_gfs_bytes_u64 = raytracing_data_mul_u64_or_abort(
      raytracing_data_mul_u64_or_abort(
      (uint64_t)NUM_EVOL_GFS, Nxx_plus_2NGHOSTS_tot, "rhs_gfs value count"),
      (uint64_t)sizeof(REAL), "rhs_gfs byte count");
  const size_t rhs_gfs_bytes = raytracing_data_size_t_from_u64_or_abort(
      rhs_gfs_bytes_u64, "rhs_gfs byte count");
  REAL *restrict rhs_gfs;
  BHAH_MALLOC(rhs_gfs, rhs_gfs_bytes);
  if (rhs_gfs == NULL)
    raytracing_data_abort_with_message(
    "Error: output_raytracing_data could not allocate rhs_gfs.");
  Ricci_eval(params, rfmstruct, y_n_gfs, auxevol_gfs);
  rhs_eval(commondata, params, rfmstruct, auxevol_gfs, y_n_gfs, rhs_gfs);


"""
    body += r"""
  for (int i2 = 0; i2 < Nxx_plus_2NGHOSTS2; i2++) {
    for (int i1 = 0; i1 < Nxx_plus_2NGHOSTS1; i1++) {
      for (int i0 = 0; i0 < Nxx_plus_2NGHOSTS0; i0++) {
    const uint64_t point_index = raytracing_data_point_index_from_logical_indices(
        i0 - NGHOSTS, i1 - NGHOSTS, i2 - NGHOSTS, payload_i0_start,
        payload_i1_start, payload_i2_start,
        (uint64_t)Nxx_plus_2NGHOSTS0_u32,
        (uint64_t)Nxx_plus_2NGHOSTS1_u32,
        (uint64_t)Nxx_plus_2NGHOSTS2_u32);
    const REAL xOrig[3] = {xx[0][i0], xx[1][i1], xx[2][i2]};
    REAL xCart[3];
    xx_to_Cart(params, xOrig, xCart);
"""
    for mode_name in selected_modes:
        body += rf"""
    const uint64_t base_index_{mode_name} =
        point_index * (uint64_t)point_record_real_count_{mode_name};
    payload_{mode_name}[base_index_{mode_name} + 0] = (double)xCart[0];
    payload_{mode_name}[base_index_{mode_name} + 1] = (double)xCart[1];
    payload_{mode_name}[base_index_{mode_name} + 2] = (double)xCart[2];
"""
    body += r"""
      } // END LOOP: for i0 over coordinate
    } // END LOOP: for i1 over coordinate
  } // END LOOP: for i2 over coordinate

"""
    body += interior_loop
    body += r"""
  const bc_info_struct *restrict bc_info = &bcstruct->bc_info;
  for (int which_gz = 0; which_gz < NGHOSTS; which_gz++) {
    for (int dirn = 0; dirn < 3; dirn++) {
      const int num_pure_outer_boundary_points =
      bc_info->num_pure_outer_boundary_points[which_gz][dirn];
      if (num_pure_outer_boundary_points <= 0)
    continue;
      const size_t gz_idx = (size_t)dirn + 3U * (size_t)which_gz;
      const outerpt_bc_struct *restrict pure_outer_bc_array =
      bcstruct->pure_outer_bc_array[gz_idx];
#pragma omp parallel for schedule(static)
      for (int idx2d = 0; idx2d < num_pure_outer_boundary_points; idx2d++) {
    const short i0 = pure_outer_bc_array[idx2d].i0;
    const short i1 = pure_outer_bc_array[idx2d].i1;
    const short i2 = pure_outer_bc_array[idx2d].i2;
    const short face_x0 = pure_outer_bc_array[idx2d].FACEX0;
    const short face_x1 = pure_outer_bc_array[idx2d].FACEX1;
    const short face_x2 = pure_outer_bc_array[idx2d].FACEX2;
    const int idx_offset0 = IDX3(i0, i1, i2);
    const int idx_offset1 = IDX3(i0 + face_x0, i1 + face_x1, i2 + face_x2);
    const int idx_offset2 = IDX3(i0 + 2 * face_x0, i1 + 2 * face_x1, i2 + 2 * face_x2);
    const int idx_offset3 = IDX3(i0 + 3 * face_x0, i1 + 3 * face_x1, i2 + 3 * face_x2);
"""
    for mode_name in selected_modes:
        body += rf"""
    const size_t base_offset0_{mode_name} =
        (size_t)idx_offset0 * (size_t)point_record_real_count_{mode_name};
    const size_t base_offset1_{mode_name} =
        (size_t)idx_offset1 * (size_t)point_record_real_count_{mode_name};
    const size_t base_offset2_{mode_name} =
        (size_t)idx_offset2 * (size_t)point_record_real_count_{mode_name};
    const size_t base_offset3_{mode_name} =
        (size_t)idx_offset3 * (size_t)point_record_real_count_{mode_name};
    for (size_t comp = 3; comp < (size_t)point_record_real_count_{mode_name}; comp++) {{
      payload_{mode_name}[base_offset0_{mode_name} + comp] =
          3.0 * payload_{mode_name}[base_offset1_{mode_name} + comp]
          - 3.0 * payload_{mode_name}[base_offset2_{mode_name} + comp]
          + payload_{mode_name}[base_offset3_{mode_name} + comp];
    }} // END LOOP: for comp over {mode_name} tensor
"""
    body += r"""
      } // END LOOP: for idx2d over outer
    } // END LOOP: for dirn over outer
  } // END LOOP: for which_gz over ghost

#pragma omp parallel for schedule(static)
  for (int pt = 0; pt < bc_info->num_inner_boundary_points; pt++) {
    const innerpt_bc_struct *restrict bc = &bcstruct->inner_bc_array[pt];
"""
    for mode_name in selected_modes:
        body += rf"""
    const size_t dst_base_offset_{mode_name} =
    (size_t)bc->dstpt * (size_t)point_record_real_count_{mode_name};
    const size_t src_base_offset_{mode_name} =
    (size_t)bc->srcpt * (size_t)point_record_real_count_{mode_name};
    for (size_t comp = 3; comp < (size_t)point_record_real_count_{mode_name}; comp++) {{
      payload_{mode_name}[dst_base_offset_{mode_name} + comp] =
      payload_{mode_name}[src_base_offset_{mode_name} + comp];
    }} // END LOOP: for comp over {mode_name} inner-boundary
"""
    body += r"""
  } // END LOOP: for pt over inner

"""
    for mode_name in selected_modes:
        magic, label, format_name, secondary_names = modes[mode_name]
        record_names = ("x", "y", "z") + metric_names + secondary_names
        fields = ", ".join(f'"{field}"' for field in record_names)
        christoffel_count = len(secondary_names) if mode_name == "GammaUDD" else 0
        body += rf"""
  static const char magic_{mode_name}[16] = "{magic}";
  static const char *const record_names_{mode_name}[] = {{{fields}}};
  raytracing_data_write_slice(params, time_output_index, (double)commondata->time,
      "{mode_name}", magic_{mode_name}, "{label}", "{format_name}",
      point_record_real_count_{mode_name}, {christoffel_count}U, record_names_{mode_name}, payload_{mode_name});
  BHAH_FREE(payload_{mode_name});
"""
    if raytracing_data_mode != "g4DD":
        body += "  BHAH_FREE(rhs_gfs);\n"

    cfc.register_CFunction(
        subdirectory="diagnostics",
        includes=includes,
        prefunc=prefunc,
        desc=desc,
        cfunc_type=cfunc_type,
        name=name,
        params=params,
        include_CodeParameters_h=False,
        body=body,
    )
    return pcg.NRPyEnv()
