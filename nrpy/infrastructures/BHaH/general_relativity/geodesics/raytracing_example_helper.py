"""
Configure BHaH raytracing output and numerical photon integration.

This module stores example defaults, adds command-line options, validates the
selected grid and output times, and writes the files used to combine raytracing
time slices.

Author: Dalton J. Moone
"""

import argparse
import json
import math
import os
import shlex
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Mapping, Optional, Sequence, Tuple, Union

import nrpy.params as par
import nrpy.reference_metric as refmetric
from nrpy.helpers.generic import copy_files

NameValue = Union[str, int, float]
RAYTRACING_MODES = ("g4DD", "g4DD_d0", "GammaUDD")
SLICE_PATTERN = "raytracing_data_t????????.bin"


@dataclass(frozen=True)
class RaytracingDefaults:
    """Default evolution and raytracing values for one example."""

    normal_coord_system: str
    raytracing_coord_system: str
    supported_coord_systems: Tuple[str, ...]
    normal_t_final: float
    normal_output_every: float
    raytracing_t_final: float
    raytracing_output_every: float
    normal_grid_physical_size: float
    raytracing_domains: Mapping[str, Tuple[float, ...]]
    raytracing_nxx: Mapping[str, Tuple[int, int, int]]


@dataclass(frozen=True)
class RaytracingOptions:
    """Validated values used for coordinate selection and diagnostics output."""

    enabled: bool
    data_mode: str
    static_christoffels: bool
    coord_system: str
    t_final: float
    output_every: float
    grid_physical_size: float
    nxx: Optional[Tuple[int, int, int]]
    domain: Optional[Tuple[float, ...]]
    example_name: str = ""
    initial_sep: float = 0.5
    initial_p_r: float = 0.0
    bh_positions: Tuple[float, float] = (0.5, -0.5)
    bh_masses: Tuple[float, float] = (0.5, 0.5)
    formulation: str = "BSSN"


EXAMPLE_DEFAULTS = {
    "blackhole_spectroscopy": RaytracingDefaults(
        normal_coord_system="SinhCylindrical",
        raytracing_coord_system="SinhCylindrical",
        supported_coord_systems=("SinhCylindrical", "SinhCylindricalv2n2"),
        normal_t_final=450.0,
        normal_output_every=0.5,
        raytracing_t_final=450.0,
        raytracing_output_every=0.5,
        normal_grid_physical_size=300.0,
        raytracing_domains={
            "SinhCylindrical": (300.0, 0.2, 0.2),
            "SinhCylindricalv2n2": (30.0, 0.075, 0.05, 1.0, 4.0),
        },
        raytracing_nxx={
            "SinhCylindrical": (400, 2, 1200),
            "SinhCylindricalv2n2": (162, 2, 256),
        },
    ),
    "two_blackholes_collide": RaytracingDefaults(
        normal_coord_system="Spherical",
        raytracing_coord_system="Spherical",
        supported_coord_systems=("Spherical", "SinhCylindricalv2n2"),
        normal_t_final=7.5,
        normal_output_every=0.25,
        raytracing_t_final=7.5,
        raytracing_output_every=0.25,
        normal_grid_physical_size=7.5,
        raytracing_domains={
            "Spherical": (7.5,),
            "SinhCylindricalv2n2": (30.0, 0.075, 0.05, 1.0, 4.0),
        },
        raytracing_nxx={
            "Spherical": (72, 12, 2),
            "SinhCylindricalv2n2": (162, 2, 256),
        },
    ),
}


def _defaults_for(example_name: str) -> RaytracingDefaults:
    """
    Select raytracing defaults for a supported example.

    :param example_name: Example module name without the ``.py`` suffix.
    :return: Defaults for the example.
    :raises ValueError: If the example has no raytracing setup.
    """
    if example_name not in EXAMPLE_DEFAULTS:
        raise ValueError(f"Unsupported raytracing example: {example_name}.")
    return EXAMPLE_DEFAULTS[example_name]


def add_photon_cli(parser: argparse.ArgumentParser, require_fov: bool) -> None:
    """
    Add observer, event-plane, and RKF45 options shared by photon examples.

    :param parser: Photon generator argument parser.
    :param require_fov: Whether the observer field of view must be supplied.
    """
    parser.add_argument(
        "--observer-position",
        nargs=3,
        type=float,
        required=True,
        metavar=("X", "Y", "Z"),
        help="Observer coordinate position.",
    )
    parser.add_argument(
        "--observer-look-forward",
        nargs=3,
        type=float,
        required=True,
        metavar=("X", "Y", "Z"),
        help="Observer look-forward direction seed.",
    )
    parser.add_argument(
        "--observer-up",
        nargs=3,
        type=float,
        required=True,
        metavar=("UX", "UY", "UZ"),
        help="Observer up/roll direction seed.",
    )
    for coordinate in ("a", "b"):
        parser.add_argument(
            f"--{coordinate}-range",
            nargs=2,
            type=float,
            metavar=("MIN", "MAX"),
            help=(
                f"Normalized image-plane {coordinate} range; omitted range defaults to [0, 1]. "
                "Supplying either range requires one tile; a is horizontal and b is upward."
            ),
        )
    parser.add_argument(
        "--observer-fov",
        nargs=2,
        type=float,
        required=require_fov,
        default=None if require_fov else [1.0, 1.0],
        metavar=("ALPHA_W", "ALPHA_H"),
        help="Observer width and height fields of view, in radians.",
    )
    parser.add_argument(
        "--escape-radius",
        type=float,
        required=True,
        metavar="R",
        help="Coordinate-radius termination threshold.",
    )
    parser.add_argument(
        "--terminal-plane-center",
        nargs=3,
        type=float,
        metavar=("X", "Y", "Z"),
        help="Terminal-plane center; requires all terminal-plane options.",
    )
    parser.add_argument(
        "--terminal-plane-normal",
        nargs=3,
        type=float,
        metavar=("NX", "NY", "NZ"),
        help="Terminal-plane normal; requires all terminal-plane options.",
    )
    parser.add_argument(
        "--terminal-plane-up",
        nargs=3,
        type=float,
        metavar=("UX", "UY", "UZ"),
        help="Terminal-plane up direction; requires all terminal-plane options.",
    )
    parser.add_argument(
        "--terminal-plane-radius",
        nargs=2,
        type=float,
        metavar=("MIN_RADIUS", "MAX_RADIUS"),
        help="Terminal-plane accepted coordinate-radius range.",
    )
    parser.add_argument(
        "--non-terminal-plane-center",
        nargs=3,
        type=float,
        metavar=("X", "Y", "Z"),
        help="Nonterminal-plane center; requires all nonterminal-plane options.",
    )
    parser.add_argument(
        "--non-terminal-plane-normal",
        nargs=3,
        type=float,
        metavar=("NX", "NY", "NZ"),
        help="Nonterminal-plane normal; requires all nonterminal-plane options.",
    )
    parser.add_argument(
        "--non-terminal-plane-up",
        nargs=3,
        type=float,
        metavar=("UX", "UY", "UZ"),
        help="Nonterminal-plane up direction; requires all nonterminal-plane options.",
    )
    parser.add_argument(
        "--plane-crossing-residual-tolerance",
        type=float,
        default=1.0e-12,
        metavar="DISTANCE",
        help="Maximum absolute signed plane distance after Brent refinement; default: 1e-12.",
    )
    parser.add_argument(
        "--plane-crossing-parameter-tolerance",
        type=float,
        default=1.0e-12,
        metavar="WIDTH",
        help="Maximum integration-parameter bracket width after Brent refinement; default: 1e-12.",
    )
    parser.add_argument(
        "--initial-step",
        type=float,
        metavar="H",
        help="Initial RKF45 step magnitude; sign follows selected EOM.",
    )
    parser.add_argument(
        "--rkf45-tolerances",
        nargs=2,
        type=float,
        metavar=("ABSOLUTE", "RELATIVE"),
        help="RKF45 absolute and relative error tolerances.",
    )
    parser.add_argument(
        "--rkf45-step-range",
        nargs=2,
        type=float,
        metavar=("H_MIN", "H_MAX"),
        help="RKF45 minimum and maximum step magnitudes.",
    )
    parser.add_argument(
        "--rkf45-max-consecutive-min-steps",
        type=int,
        metavar="N",
        help=(
            "Maximum consecutive RKF45 attempts at the minimum step magnitude, "
            "including accepted and rejected attempts; default: 100; 0 disables."
        ),
    )
    parser.add_argument(
        "--rkf45-max-retries",
        type=int,
        metavar="N",
        help="Maximum RKF45 rejected-step retries; default: current value.",
    )
    parser.add_argument(
        "--evolution-measure-max",
        type=float,
        metavar="VALUE",
        help="Upper limit on the common normal-observer log-energy measure ln(abs(alpha*p^0)).",
    )


def validate_photon_plane_cli(args: argparse.Namespace) -> None:
    """
    Check complete plane geometry and positive Brent tolerances.

    :param args: Parsed photon generator arguments.
    :raises ValueError: If a plane is incomplete or a tolerance is invalid.
    """
    for option, tolerance in (
        ("--plane-crossing-residual-tolerance", args.plane_crossing_residual_tolerance),
        (
            "--plane-crossing-parameter-tolerance",
            args.plane_crossing_parameter_tolerance,
        ),
    ):
        if not math.isfinite(tolerance) or tolerance <= 0.0:
            raise ValueError(f"{option} must be finite and positive.")
    for plane, values in (
        (
            "Terminal",
            (
                args.terminal_plane_center,
                args.terminal_plane_normal,
                args.terminal_plane_up,
                args.terminal_plane_radius,
            ),
        ),
        (
            "Nonterminal",
            (
                args.non_terminal_plane_center,
                args.non_terminal_plane_normal,
                args.non_terminal_plane_up,
            ),
        ),
    ):
        present = [value is not None for value in values]
        if any(present) and not all(present):
            raise ValueError(
                f"{plane}-plane options must be supplied as one complete group."
            )


def adjust_photon_observer_defaults(
    args: argparse.Namespace, a_range: Sequence[float], b_range: Sequence[float]
) -> None:
    """
    Transfer observer and camera settings to the generated parameter file.

    :param args: Parsed photon generator arguments.
    :param a_range: Horizontal camera-plane interval.
    :param b_range: Vertical camera-plane interval.
    """
    for prefix, vector in (
        ("observer", args.observer_position),
        ("observer_look_forward", args.observer_look_forward),
        ("observer_up", args.observer_up),
    ):
        for direction, value in zip("xyz", vector):
            par.adjust_CodeParam_default(f"{prefix}_{direction}", value)
    par.adjust_CodeParam_default("alpha_w", args.observer_fov[0])
    par.adjust_CodeParam_default("alpha_h", args.observer_fov[1])
    par.adjust_CodeParam_default(
        "image_plane_crop_enabled", args.a_range is not None or args.b_range is not None
    )
    for prefix, bounds in (("a", a_range), ("b", b_range)):
        par.adjust_CodeParam_default(f"{prefix}_min", bounds[0])
        par.adjust_CodeParam_default(f"{prefix}_max", bounds[1])


def adjust_photon_plane_defaults(args: argparse.Namespace) -> None:
    """
    Set terminal and nonterminal plane parameters.

    :param args: Parsed and validated plane options.
    """
    for plane, center, normal, up in (
        (
            "terminal",
            args.terminal_plane_center,
            args.terminal_plane_normal,
            args.terminal_plane_up,
        ),
        (
            "non_terminal",
            args.non_terminal_plane_center,
            args.non_terminal_plane_normal,
            args.non_terminal_plane_up,
        ),
    ):
        enabled = center is not None
        par.adjust_CodeParam_default(f"{plane}_plane_enabled", enabled)
        for prefix, vector in (
            ("center", center if enabled else (-1.0e4, 0.0, 0.0)),
            ("normal", normal if enabled else (1.0, 0.0, 0.0)),
            ("up", up if enabled else (0.0, 0.0, 1.0)),
        ):
            for direction, value in zip("xyz", vector):
                par.adjust_CodeParam_default(
                    f"{plane}_plane_{prefix}_{direction}", value
                )
    radial_bounds = (
        args.terminal_plane_radius
        if args.terminal_plane_center is not None
        else (0.0, 1.0)
    )
    par.adjust_CodeParam_default("terminal_plane_min_coord_radius", radial_bounds[0])
    par.adjust_CodeParam_default("terminal_plane_max_coord_radius", radial_bounds[1])


def add_numerical_photon_cli(parser: argparse.ArgumentParser) -> None:
    """
    Add common dataset, evolution, and interpolation options for numerical photons.

    :param parser: Argument parser for a numerical photon generator.
    """
    parser.add_argument(
        "--bin-name",
        type=str,
        required=True,
        help=(
            "Basename of the combined numerical-spacetime .bin file under "
            "project/raytracing_data."
        ),
    )
    parser.add_argument(
        "--outdir",
        type=str,
        default="project",
        help="Parent directory for the generated C project.",
    )
    parser.add_argument(
        "--apparent-horizon-bin-path",
        default="",
        help="Combined apparent-horizon file. Stops the photon at an accepted point inside a horizon.",
    )
    parser.add_argument(
        "--coord-system-numerical",
        type=str,
        required=True,
        choices=("SinhCylindricalv2n2",),
        help="Coordinate system used by the numerical-spacetime dataset.",
    )
    parser.add_argument(
        "--domain",
        nargs=5,
        type=float,
        required=True,
        help="""SinhCylindricalv2n2 domain: GRID_PHYSICAL_SIZE SINHWRHO SINHWZ RHO_SLOPE Z_SLOPE.""",
    )
    parser.add_argument(
        "--t-numerical-end",
        type=float,
        required=True,
        help="""Coordinate time of the final stored numerical slice. After this time the numerical spacetime is frozen to that final slice.""",
    )
    parser.add_argument(
        "--dt-spacetime-data",
        type=float,
        required=True,
        help="""Nominal coordinate-time spacing; actual time gaps are approximately this size, while stored slice-table times remain authoritative.""",
    )
    parser.add_argument(
        "--t-start",
        type=float,
        required=True,
        help="Initial observer-event coordinate time for the photon.",
    )
    parser.add_argument(
        "--eom",
        type=str,
        choices=("geodesic", "normalized"),
        required=True,
        help="""Photon equations of motion: direct affine-parameter geodesics or normalized coordinate-time evolution.""",
    )
    parser.add_argument(
        "--fast-light",
        action="store_true",
        help=(
            "Generate geometry evaluations at t-start throughout propagation, "
            "retaining dynamical metric time derivatives. Internal photon "
            "times and integration parameters still advance."
        ),
    )
    parser.add_argument(
        "--axisymmetric-about-z",
        action="store_true",
        help=(
            "Generate accepted-step L_z diagnostics. Use only when the numerical "
            "spacetime has rotational symmetry about the Cartesian z axis."
        ),
    )
    parser.add_argument(
        "--l-sense",
        type=float,
        metavar="LENGTH",
        help=(
            "Length multiplying the maximum metric derivative for tolerance scaling; "
            "requires g4DD or g4DD_d0; default: 1; 0 disables scaling."
        ),
    )
    parser.add_argument(
        "--tol-scale-min",
        type=float,
        metavar="SCALE",
        help=(
            "Minimum multiplier for absolute and relative RKF45 tolerances, "
            "with 0 < SCALE <= 1; requires g4DD or g4DD_d0; default: 1 disables scaling."
        ),
    )
    parser.add_argument(
        "--rkf45-log-energy-tolerance",
        type=float,
        metavar="VALUE",
        help="Normalized-EOM RKF45 log-energy tolerance; invalid in direct mode.",
    )
    parser.add_argument(
        "--interpolation-family",
        choices=("lagrange", "hermite"),
        required=True,
        help="Interpolation family to generate for the numerical spacetime.",
    )
    parser.add_argument(
        "--interpolation-method",
        choices=RAYTRACING_MODES,
        required=True,
        help="Numerical spacetime data format stored in the .bin file.",
    )
    parser.add_argument(
        "--hermite-spatial-degree",
        type=int,
        choices=(3, 5, 7),
        help="Spatial polynomial degree for Hermite interpolation. Defaults to 3.",
    )
    parser.add_argument(
        "--hermite-temporal-degree",
        type=int,
        choices=(3, 5, 7),
        help="Temporal Hermite polynomial degree. Degrees 3, 5, and 7 need at least 5, 7, and 9 retained slices, respectively. Defaults to 3.",
    )
    parser.add_argument(
        "--spatial-mask-threshold",
        type=float,
        metavar="FACTOR",
        help=(
            "Lagrange only. Exclude nodes whose spatial-metric norm exceeds FACTOR times "
            "the median neighboring norm; must be finite and greater than 1; default: 10."
        ),
    )
    parser.add_argument(
        "--interpolation-half-widths",
        nargs=2,
        type=int,
        metavar=("SPATIAL", "TEMPORAL"),
        help="Spatial and temporal interpolation half widths for Lagrange.",
    )
    parser.add_argument(
        "--time-window-slot-parameters",
        nargs=2,
        type=float,
        metavar=("T_MIN", "DELTA_T"),
        help="Numerical time-window slot-manager lower time and slot width.",
    )
    parser.add_argument(
        "--time-window-max-delta-t",
        type=float,
        metavar="DELTA_T",
        help=(
            "Backward coordinate-time lookahead below the current time-slot "
            "boundary; use --rkf45-step-range to bound step magnitudes."
        ),
    )
    parser.add_argument(
        "--time-slice-stride",
        type=int,
        metavar="N",
        help="Retained numerical-spacetime time-slice stride.",
    )


def _require(condition: bool, message: str) -> None:
    """
    Raise ``ValueError`` if an argument validation condition fails.

    :param condition: Condition that must hold.
    :param message: Description of the violated constraint.
    :raises ValueError: If ``condition`` is false.
    """
    if not condition:
        raise ValueError(message)


def validate_numerical_photon_cli(
    parser: argparse.ArgumentParser, args: argparse.Namespace
) -> None:
    """
    Check numerical photon options before creating the project directory.

    :param parser: Argument parser for reporting incompatible options.
    :param args: Parsed numerical photon arguments.
    """
    hermite = args.interpolation_family == "hermite"
    interpolation_method = args.interpolation_method
    rhs_uses_metric_derivatives = interpolation_method != "GammaUDD"
    for option in (
        ("interpolation_half_widths", "spatial_mask_threshold")
        if hermite
        else ("hermite_spatial_degree", "hermite_temporal_degree")
    ):
        if getattr(args, option) is not None:
            parser.error(
                f"--{option.replace('_', '-')} is incompatible with --interpolation-family {args.interpolation_family}."
            )
    if args.rkf45_max_consecutive_min_steps is not None and not (
        0 <= args.rkf45_max_consecutive_min_steps <= 2147483647
    ):
        parser.error(
            "--rkf45-max-consecutive-min-steps must be between 0 and 2147483647."
        )

    if args.apparent_horizon_bin_path:
        args.apparent_horizon_bin_path = os.path.abspath(args.apparent_horizon_bin_path)
        if not os.path.isfile(args.apparent_horizon_bin_path) or not os.access(
            args.apparent_horizon_bin_path, os.R_OK
        ):
            parser.error(
                f"Cannot read apparent-horizon file '{args.apparent_horizon_bin_path}'."
            )

    a_range = args.a_range if args.a_range is not None else [0.0, 1.0]
    b_range = args.b_range if args.b_range is not None else [0.0, 1.0]
    for option, bounds in (("--a-range", a_range), ("--b-range", b_range)):
        if not all(math.isfinite(value) for value in bounds) or not (
            0.0 <= bounds[0] < bounds[1] <= 1.0
        ):
            parser.error(f"{option} requires finite bounds with 0 <= MIN < MAX <= 1.")
    if not hermite:
        if args.spatial_mask_threshold is None:
            args.spatial_mask_threshold = 10.0
        _require(
            math.isfinite(args.spatial_mask_threshold)
            and args.spatial_mask_threshold > 1.0,
            "--spatial-mask-threshold must be finite and greater than 1.",
        )
    for option, value in (
        ("--l-sense", args.l_sense),
        ("--tol-scale-min", args.tol_scale_min),
    ):
        if value is not None:
            _require(
                rhs_uses_metric_derivatives,
                f"{option} requires --interpolation-method g4DD or g4DD_d0.",
            )
            _require(math.isfinite(value), f"{option} must be finite.")
    if args.l_sense is not None:
        _require(args.l_sense >= 0.0, "--l-sense must be nonnegative.")
    if args.tol_scale_min is not None:
        _require(
            0.0 < args.tol_scale_min <= 1.0,
            "--tol-scale-min must satisfy 0 < SCALE <= 1.",
        )

    _require(
        os.path.basename(args.bin_name) == args.bin_name,
        "--bin-name must be a filename only, not a path.",
    )
    _require(
        args.bin_name.endswith(".bin"),
        "--bin-name must name a numerical spacetime .bin file.",
    )
    _require(
        args.dt_spacetime_data > 0.0,
        "--dt-spacetime-data must be positive.",
    )
    _require(
        args.t_start >= 0.0,
        "--t-start must be nonnegative.",
    )
    _require(
        args.escape_radius > 0.0,
        "--escape-radius must be positive.",
    )
    validate_photon_plane_cli(args)
    _require(
        all(value > 0.0 for value in args.observer_fov),
        "--observer-fov values must be positive.",
    )
    temporal_half_width = (
        args.interpolation_half_widths[1]
        if args.interpolation_half_widths is not None
        else 3
    )
    time_slice_stride = (
        args.time_slice_stride if args.time_slice_stride is not None else 1
    )
    temporal_margin = (
        (temporal_half_width + 1) * time_slice_stride * args.dt_spacetime_data
    )
    if not hermite and args.t_start + temporal_margin > args.t_numerical_end:
        print(
            "WARNING: t-start is most likely too close to the numerical "
            "spacetime t_final for centered temporal interpolation using only "
            "the provided spacetime data. The last temporal slice of the .bin "
            "file will fill missing data. If the numerical evolution is not "
            "approximately static by its last slice, integration and photon "
            "trajectories may be inaccurate."
        )
        print(
            "         Set --t-start <= "
            f"{args.t_numerical_end - temporal_margin:.3f} "
            "(generated .par: t_start)."
        )
        if interpolation_method == "GammaUDD":
            print(
                "WARNING: GammaUDD users who do not lower --t-start should "
                "generate the numerical spacetime with "
                "'--raytracing-static-christoffels'."
            )

    for name, value in zip(
        ("GRID_PHYSICAL_SIZE", "SINHWRHO", "SINHWZ", "RHO_SLOPE", "Z_SLOPE"),
        args.domain,
    ):
        _require(value > 0.0, f"{name} must be positive.")


def adjust_numerical_photon_defaults(args: argparse.Namespace) -> str:
    """
    Set numerical photon parameters after the example registers its C functions.

    :param args: Validated numerical photon arguments.
    :return: Absolute path of the combined spacetime file.
    :raises ValueError: If the reference metric uses an unsupported size mapping.
    """
    normalized_eom = args.eom == "normalized"
    hermite = args.interpolation_family == "hermite"
    coord_system_numerical = args.coord_system_numerical
    grid_physical_size, sinhw_numerical_rho, sinhw_numerical_z, rho_slope, z_slope = (
        args.domain
    )
    # The generated project may live anywhere. Both readers use the same data directory.
    numerical_spacetime_bin_path = os.path.abspath(
        os.path.join("project", "raytracing_data", args.bin_name)
    )
    par.adjust_CodeParam_default(
        "numerical_spacetime_bin_path", numerical_spacetime_bin_path
    )

    par.adjust_CodeParam_default("grid_physical_size", grid_physical_size)
    rfm = refmetric.reference_metric[coord_system_numerical]
    for param_name, grid_size_mapping in rfm.grid_physical_size_dict.items():
        if grid_size_mapping == "grid_physical_size":
            par.adjust_CodeParam_default(param_name, grid_physical_size)
        elif grid_size_mapping == "-grid_physical_size":
            par.adjust_CodeParam_default(param_name, -grid_physical_size)
        else:
            raise ValueError(
                f"""Unsupported grid_physical_size mapping '{grid_size_mapping}' for {coord_system_numerical}:{param_name}"""
            )
    par.adjust_CodeParam_default("SINHWRHO", sinhw_numerical_rho)
    par.adjust_CodeParam_default("SINHWZ", sinhw_numerical_z)
    par.adjust_CodeParam_default("rho_slope", rho_slope)
    par.adjust_CodeParam_default("z_slope", z_slope)

    if hermite:
        for name, degree in (
            ("hermite_spatial_degree", args.hermite_spatial_degree),
            ("hermite_temporal_degree", args.hermite_temporal_degree),
        ):
            if degree is not None:
                par.adjust_CodeParam_default(name, degree)
    else:
        par.adjust_CodeParam_default("numerical_spacetime_spatial_interp_half_width", 3)
        par.adjust_CodeParam_default(
            "numerical_spacetime_temporal_interp_half_width", 3
        )
        par.adjust_CodeParam_default(
            "numerical_spacetime_spatial_mask_threshold", args.spatial_mask_threshold
        )

    par.adjust_CodeParam_default("t_start", args.t_start)
    par.adjust_CodeParam_default(
        "apparent_horizon_bin_path", args.apparent_horizon_bin_path
    )
    adjust_photon_observer_defaults(
        args, args.a_range or [0.0, 1.0], args.b_range or [0.0, 1.0]
    )
    adjust_photon_plane_defaults(args)
    par.adjust_CodeParam_default(
        "plane_crossing_residual_tolerance", args.plane_crossing_residual_tolerance
    )
    par.adjust_CodeParam_default(
        "plane_crossing_parameter_tolerance", args.plane_crossing_parameter_tolerance
    )

    par.adjust_CodeParam_default("evolution_measure_max", 3.0)
    par.adjust_CodeParam_default("perform_normalization_check", True)
    par.adjust_CodeParam_default("perform_synthetic_slice_check", True)
    par.adjust_CodeParam_default("r_escape", args.escape_radius)

    par.adjust_CodeParam_default("t_numerical_end", args.t_numerical_end)
    par.adjust_CodeParam_default("dt_numerical_spacetime_data", args.dt_spacetime_data)
    # Keep sparse retained-slice debugging disabled for normal runs.
    par.adjust_CodeParam_default("numerical_spacetime_time_slice_stride", 1)

    par.adjust_CodeParam_default("rkf45_max_delta_t", 0.5)

    par.adjust_CodeParam_default("slot_manager_delta_t", 5.0)
    par.adjust_CodeParam_default("slot_manager_t_min", -150.0)

    if args.l_sense is not None:
        par.adjust_CodeParam_default("L_sense", args.l_sense)
    if args.tol_scale_min is not None:
        par.adjust_CodeParam_default("tol_scale_min", args.tol_scale_min)
    if normalized_eom:
        par.adjust_CodeParam_default("rkf45_log_energy_tolerance", 1.0e00)
    par.adjust_CodeParam_default("initial_h", -0.05 if normalized_eom else 0.05)
    par.adjust_CodeParam_default("rkf45_absolute_error_tolerance", 1.0e-8)
    par.adjust_CodeParam_default("rkf45_error_tolerance", 1.0e-8)
    par.adjust_CodeParam_default("rkf45_h_max", 10.0)
    par.adjust_CodeParam_default("rkf45_h_min", 1.0e-8)
    if args.initial_step is not None:
        _require(args.initial_step > 0.0, "--initial-step must be positive.")
        par.adjust_CodeParam_default(
            "initial_h", -args.initial_step if normalized_eom else args.initial_step
        )
    if args.rkf45_tolerances is not None:
        absolute_tolerance, relative_tolerance = args.rkf45_tolerances
        _require(
            absolute_tolerance > 0.0 and relative_tolerance > 0.0,
            "RKF45 tolerances must be positive.",
        )
        par.adjust_CodeParam_default(
            "rkf45_absolute_error_tolerance", absolute_tolerance
        )
        par.adjust_CodeParam_default("rkf45_error_tolerance", relative_tolerance)
    if args.rkf45_step_range is not None:
        h_min, h_max = args.rkf45_step_range
        _require(0.0 < h_min <= h_max, "Invalid RKF45 step range.")
        par.adjust_CodeParam_default("rkf45_h_min", h_min)
        par.adjust_CodeParam_default("rkf45_h_max", h_max)
    if args.rkf45_max_retries is not None:
        _require(
            args.rkf45_max_retries >= 0, "--rkf45-max-retries must be nonnegative."
        )
        par.adjust_CodeParam_default("rkf45_max_retries", args.rkf45_max_retries)
    if args.rkf45_max_consecutive_min_steps is not None:
        par.adjust_CodeParam_default(
            "rkf45_max_consecutive_min_steps", args.rkf45_max_consecutive_min_steps
        )
    if args.evolution_measure_max is not None:
        _require(
            args.evolution_measure_max > 0.0,
            "--evolution-measure-max must be positive.",
        )
        par.adjust_CodeParam_default(
            "evolution_measure_max", args.evolution_measure_max
        )

    if args.rkf45_log_energy_tolerance is not None:
        _require(
            normalized_eom,
            "--rkf45-log-energy-tolerance requires --eom normalized.",
        )
        _require(
            args.rkf45_log_energy_tolerance > 0.0,
            "--rkf45-log-energy-tolerance must be positive.",
        )
        par.adjust_CodeParam_default(
            "rkf45_log_energy_tolerance", args.rkf45_log_energy_tolerance
        )
    if not hermite and args.interpolation_half_widths is not None:
        spatial_width, temporal_width = args.interpolation_half_widths
        _require(
            spatial_width >= 1 and temporal_width >= 0,
            "Spatial interpolation half-width must be positive; temporal "
            "interpolation half-width must be nonnegative.",
        )
        par.adjust_CodeParam_default(
            "numerical_spacetime_spatial_interp_half_width", spatial_width
        )
        par.adjust_CodeParam_default(
            "numerical_spacetime_temporal_interp_half_width", temporal_width
        )
    if args.time_window_slot_parameters is not None:
        slot_t_min, slot_delta_t = args.time_window_slot_parameters
        _require(slot_delta_t > 0.0, "Time-window slot delta_t must be positive.")
        par.adjust_CodeParam_default("slot_manager_t_min", slot_t_min)
        par.adjust_CodeParam_default("slot_manager_delta_t", slot_delta_t)
    if args.time_window_max_delta_t is not None:
        _require(
            args.time_window_max_delta_t > 0.0,
            "Time-window max delta_t must be positive.",
        )
        par.adjust_CodeParam_default("rkf45_max_delta_t", args.time_window_max_delta_t)
    if args.time_slice_stride is not None:
        _require(args.time_slice_stride >= 1, "Time-slice stride must be positive.")
        par.adjust_CodeParam_default(
            "numerical_spacetime_time_slice_stride", args.time_slice_stride
        )

    print(f" -> Numerical spacetime .bin path: {numerical_spacetime_bin_path}")
    print(f" -> Numerical coordinate system: {coord_system_numerical}")
    print(f" -> Interpolation method: {args.interpolation_method}")
    print(f" -> Photon equations of motion: {args.eom}")
    print(f" -> Fixed geometry sampling at t_start: {args.fast_light}")
    print(f" -> Numerical domain: {args.domain}")
    print(f" -> Numerical SINHWRHO: {sinhw_numerical_rho}")
    print(f" -> Numerical SINHWZ: {sinhw_numerical_z}")
    print(f" -> Numerical rho_slope: {rho_slope}")
    print(f" -> Numerical z_slope: {z_slope}")
    print(f" -> t_start: {args.t_start}")
    print(f" -> t_numerical_end: {args.t_numerical_end}")
    print(f" -> dt_spacetime_data: {args.dt_spacetime_data}")
    return numerical_spacetime_bin_path


def add_raytracing_cli(parser: argparse.ArgumentParser, example_name: str) -> None:
    """
    Add common and example-specific raytracing options to a parser.

    :param parser: Argument parser owned by the example.
    :param example_name: Supported example module name without ``.py``.
    """
    defaults = _defaults_for(example_name)
    parser.add_argument(
        "--raytracing-time",
        nargs="*",
        type=float,
        default=None,
        metavar="VALUE",
        help="Write raytracing slices; optionally provide T_FINAL OUTPUT_EVERY.",
    )
    parser.add_argument(
        "--raytracing-data-mode",
        choices=(*RAYTRACING_MODES, "all"),
        default="g4DD",
        help="Select metric data written at each output time.",
    )
    parser.add_argument(
        "--raytracing-static-christoffels",
        action="store_true",
        help="Use static Christoffels for the final GammaUDD output.",
    )
    parser.add_argument(
        "--raytracing-coord-system",
        choices=defaults.supported_coord_systems,
        default=None,
        help="Select the coordinate system for raytracing output.",
    )
    parser.add_argument(
        "--raytracing-domain",
        nargs="+",
        type=float,
        default=None,
        metavar="VALUE",
        help="Set GRID_PHYSICAL_SIZE [SINHWRHO SINHWZ [RHO_SLOPE Z_SLOPE]].",
    )
    parser.add_argument(
        "--raytracing-Nxx",
        dest="raytracing_nxx",
        nargs=3,
        type=int,
        default=None,
        metavar=("NXX0", "NXX1", "NXX2"),
        help="Set three base grid dimensions; cylindrical grids need NXX1=2.",
    )
    if example_name == "blackhole_spectroscopy":
        parser.add_argument(
            "--initial-sep",
            type=float,
            default=None,
            help="Set the TwoPunctures separation in units of total mass.",
        )
        parser.add_argument(
            "--initial-p-r",
            type=float,
            default=None,
            help="Set radial puncture momentum; -1 is reserved for NRPyPN.",
        )
    else:
        parser.add_argument(
            "--raytracing-bhs",
            nargs=4,
            type=float,
            default=None,
            metavar=("Z_1", "Z_2", "M_1", "M_2"),
            help="Set Brill-Lindquist puncture positions and masses.",
        )


def check_raytracing_cli(
    args: argparse.Namespace, example_name: str
) -> RaytracingOptions:
    """
    Validate CLI values and select evolution parameters for one example.

    :param args: Parsed command-line arguments.
    :param example_name: Supported example module name without ``.py``.
    :return: Validated coordinate, grid, output, and initial-data values.
    :raises ValueError: If CLI values conflict or contain invalid physical values.
    """
    defaults = _defaults_for(example_name)
    parallelization = "cuda" if args.cuda else "openmp"
    fp_type = args.floating_point_precision.lower()
    if fp_type not in ("float", "double"):
        raise ValueError("--floating_point_precision must be float or double.")
    enabled = args.raytracing_time is not None
    if not enabled:
        dependent_options = (
            ("--raytracing-data-mode", args.raytracing_data_mode != "g4DD"),
            ("--raytracing-static-christoffels", args.raytracing_static_christoffels),
            ("--raytracing-coord-system", args.raytracing_coord_system is not None),
            ("--raytracing-domain", args.raytracing_domain is not None),
            ("--raytracing-Nxx", args.raytracing_nxx is not None),
        )
        for option_name, supplied in dependent_options:
            if supplied:
                raise ValueError(f"{option_name} requires --raytracing-time.")
        options = RaytracingOptions(
            enabled=False,
            data_mode="g4DD",
            static_christoffels=False,
            coord_system=defaults.normal_coord_system,
            t_final=defaults.normal_t_final,
            output_every=defaults.normal_output_every,
            grid_physical_size=defaults.normal_grid_physical_size,
            nxx=None,
            domain=None,
        )
    else:
        if parallelization != "openmp" or fp_type != "double":
            raise ValueError("--raytracing-time requires OpenMP and double precision.")
        if args.raytracing_static_christoffels and args.raytracing_data_mode not in (
            "GammaUDD",
            "all",
        ):
            raise ValueError(
                "--raytracing-static-christoffels requires GammaUDD or all."
            )
        if args.raytracing_time is None or len(args.raytracing_time) == 0:
            t_final = defaults.raytracing_t_final
            output_every = defaults.raytracing_output_every
        elif len(args.raytracing_time) == 2:
            t_final, output_every = args.raytracing_time
        else:
            raise ValueError("--raytracing-time requires zero or two values.")
        if not all(
            math.isfinite(value) and value > 0.0 for value in (t_final, output_every)
        ):
            raise ValueError("--raytracing-time values must be finite and positive.")

        coord_system = args.raytracing_coord_system or defaults.raytracing_coord_system
        if coord_system not in defaults.supported_coord_systems:
            raise ValueError(
                f"Unsupported raytracing coordinate system: {coord_system}."
            )
        if coord_system not in defaults.raytracing_domains:
            raise ValueError(f"No --raytracing-domain default for {coord_system}.")
        if coord_system not in defaults.raytracing_nxx:
            raise ValueError(f"No --raytracing-Nxx default for {coord_system}.")
        domain = tuple(
            args.raytracing_domain
            if args.raytracing_domain is not None
            else defaults.raytracing_domains[coord_system]
        )
        expected_length = {
            "Spherical": 1,
            "SinhCylindrical": 3,
            "SinhCylindricalv2n2": 5,
        }.get(coord_system)
        if expected_length is None:
            raise ValueError(f"No raytracing domain layout for {coord_system}.")
        if len(domain) != expected_length:
            raise ValueError(
                f"--raytracing-domain needs {expected_length} values for {coord_system}."
            )
        if not all(math.isfinite(value) and value > 0.0 for value in domain):
            raise ValueError("--raytracing-domain values must be finite and positive.")
        nxx = tuple(
            args.raytracing_nxx
            if args.raytracing_nxx is not None
            else defaults.raytracing_nxx[coord_system]
        )
        if len(nxx) != 3 or any(value <= 0 for value in nxx):
            raise ValueError("--raytracing-Nxx needs three positive values.")
        if "Cylindrical" in coord_system and nxx[1] != 2:
            raise ValueError("--raytracing-Nxx needs NXX1=2 for cylindrical grids.")
        options = RaytracingOptions(
            enabled=True,
            data_mode=args.raytracing_data_mode,
            static_christoffels=args.raytracing_static_christoffels,
            coord_system=coord_system,
            t_final=t_final,
            output_every=output_every,
            grid_physical_size=domain[0],
            nxx=nxx,
            domain=domain,
        )
    if example_name == "blackhole_spectroscopy":
        initial_sep = 0.5 if args.initial_sep is None else args.initial_sep
        initial_p_r = 0.0 if args.initial_p_r is None else args.initial_p_r
        if not math.isfinite(initial_sep) or initial_sep <= 0.0:
            raise ValueError("--initial-sep must be finite and positive.")
        if not math.isfinite(initial_p_r) or initial_p_r == -1.0:
            raise ValueError("--initial-p-r must be finite and different from -1.")
        return replace(
            options,
            example_name=example_name,
            initial_sep=initial_sep,
            initial_p_r=initial_p_r,
            bh_positions=(0.5 * initial_sep, -0.5 * initial_sep),
            formulation="fCCZ4" if args.fccz4 else "BSSN",
        )
    black_holes = (
        (0.5, -0.5, 0.5, 0.5)
        if args.raytracing_bhs is None
        else tuple(args.raytracing_bhs)
    )
    if not all(math.isfinite(value) for value in black_holes):
        raise ValueError("--raytracing-bhs values must be finite.")
    if black_holes[2] <= 0.0 or black_holes[3] <= 0.0:
        raise ValueError("--raytracing-bhs masses must be positive.")
    return replace(
        options,
        example_name=example_name,
        bh_positions=(black_holes[0], black_holes[1]),
        bh_masses=(black_holes[2], black_holes[3]),
    )


def _name_token(value: NameValue) -> str:
    """
    Convert one physical parameter value to a file-name component.

    :param value: Parameter name or numerical value.
    :return: Component containing only letters, digits, underscores, or hyphens.
    :raises ValueError: If a component is empty or contains a path character.
    """
    token = (
        str(value).replace("-", "neg").replace(".", "p")
        if isinstance(value, (int, float))
        else value
    )
    if not token or not all(
        char.isascii() and (char.isalnum() or char in "_-") for char in token
    ):
        raise ValueError(f"Invalid combined-file name component: {value!r}.")
    return token


def adjust_raytracing_code_parameters(options: RaytracingOptions) -> None:
    """
    Set reference-metric CodeParameters used by raytracing output.

    :param options: Validated raytracing coordinate and domain values.
    """
    if not options.enabled:
        return
    assert options.domain is not None
    if options.coord_system == "Spherical":
        return
    par.adjust_CodeParam_default("SINHWRHO", options.domain[1])
    par.adjust_CodeParam_default("SINHWZ", options.domain[2])
    if options.coord_system == "SinhCylindricalv2n2":
        par.adjust_CodeParam_default("rho_slope", options.domain[3])
        par.adjust_CodeParam_default("z_slope", options.domain[4])


def shell_generator(options: RaytracingOptions, project_dir: Union[str, Path]) -> str:
    """
    Write the build, evolution, and slice-combination commands.

    :param options: Validated values selected by ``check_raytracing_cli``.
    :param project_dir: Generated BHaH project directory.
    :return: Command to run from the generated project directory.
    :raises ValueError: If raytracing options or a filename component is invalid.
    :raises FileNotFoundError: If the generated project directory is missing.
    """
    example_name = options.example_name
    _defaults_for(example_name)
    normal_command = (
        f"Finished! Now go into project/{example_name} and type `make` to build, "
        f"then ./{example_name} to run."
    )
    if not options.enabled:
        return normal_command
    name_values: Sequence[Tuple[str, NameValue]]
    if example_name == "blackhole_spectroscopy":
        initial_data = {
            "type": "TwoPunctures",
            "orientation": "legacy_swap_xz",
            "evolution_formulation": options.formulation,
            "initial_sep": options.initial_sep,
            "initial_p_r": options.initial_p_r,
            "initial_p_t": 0.0,
            "mass_ratio": 1.0,
            "target_adm_mass_M": 0.5,
            "target_adm_mass_m": 0.5,
            "TP_npoints_A": 48,
            "TP_npoints_B": 48,
            "TP_npoints_phi": 4,
            "bbhxy_BH_m_chix": 0.0,
            "bbhxy_BH_M_chix": 0.0,
        }
        name_values = (
            ("formulation", options.formulation),
            ("TP_sep", options.initial_sep),
            ("pr", options.initial_p_r),
            ("q", 1.0),
        )
    else:
        initial_data = {
            "type": "BrillLindquist",
            "BH1_mass": options.bh_masses[0],
            "BH1_posn_z": options.bh_positions[0],
            "BH2_mass": options.bh_masses[1],
            "BH2_posn_z": options.bh_positions[1],
        }
        name_values = (
            ("z1", options.bh_positions[0]),
            ("z2", options.bh_positions[1]),
            ("M1", options.bh_masses[0]),
            ("M2", options.bh_masses[1]),
        )
    project_name = example_name
    generator_script = f"{example_name}.py"
    executable_name = example_name
    if options.domain is None or options.nxx is None:
        raise ValueError("Enabled raytracing output needs a domain and Nxx.")
    if options.data_mode not in (*RAYTRACING_MODES, "all"):
        raise ValueError(f"Unsupported raytracing data mode: {options.data_mode}.")
    project_path = Path(project_dir)
    if not project_path.is_dir():
        raise FileNotFoundError(
            f"Generated project directory is missing: {project_path}."
        )
    modes = RAYTRACING_MODES if options.data_mode == "all" else (options.data_mode,)
    stem_parts = [project_name]
    for name, value in name_values:
        stem_parts.extend((_name_token(name), _name_token(value)))
    stem_parts.extend(
        (
            "tf",
            _name_token(options.t_final),
            "dt",
            _name_token(options.output_every),
            _name_token(options.coord_system),
            "domain",
            *(_name_token(value) for value in options.domain),
            *(str(value) for value in options.nxx),
        )
    )
    if options.static_christoffels:
        stem_parts.append("staticGamma")
    stem = "_".join(stem_parts)
    combined_paths = {
        mode: project_path.parent / "raytracing_data" / f"{stem}_{mode}.bin"
        for mode in modes
    }
    horizon_filename = f"{stem}_apparent_horizons.bin"
    metadata = {
        "apparent_horizon_filename": horizon_filename,
        "generator_script": generator_script,
        "project_name": project_name,
        "initial_data": dict(initial_data),
        "grid_physical_size": options.grid_physical_size,
        "raytracing_coord_system": options.coord_system,
        "raytracing_domain": list(options.domain),
        "raytracing_Nxx": list(options.nxx),
        "raytracing_time": {
            "t_final": options.t_final,
            "diagnostics_output_every": options.output_every,
        },
        "raytracing_data_mode": options.data_mode,
        "raytracing_static_christoffels": options.static_christoffels,
        "slice_filename_pattern": SLICE_PATTERN,
        "datasets": {mode: path.name for mode, path in combined_paths.items()},
    }
    if options.data_mode == "all":
        metadata["generated_datasets"] = list(modes)
    else:
        metadata["combined_output_filename"] = combined_paths[options.data_mode].name

    copy_files(
        package="nrpy.infrastructures.BHaH.diagnostics",
        filenames_list=["combine_raytracing_time_slices.py"],
        project_dir=str(project_path),
        subdirectory="",
    )
    copy_files(
        package="nrpy.infrastructures.BHaH.general_relativity.geodesics",
        filenames_list=["combine_apparent_horizon_time_slices.py"],
        project_dir=str(project_path),
        subdirectory="",
    )
    metadata_path = project_path / "raytracing_run_metadata.json"
    metadata_path.write_text(
        json.dumps(metadata, sort_keys=True, indent=2) + "\n", encoding="utf-8"
    )

    shell_lines = [
        "#!/usr/bin/env bash",
        "set -euo pipefail",
        'cd -- "$(dirname -- "${BASH_SOURCE[0]}")"',
        "make",
        f"./{executable_name}",
        "mkdir -p ../raytracing_data",
    ]
    for mode, output_path in combined_paths.items():
        shell_lines.extend(
            (
                "python3 combine_raytracing_time_slices.py \\",
                f"  --input-dir {shlex.quote('raytracing_slices/' + mode)} \\",
                f"  --pattern {shlex.quote(SLICE_PATTERN)} \\",
                "  --run-metadata raytracing_run_metadata.json \\",
                f"  --output {shlex.quote(os.path.join('..', 'raytracing_data', output_path.name))} --force",
                f"echo {shlex.quote(os.path.join('..', 'raytracing_data', output_path.name))}",
            )
        )
    shell_lines.append(
        "python3 combine_apparent_horizon_time_slices.py --project-dir . "
        f"--example-name {shlex.quote(example_name)} --force"
    )
    shell_path = project_path / "run_raytracing_data_pipeline.sh"
    shell_path.write_text("\n".join(shell_lines) + "\n", encoding="utf-8")
    shell_path.chmod(0o755)
    output_lines = [
        f"Finished! Go to {shell_path.parent} and run ./run_raytracing_data_pipeline.sh."
    ]
    output_lines.extend(
        f"    Combined {mode} data: {path}" for mode, path in combined_paths.items()
    )
    output_lines.append(
        f"    Combined apparent horizons: {project_path.parent / 'raytracing_data' / horizon_filename}"
    )
    return "\n".join(output_lines)
