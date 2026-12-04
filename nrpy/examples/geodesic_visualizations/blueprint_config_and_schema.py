# nrpy/examples/geodesic_visualizations/blueprint_config_and_schema.py
"""
Field definitions and configuration for geodesic-visualization post-processing.

This module defines Python-side binary layout matching C `blueprint_data_t`,
shared termination-type constants expected in serialized blueprint files, and
common visualization defaults used by renderer and diagnostic scripts.

Final blueprint records contain physical stop conditions and terminal failures,
never the internal active or rejected RKF45 states.

>>> FINAL_TERMINATION_TYPES
(0, 1, 2, 3, 4, 5, 6, 9, 10, 11, 12)
>>> ACTIVE in FINAL_TERMINATION_TYPES or REJECTED in FINAL_TERMINATION_TYPES
False

Author: Dalton J. Moone
        daltonmoone **at** gmail **dot** com
"""

import struct

import numpy as np

# Native same-build binary layout. Cross-endian persistence is intentionally
# unsupported. Version 8 records axial angular momentum, coordinate time, and
# signed plane distance at the refined nonterminal crossing.
# Nonterminal coordinates are crossing diagnostics; terminal coordinates are
# terminal-plane texture samples.
BLUEPRINT_MAGIC = b"NRPYBP01"
BLUEPRINT_SCHEMA_VERSION = 9
BLUEPRINT_HORIZON_VERSION = 10
# Header stores tile identity/counts, full-camera fields of view, and exact
# global image-plane bounds. Output pixel dimensions are chosen when rendering.
BLUEPRINT_HEADER_FORMAT = "=8sIIIIIIIQ6d"
BLUEPRINT_HEADER_SIZE = 92
BLUEPRINT_RECORD_SIZE = 124
if struct.calcsize(BLUEPRINT_HEADER_FORMAT) != BLUEPRINT_HEADER_SIZE:
    raise RuntimeError("BLUEPRINT_HEADER_FORMAT does not match header size")

# Step 1: Core data structures.
# This dtype MUST match the 'blueprint_data_t' struct in the C code.
# It defines how individual ray results (endpoints, times, and types) are stored in
# binary format.
BLUEPRINT_DTYPE = np.dtype(
    [
        (
            "termination_type",
            "=i4",
        ),  # Enum indicating escape, terminal-plane hit, or integration failure
        ("y_nt", "=f8"),  # Local horizontal nonterminal-plane diagnostic
        ("z_nt", "=f8"),  # Local vertical nonterminal-plane diagnostic
        ("y_t", "=f8"),  # Terminal-plane coordinate or containing horizon ID
        ("z_t", "=f8"),  # Terminal-plane coordinate or NaN for a horizon stop
        ("final_theta", "=f8"),  # Final polar angle on the celestial sphere
        ("final_phi", "=f8"),  # Final azimuthal angle on the celestial sphere
        (
            "non_terminal_plane_lambda",
            "=f8",
        ),  # Affine parameter at nonterminal-plane intersection
        (
            "non_terminal_plane_t",
            "=f8",
        ),  # Coordinate time at nonterminal-plane intersection
        ("L_f", "=f8"),  # Physical affine parameter when the photon terminated
        ("t_f", "=f8"),  # Coordinate time when the photon terminated
        ("image_width_fraction", "=f8"),  # Normalized width sample coordinate
        ("image_height_fraction", "=f8"),  # Normalized height sample coordinate
        ("non_terminal_plane_Lz", "=f8"),
        ("non_terminal_plane_Lz_time", "=f8"),
        ("non_terminal_plane_signed_distance", "=f8"),
    ],
    align=False,
)
if BLUEPRINT_DTYPE.itemsize != BLUEPRINT_RECORD_SIZE:
    raise RuntimeError("BLUEPRINT_DTYPE does not match blueprint_data_t size")
BLUEPRINT_FIELDS = BLUEPRINT_DTYPE.fields
assert BLUEPRINT_FIELDS is not None
if BLUEPRINT_FIELDS["termination_type"][1] != 0:
    raise RuntimeError("termination_type offset changed in BLUEPRINT_DTYPE")
if BLUEPRINT_FIELDS["y_nt"][1] != 4:
    raise RuntimeError("y_nt offset changed in BLUEPRINT_DTYPE")
if BLUEPRINT_FIELDS["t_f"][1] != 76:
    raise RuntimeError("t_f offset changed in BLUEPRINT_DTYPE")
if BLUEPRINT_FIELDS["image_width_fraction"][1] != 84:
    raise RuntimeError("image_width_fraction offset changed in BLUEPRINT_DTYPE")
if BLUEPRINT_FIELDS["image_height_fraction"][1] != 92:
    raise RuntimeError("image_height_fraction offset changed in BLUEPRINT_DTYPE")
if BLUEPRINT_FIELDS["non_terminal_plane_Lz"][1] != 100:
    raise RuntimeError("non_terminal_plane_Lz offset changed in BLUEPRINT_DTYPE")
if BLUEPRINT_FIELDS["non_terminal_plane_Lz_time"][1] != 108:
    raise RuntimeError("non_terminal_plane_Lz_time offset changed in BLUEPRINT_DTYPE")
if BLUEPRINT_FIELDS["non_terminal_plane_signed_distance"][1] != 116:
    raise RuntimeError(
        "non_terminal_plane_signed_distance offset changed in BLUEPRINT_DTYPE"
    )
# One absolute dimensionless null residual per photon in tile record order.
BLUEPRINT_NORM_ABS_DTYPE = np.dtype("=f8")
BLUEPRINT_NORM_ABS_FILENAME_TEMPLATE = (
    "light_blueprint_norm_abs_{tile_x:02d}_{tile_y:02d}.bin"
)
# These fields match the numerical generator's puncture_diagnostics.py helpers.
PUNCTURE_DTYPE = np.dtype("u1")
PUNCTURE_RECORD_DTYPE = np.dtype(
    [("puncture_id", "u1"), ("horizon_status", "u1"), ("radial_gap", "=f8")],
    align=False,
)
PUNCTURE_FILENAME_TEMPLATE = "light_blueprint_puncture_{tile_x:02d}_{tile_y:02d}.bin"
PUNCTURE_UNCLASSIFIED = 0
PUNCTURE_1 = 1
PUNCTURE_2 = 2
MERGED_PUNCTURE = 3
HORIZON_OUTSIDE = 0
HORIZON_INSIDE = 1
HORIZON_NOT_CHECKED = 2
PLANE_CROSSING_RECORD_SIZE = 108
PLANE_CROSSING_DTYPE = np.dtype(
    [
        ("photon_index", "=u8"),
        ("brent_iterations", "=u4"),
        ("integration_param", "=f8"),
        ("y_local", "=f8"),
        ("z_local", "=f8"),
        ("state", "=f8", (9,)),
    ],
    align=False,
)
if PLANE_CROSSING_DTYPE.itemsize != PLANE_CROSSING_RECORD_SIZE:
    raise RuntimeError(
        "PLANE_CROSSING_DTYPE does not match plane_crossing_record_t size"
    )
NON_TERMINAL_CROSSINGS_FILENAME_TEMPLATE = (
    "light_blueprint_non_terminal_crossings_{tile_x:02d}_{tile_y:02d}.bin"
)
TERMINAL_CROSSINGS_FILENAME_TEMPLATE = (
    "light_blueprint_terminal_crossings_{tile_x:02d}_{tile_y:02d}.bin"
)

# Step 2: Termination enums.
# These integers identify the fate of a photon ray.
# They must remain synchronized with 'termination_type_t' in the C-header files.
STOP_CONDITION_COORD_RADIUS_EXCEEDED = 0  # Coordinate-radius stop condition
STOP_CONDITION_TERMINAL_PLANE = 1  # Terminal-plane stop condition
STOP_CONDITION_EVOLUTION_MEASURE_EXCEEDED = 2  # Evolution-measure stop condition
FAILURE_RKF45_REJECTION_LIMIT = 3  # RKF45 rejected too many consecutive steps
STOP_CONDITION_T_MAX_EXCEEDED = 4  # Maximum coordinate-time stop condition
FAILURE_SLOT_MANAGER_ERROR = 5  # Slot manager failed to handle the ray
FAILURE_GENERIC = 6  # Unspecified integration failure
ACTIVE = 7  # Ray is still being processed (should not appear in final blueprints)
REJECTED = 8  # Ray is in a rejected RKF45 stage (not a final status)
FAILURE_SPATIAL_INTERPOLATION = 9  # Spatial interpolation failed for this ray
FAILURE_TEMPORAL_INTERPOLATION = 10  # Temporal interpolation failed for this ray
FAILURE_RKF45_MIN_STEP_LIMIT = 11  # Too many consecutive minimum-size RKF45 attempts

STOP_CONDITION_INSIDE_APPARENT_HORIZON = 12

# Only completed physical stops and failures may be serialized. ACTIVE and
# REJECTED are internal RKF45 states and therefore deliberately absent.
FINAL_TERMINATION_TYPES = (
    STOP_CONDITION_COORD_RADIUS_EXCEEDED,
    STOP_CONDITION_TERMINAL_PLANE,
    STOP_CONDITION_EVOLUTION_MEASURE_EXCEEDED,
    FAILURE_RKF45_REJECTION_LIMIT,
    STOP_CONDITION_T_MAX_EXCEEDED,
    FAILURE_SLOT_MANAGER_ERROR,
    FAILURE_GENERIC,
    FAILURE_SPATIAL_INTERPOLATION,
    FAILURE_TEMPORAL_INTERPOLATION,
    FAILURE_RKF45_MIN_STEP_LIMIT,
    STOP_CONDITION_INSIDE_APPARENT_HORIZON,
)

# Step 3: Physics and scene parameters.
MASS_OF_BLACK_HOLE = 1.0  # Normalized mass ($M$)

# Step 4: Texture and disk generation parameters.
SPHERE_TEXTURE_FILE = "noirlab2430b.tif"  # Background image for escaped rays
DISK_INNER_RADIUS = 6.0  # Inner edge of the disk (usually near ISCO)
DISK_OUTER_RADIUS = 25.0  # Outer edge of the disk
COLORMAP = "afmhot"  # Matplotlib colormap for disk temperature
DISK_TEMP_POWER_LAW = -1.5  # Radial temperature decay: $T \propto r^{power}$
SOURCE_PHYSICAL_WIDTH = 2 * DISK_OUTER_RADIUS  # Diameter of terminal-plane disk texture

# Step 5: Rendering parameters.
STATIC_IMAGE_PIXEL_WIDTH = 700  # Resolution of the final lensed image
CHUNK_SIZE = 10_000_000  # Number of rays to process in memory at once

if __name__ == "__main__":
    import doctest
    import sys

    results = doctest.testmod()

    if results.failed > 0:
        print(f"Doctest failed: {results.failed} of {results.attempted} test(s)")
        sys.exit(1)
    else:
        print(f"Doctest passed: All {results.attempted} test(s) passed")
