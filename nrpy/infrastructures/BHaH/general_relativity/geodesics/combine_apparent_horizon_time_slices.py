"""
Store BHaHAHA angular radius grids at the saved spacetime output times.

Author: Dalton J. Moone
        daltonmoone **at** gmail **dot** com
"""

import argparse
import importlib
import json
import math
import os
import struct
import tempfile
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np

# The generated evolution directory contains the existing spacetime combiner.
spacetime = importlib.import_module(
    "combine_raytracing_time_slices"
    if Path(__file__).with_name("combine_raytracing_time_slices.py").is_file()
    else "nrpy.infrastructures.BHaH.diagnostics.combine_raytracing_time_slices"
)
HEADER = struct.Struct("<8sQdQ")
SLICE = struct.Struct("<Qd3Q")
SURFACE = struct.Struct("<QII9d")
MAGIC = b"NRPYAH01"
HorizonRow = Tuple[int, Tuple[float, float, float]]
SliceTimes = List[Tuple[int, float]]


def combine(
    project_dir: Path, example_name: str, output_dir: Path, force: bool
) -> Path:
    r"""
    Write one apparent-horizon file for all spacetime modes of a run.

    :param project_dir: Evolution directory containing horizon files and metadata.
    :param example_name: Evolution example name.
    :param output_dir: Destination directory.
    :param force: Whether to replace an existing destination.
    :return: Written filename.
    :raises ValueError: If the run metadata or saved times disagree.
    :raises FileExistsError: If the destination exists and replacement is disabled.

    Doctests:
    >>> import contextlib, io
    >>> from unittest.mock import patch
    >>> with tempfile.TemporaryDirectory() as directory:
    ...     project = Path(directory) / "test"
    ...     project.mkdir()
    ...     shape = project / "h.t0000000.ah1.gp"
    ...     rings = []
    ...     for theta in (math.pi / 4, 3 * math.pi / 4):
    ...         ring = []
    ...         for j in (0, 1, 2, 3, 0):
    ...             phi = -math.pi + (j + 0.5) * math.pi / 2
    ...             x = 7 + 2 * math.sin(theta) * math.cos(phi)
    ...             y = 2 * math.sin(theta) * math.sin(phi)
    ...             z = 2 * math.cos(theta)
    ...             ring.append(f"{x:.17g} {y:.17g} {z:.17g}")
    ...         rings.append("\n".join(ring))
    ...     _ = shape.write_text("\n\n".join(rings), encoding="ascii")
    ...     _ = (project / "raytracing_run_metadata.json").write_text(
    ...         json.dumps({"project_name":"test","datasets":{"g4DD":"test_g4DD.bin"}}))
    ...     (project.parent / "raytracing_data").mkdir()
    ...     (project.parent / "raytracing_data/test_g4DD.bin").touch()
    ...     _ = (project / "BHaHAHA_diagnostics.ah1.gp").write_text(
    ...         "0 0.000 -1 0 0\n1 1.500 1 0 0\n0 0.000 6 0 0\n")
    ...     _ = (project / "BHaHAHA_diagnostics.ah2.gp").write_text("0 0.000 1 0 0\n")
    ...     with patch.object(spacetime, "read_combined_slice_times", return_value=[(0,0.),(1,1.5)]):
    ...         with contextlib.redirect_stdout(io.StringIO()):
    ...             data = combine(project, "test", project, False).read_bytes()
    >>> SLICE.unpack_from(data, HEADER.size)
    (0, 0.0, 112, 0, 0)
    >>> data = data[HEADER.size + 2 * SLICE.size:]
    >>> SURFACE.unpack_from(data)[:4]
    (0, 2, 4, 6.0)
    >>> np.allclose(SURFACE.unpack_from(data)[6:9], [7, 0, 0])
    True
    >>> np.allclose(struct.unpack_from("<8d", data, SURFACE.size), 2)
    True
    """
    metadata = json.loads(
        (project_dir / "raytracing_run_metadata.json").read_text(encoding="utf-8")
    )
    if metadata["project_name"] != example_name:
        raise ValueError(f"{project_dir}: metadata does not identify {example_name}")
    datasets: Dict[str, str] = metadata["datasets"]
    stems = {
        name[: -len(f"_{mode}.bin")]
        for mode, name in datasets.items()
        if Path(name).name == name and name.endswith(f"_{mode}.bin")
    }
    if len(stems) != 1 or any(
        name != f"{next(iter(stems))}_{mode}.bin" for mode, name in datasets.items()
    ):
        raise ValueError(f"{project_dir}: spacetime filenames do not share a run name")
    destination = output_dir / f"{stems.pop()}_apparent_horizons.bin"
    if destination.exists() and not force:
        raise FileExistsError(f"{destination} exists. Use --force to overwrite.")
    tables: List[SliceTimes] = []
    for mode, filename in datasets.items():
        path = project_dir.parent / "raytracing_data" / filename
        if path.is_file():
            table = spacetime.read_combined_slice_times(path)
        else:
            raw_directory = project_dir / "raytracing_slices" / mode
            table = [
                (info.output_index, info.simulation_time)
                for info in (
                    spacetime.parse_input_slice_file(source)
                    for source in raw_directory.glob("raytracing_data_t????????.bin")
                )
            ]
            table.sort(key=lambda entry: entry[1])
        if (
            not table
            or len({index for index, _ in table}) != len(table)
            or any(not math.isfinite(time) for _, time in table)
            or any(a[1] >= b[1] for a, b in zip(table, table[1:]))
        ):
            raise ValueError(
                f"{path}: missing slices or invalid spacetime times or output indices"
            )
        tables.append(table)
    times = tables[0]
    if any(table != times for table in tables[1:]):
        raise ValueError(f"{project_dir}: spacetime modes have different slice tables")
    tracks: List[Dict[str, HorizonRow]] = []
    for h in (1, 2, 3):
        path = project_dir / f"BHaHAHA_diagnostics.ah{h}.gp"
        rows: Dict[str, HorizonRow] = {}
        tracks.append(rows)
        try:
            lines = path.read_text(encoding="ascii").splitlines()
        except FileNotFoundError:
            continue
        iteration_times: Dict[int, str] = {}
        for line in lines:
            fields = line.split()
            if not fields or fields[0].startswith("#"):
                continue
            iteration = int(fields[0])
            time_key = f"{float(fields[1]):.3f}"
            x, y, z = map(float, fields[2:5])
            if (
                not all(map(math.isfinite, (float(time_key), x, y, z)))
                or (time_key in rows and rows[time_key][0] != iteration)
                or (
                    iteration in iteration_times
                    and iteration_times[iteration] != time_key
                )
            ):
                raise ValueError(
                    f"{path}: invalid or repeated diagnostic row at t={time_key}"
                )
            rows[time_key] = (iteration, (x, y, z))
            iteration_times[iteration] = time_key
    printed = {f"{time:.3f}": time for _, time in times}
    if len(printed) != len(times):
        raise ValueError(
            f"{project_dir}: spacetime times overlap at BHaHAHA's printed precision"
        )
    unmatched = set().union(*tracks).difference(printed)
    if unmatched:
        raise ValueError(
            f"{project_dir}: no matching spacetime output at t={min(unmatched, key=float)}"
        )
    common_time = min((printed[key] for key in tracks[2]), default=math.inf)
    coverage: List[List[float]] = [[], [], []]
    missing = [0, 0, 0]
    table = bytearray()
    output_dir.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(
        dir=output_dir, prefix=f".{destination.name}.", delete=False
    ) as stream:
        temporary = Path(stream.name)
        try:
            stream.seek(HEADER.size + len(times) * SLICE.size)
            for output_index, time in times:
                offsets = [0, 0, 0]
                for horizon, track in enumerate(tracks):
                    row = track.get(f"{time:.3f}")
                    if row is not None:
                        path = project_dir / f"h.t{row[0]:07d}.ah{horizon + 1}.gp"
                        if not path.is_file():
                            row = None
                    if row is None:
                        if (time >= common_time) == (horizon == 2):
                            missing[horizon] += 1
                        continue

                    offsets[horizon] = stream.tell()
                    rings: List[List[List[float]]] = []
                    points: List[List[float]] = []
                    for line in path.read_text(encoding="ascii").splitlines() + [""]:
                        line = line.strip()
                        if line.startswith("#"):
                            continue
                        if line:
                            points.append([float(value) for value in line.split()])
                        elif points:
                            rings.append(points)
                            points = []
                    if (
                        len(rings) < 2
                        or len(rings[0]) < 3
                        or (len(rings[0]) - 1) % 2
                        or any(len(ring) != len(rings[0]) for ring in rings)
                        or any(len(point) != 3 for ring in rings for point in ring)
                    ):
                        raise ValueError(f"{path}: invalid cell-centered angular grid")
                    xyz = np.asarray(rings)
                    if not np.isfinite(xyz).all():
                        raise ValueError(f"{path}: nonfinite saved Cartesian point")
                    roundoff = 1.0e-9 * float(np.max(np.abs(xyz)))
                    if np.any(np.abs(xyz[:, 0] - xyz[:, -1]) > roundoff):
                        raise ValueError(f"{path}: azimuthal ring does not close")
                    ntheta, nphi = len(rings), len(rings[0]) - 1
                    theta = (np.arange(ntheta)[:, None] + 0.5) * np.pi / ntheta
                    phi = -np.pi + (np.arange(nphi)[None, :] + 0.5) * (2 * np.pi / nphi)
                    direction = np.stack(
                        (
                            np.sin(theta) * np.cos(phi),
                            np.sin(theta) * np.sin(phi),
                            np.broadcast_to(np.cos(theta), (ntheta, nphi)),
                        ),
                        axis=-1,
                    )
                    # Project perpendicular to each radial direction to solve for the common origin.
                    projection = (
                        np.eye(3) - direction[..., :, None] * direction[..., None, :]
                    )
                    xyz = xyz[:, :-1]
                    origin = np.linalg.solve(
                        projection.sum(axis=(0, 1)),
                        np.einsum("ijab,ijb->a", projection, xyz),
                    )
                    delta = xyz - origin
                    radius = np.sum(delta * direction, axis=-1)
                    if np.any(radius <= 0.0) or np.any(
                        np.linalg.norm(delta - radius[..., None] * direction, axis=-1)
                        > roundoff
                    ):
                        raise ValueError(
                            f"{path}: saved points do not define a positive radial grid"
                        )
                    iteration, centroid = row
                    stream.write(
                        SURFACE.pack(
                            iteration,
                            ntheta,
                            nphi,
                            *centroid,
                            *origin,
                            roundoff,
                            radius[0].mean(),
                            radius[-1].mean(),
                        )
                    )
                    stream.write(radius.astype("<f8", copy=False).tobytes())
                    coverage[horizon].append(time)
                table.extend(SLICE.pack(output_index, time, *offsets))
            metadata_offset = stream.tell()
            stream.write(
                json.dumps(
                    {
                        "project_name": example_name,
                        "datasets": datasets,
                        "common_horizon_detection_time": (
                            common_time if tracks[2] else None
                        ),
                        "horizon_time_ranges": [
                            [min(values), max(values)] if values else None
                            for values in coverage
                        ],
                    },
                    sort_keys=True,
                ).encode("utf-8")
            )
            stream.seek(0)
            stream.write(HEADER.pack(MAGIC, len(times), common_time, metadata_offset))
            stream.write(table)
            stream.flush()
            os.fsync(stream.fileno())
            if force:
                temporary.replace(destination)
            else:
                os.link(temporary, destination)
        finally:
            try:
                temporary.unlink()
            except FileNotFoundError:
                # A successful replacement already moved the temporary file.
                pass
    print(f"{destination} (missing required shapes for horizons 1, 2, 3: {missing})")
    return destination


def main(argv: Optional[List[str]] = None) -> None:
    """
    Combine the saved apparent horizon shapes for an evolution.

    :param argv: Command-line arguments, defaulting to the process arguments.
    """
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project-dir", type=Path, required=True)
    parser.add_argument(
        "--example-name",
        choices=("blackhole_spectroscopy", "two_blackholes_collide"),
        required=True,
    )
    parser.add_argument("--output-dir", type=Path)
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args(argv)
    project_dir = args.project_dir.resolve()
    combine(
        project_dir,
        args.example_name,
        args.output_dir or project_dir.parent / "raytracing_data",
        args.force,
    )


if __name__ == "__main__":
    import sys

    if len(sys.argv) > 1:
        main()
    else:
        import doctest

        sys.exit(doctest.testmod().failed)
