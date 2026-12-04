"""
Check generated SEOBNRv5 frames, signed modes, and observer polarizations.

Run ``python seobnr_precessing_frame_check.py --run --sanitizers`` in scoped
generated-product CI. With no arguments, only inexpensive metric doctests run.
Use ``--run --seed-history-only`` for the C3-joined seed-axis regression alone.
Each mode selection is generated in a fresh process through the public
registrars and CFunction output. GCC builds a gridless double-precision product;
no production numerical function is copied into this script.

The independent numerical comparisons use Cartesian complex STF quadrupoles
and 70-digit angular-momentum matrix exponentials, never production Wigner
expressions. Quaternion histories are compared with analytic minimal-rotation
solutions, including their axial phase. Bounds below are prospective acceptance
criteria. A failed comparison is reported without changing its bound.

Subprocesses use the projected-attachment checker's 180-second process-group
timeout, single-thread setting, and 64-MiB per-file limit. Generation, compiler
output, inputs, and executables live in TemporaryDirectory (respecting TMPDIR)
and are unconditionally removed. GNU ld allocation wrappers observe only the
public constructor's workspace. The driver itself uses fixed-size arrays.
Resolved tool versions are printed; results apply to that toolchain, rather
than claiming reproducibility across unpinned system compilers.

Author: NRPy contributors
"""

import cmath
import json
import math
import os
import sys
import tempfile
from dataclasses import dataclass, field, replace
from functools import lru_cache
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

import mpmath as mp  # type: ignore

from nrpy.examples.tests.sebobv2_projected_attachment_check import run_checked

Vector = Tuple[float, float, float]
Quaternion = Tuple[float, float, float, float]
Matrix = List[List[float]]
ComplexMatrix = Tuple[Tuple[complex, ...], ...]
Mode = Tuple[int, int]
DEFAULT_MODES = ((2, 2), (2, 1), (3, 3), (3, 2), (4, 4), (4, 3), (5, 5))
MODE_SELECTIONS: Dict[str, Tuple[Mode, ...]] = {
    "default": DEFAULT_MODES,
    "22": ((2, 2),),
    "reordered": ((3, 3), (2, 0), (2, 1)),
}
FIXED_Q_BOUND = 3e-13
POINT_BOUND = 5e-12
ORTHOGONAL_BOUND = 5e-13
FINE_Q_BOUND = 5e-10
ROUNDOFF_FLOOR = 1e-13
# Four products and three additions in a unit-quaternion dot product, with
# allowance for the measured quaternion normalization error near roundoff.
CONTINUITY_ROUNDOFF = 16 * sys.float_info.epsilon
MAX_N = 257
IDENTITY: Quaternion = (1.0, 0.0, 0.0, 0.0)
OBSERVER = (1.13, 0.47)

DEFINES = r"""
#ifndef BHAH_DEFINES_H
#define BHAH_DEFINES_H
#include <complex.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef double REAL;
typedef double complex COMPLEX;
#endif
"""

DRIVER_HELPERS = r"""
#define MAXN 257
#define MAX_ALLOCS 128
static int tracking = 0;
static size_t attempts = 0, fail_at = SIZE_MAX, live = 0, injected = 0;
static void *allocated[MAX_ALLOCS];
void *__real_malloc(size_t size);
void *__real_calloc(size_t count, size_t size);
void __real_free(void *pointer);

/**
 * Record a successful constructor allocation in the fixed pointer table.
 * @param[in] pointer Allocated memory, or NULL after a failed allocation.
 */
static void remember(void *pointer) {
  if (!tracking || pointer == NULL)
    return;
  for (size_t i = 0; i < MAX_ALLOCS; i++) {
    if (allocated[i] == NULL) {
      allocated[i] = pointer;
      live++;
      return;
    } // END IF: unused allocation slot
  } // END LOOP: allocation slots
  fprintf(stderr, "Allocation tracking capacity exceeded\n");
  exit(3);
} // END FUNCTION: remember

void *__wrap_malloc(size_t size) {
  if (tracking && attempts++ == fail_at) {
    injected++;
    return NULL;
  }
  void *pointer = __real_malloc(size);
  remember(pointer);
  return pointer;
} // END FUNCTION: __wrap_malloc

void *__wrap_calloc(size_t count, size_t size) {
  if (tracking && attempts++ == fail_at) {
    injected++;
    return NULL;
  }
  void *pointer = __real_calloc(count, size);
  remember(pointer);
  return pointer;
} // END FUNCTION: __wrap_calloc

/**
 * Release memory and remove its address from constructor allocation tracking.
 * @param[in,out] pointer Allocation to free, or NULL.
 */
void __wrap_free(void *pointer) {
  if (tracking && pointer != NULL) {
    size_t i = 0;
    while (i < MAX_ALLOCS && allocated[i] != pointer)
      i++;
    if (i == MAX_ALLOCS) {
      fprintf(stderr, "Free of untracked constructor memory\n");
      exit(3);
    } // END IF: constructor freed an untracked pointer
    allocated[i] = NULL;
    live--;
  } // END IF: tracked nonnull free
  __real_free(pointer);
} // END FUNCTION: __wrap_free

/**
 * Exercise empty, singleton, overflow, and every observed allocation failure.
 * @return 0 on success, 3 on a storage-behavior failure.
 */
static int storage_checks(void) {
  REAL times[33], x[33], y[33], z[33], output[4*33], sentinel[4*33];
  const REAL initial[4] = {cos(0.2), 0.0, sin(0.2), 0.0};
  for (size_t i = 0; i < 33; i++) {
    times[i] = 2.0*i/32.0;
    x[i] = sin(0.4)*cos(times[i]);
    y[i] = sin(0.4)*sin(times[i]);
    z[i] = cos(0.4);
  } // END LOOP: cone inputs for workspace exercise
  for (size_t i = 0; i < 4*33; i++)
    sentinel[i] = 1234.0 + i;
  memcpy(output, sentinel, sizeof(output));
  tracking = 1;
  const int empty = SEOBNRv5_coprecessing_frame(0, NULL, NULL, NULL, NULL, NULL, NULL);
  const int overflow = SEOBNRv5_coprecessing_frame(SIZE_MAX, NULL, NULL, NULL, NULL, NULL, output);
  tracking = 0;
  if (empty != 0 || overflow != 1 || attempts != 0 || live != 0 ||
      memcmp(output, sentinel, sizeof(output)) != 0) {
    fprintf(stderr, "Empty/overflow constructor behavior failed\n");
    return 3;
  } // END IF: empty or overflow behavior failed
  printf("EMPTY %d OVERFLOW %d\n", empty, overflow);
  for (size_t n = 1; n <= 33; n += 32) {
    attempts = injected = 0;
    fail_at = SIZE_MAX;
    tracking = 1;
    const int status = SEOBNRv5_coprecessing_frame(n, times, x, y, z, initial, output);
    tracking = 0;
    const size_t count = attempts;
    if (status != 0 || live != 0 || count == 0 || memcmp(output, initial, sizeof(initial)) != 0)
      return 3;
    for (size_t i = 0; i < 4*n; i++)
      if (!isfinite(output[i]))
        return 3;
    for (size_t failure = 0; failure < count; failure++) {
      memcpy(output, sentinel, sizeof(output));
      attempts = injected = 0;
      fail_at = failure;
      tracking = 1;
      const int failed = SEOBNRv5_coprecessing_frame(n, times, x, y, z, initial, output);
      tracking = 0;
      if (failed != 1 || injected != 1 || live != 0 || memcmp(output, sentinel, sizeof(output)) != 0) {
        fprintf(stderr, "n=%zu allocation=%zu status=%d injected=%zu live=%zu unchanged=%d\n",
                n, failure, failed, injected, live, memcmp(output, sentinel, sizeof(output)) == 0);
        return 3;
      } // END IF: failure did not preserve output and release all workspace
    } // END LOOP: every allocation observed on the successful call
    printf("ALLOC %zu %zu %zu\n", n, count, count);
  } // END LOOP: singleton and spline-workspace histories
  return 0;
} // END FUNCTION: storage_checks
"""

DRIVER_BODY = r"""
if (argc == 2 && strcmp(argv[1], "--alloc") == 0)
  return storage_checks();
if (argc != 2)
  return 2;
FILE *input = fopen(argv[1], "r");
if (input == NULL)
  return 2;
size_t n;
REAL J[3], initial[4], theta, phi;
static REAL times[MAXN], x[MAXN], y[MAXN], z[MAXN], q[4*MAXN], hp[MAXN], hx[MAXN];
static COMPLEX hP[NINPUT*MAXN], hI[NOUTPUT*MAXN];
if (fscanf(input, "%zu", &n) != 1 || n > MAXN)
  goto bad_input;
for (size_t i = 0; i < 3; i++)
  if (fscanf(input, "%lf", &J[i]) != 1)
    goto bad_input;
for (size_t i = 0; i < 4; i++)
  if (fscanf(input, "%lf", &initial[i]) != 1)
    goto bad_input;
if (fscanf(input, "%lf %lf", &theta, &phi) != 2)
  goto bad_input;
for (size_t i = 0; i < n; i++) {
  REAL auxiliary_omega;
  if (fscanf(input, "%lf %lf %lf %lf %lf", &times[i], &auxiliary_omega, &x[i], &y[i], &z[i]) != 5)
    goto bad_input;
  // Frequency is a diagnostic label: it never enters the frame constructor.
  for (size_t k = 0; k < NINPUT; k++) {
    REAL real, imaginary;
    if (fscanf(input, "%lf %lf", &real, &imaginary) != 2)
      goto bad_input;
    hP[NINPUT*i+k] = real + I*imaginary;
  } // END LOOP: selected input coefficients
} // END LOOP: prescribed input rows
char extra;
if (fscanf(input, " %c", &extra) != EOF)
  goto bad_input;
if (fclose(input) != 0)
  return 2;
if (SEOBNRv5_coprecessing_frame(n, times, x, y, z, initial, q) != 0) {
  fprintf(stderr, "Constructor failed on deterministic input\n");
  return 3;
} // END IF: constructor failed
REAL B[3][3];
SEOBNRv5_J_frame(J[0], J[1], J[2], B);
SEOBNRv5_coprecessing_rotations(n, J[0], J[1], J[2], q, hP, hI);
SEOBNRv5_observer_strain(n, theta, phi, hI, hp, hx);
printf("N %zu\nB", n);
for (size_t i = 0; i < 3; i++)
  for (size_t j = 0; j < 3; j++)
    printf(" %.17g", B[i][j]);
printf("\n");
for (size_t i = 0; i < n; i++) {
  printf("%zu %.17g", i, times[i]);
  for (size_t k = 0; k < 4; k++)
    printf(" %.17g", q[4*i+k]);
  for (size_t k = 0; k < NOUTPUT; k++)
    printf(" %.17g %.17g", creal(hI[NOUTPUT*i+k]), cimag(hI[NOUTPUT*i+k]));
  printf(" %.17g %.17g\n", hp[i], hx[i]);
} // END LOOP: complete finite-output rows checked by Python
return ferror(stdout) ? 3 : 0;
bad_input:
fclose(input);
fprintf(stderr, "Malformed or oversized deterministic driver input\n");
return 2;
"""


def maximum(values: Iterable[float]) -> float:
    """
    Take a maximum only after rejecting every nonfinite measurement.

    :param values: Nonempty measured errors or magnitudes.
    :return: Finite maximum.
    :raises ValueError: If a measurement is nonfinite or the sequence is empty.

    Doctests:
    >>> maximum([0.0, float("nan")])
    Traceback (most recent call last):
    ...
    ValueError: Nonfinite numerical measurement
    >>> maximum([float("inf"), 0.0])
    Traceback (most recent call last):
    ...
    ValueError: Nonfinite numerical measurement
    """
    measured = list(values)
    if not measured or not all(math.isfinite(value) for value in measured):
        raise ValueError("Nonfinite numerical measurement")
    return max(measured)


def error(actual: Sequence[complex], expected: Sequence[complex]) -> float:
    """
    Measure a finite maximum error scaled by max(1, largest reference magnitude).

    :param actual: Measured components.
    :param expected: Independent reference components in the same order.
    :return: Finite scaled maximum error.
    :raises ValueError: If lengths differ or a component or error is nonfinite.

    Doctests:
    >>> error([1e308], [-1e308])
    Traceback (most recent call last):
    ...
    ValueError: Nonfinite numerical measurement
    """
    if len(actual) != len(expected):
        raise ValueError("Numerical comparison lengths differ")
    maximum(abs(value) for value in actual)
    scale = max(1.0, maximum(abs(value) for value in expected))
    return maximum(abs(a - b) for a, b in zip(actual, expected)) / scale


@dataclass
class Report:
    """Accumulate finite numerical measurements and retain every failed bound."""

    metrics: Dict[str, float] = field(default_factory=dict)
    bounds: Dict[str, float] = field(default_factory=dict)
    failures: List[str] = field(default_factory=list)
    runs: int = 0
    rows: int = 0

    def measure(self, name: str, value: float, bound: Optional[float] = None) -> None:
        """
        Record a maximum and, when supplied, enforce its fixed upper bound.

        :param name: Physical comparison name.
        :param value: Nonnegative measured error.
        :param bound: Prospective upper bound, or None for a diagnostic.
        :raises ValueError: If a measurement or bound is invalid.
        """
        maximum([value])
        if value < 0 or (bound is not None and (not math.isfinite(bound) or bound < 0)):
            raise ValueError("Invalid numerical error or bound")
        self.metrics[name] = max(value, self.metrics.get(name, 0.0))
        if bound is not None:
            self.bounds[name] = bound
            if value > bound:
                self.failures.append(f"{name}: {value:.17g} > {bound:.17g}")


def multiply(left: Matrix, right: Matrix) -> Matrix:
    """
    Multiply Cartesian matrices without symbolic or production rotation code.

    :param left: Left matrix.
    :param right: Right matrix.
    :return: Matrix product.
    """
    return [
        [sum(a * b for a, b in zip(row, col)) for col in zip(*right)] for row in left
    ]


def transpose(matrix: Matrix) -> Matrix:
    """
    Transpose a Cartesian matrix.

    :param matrix: Input matrix.
    :return: Transposed matrix.
    """
    return [list(column) for column in zip(*matrix)]


def qproduct(a: Quaternion, b: Quaternion) -> Quaternion:
    """
    Compose scalar-first active Hamilton rotations.

    :param a: Left rotation.
    :param b: Right rotation.
    :return: Quaternion of the composed rotation.
    """
    w, x, y, z = a
    v, r, s, t = b
    return (
        w * v - x * r - y * s - z * t,
        w * r + x * v + y * t - z * s,
        w * s - x * t + y * v + z * r,
        w * t + x * s - y * r + z * v,
    )


def turn(axis: int, angle: float) -> Quaternion:
    """
    Construct an analytic rotation around a Cartesian axis.

    :param axis: Cartesian index 0, 1, or 2.
    :param angle: Active rotation angle.
    :return: Unit Hamilton quaternion.
    """
    sine = math.sin(angle / 2)
    return (
        math.cos(angle / 2),
        sine if axis == 0 else 0.0,
        sine if axis == 1 else 0.0,
        sine if axis == 2 else 0.0,
    )


def rotation(q: Quaternion) -> Matrix:
    """
    Apply a Hamilton quaternion to the three Cartesian unit vectors.

    :param q: Scalar-first quaternion, without silently renormalizing it.
    :return: Active Cartesian rotation matrix.
    """
    conjugate = (q[0], -q[1], -q[2], -q[3])
    columns = []
    for axis in range(3):
        vector = (0.0, float(axis == 0), float(axis == 1), float(axis == 2))
        columns.append(list(qproduct(qproduct(q, vector), conjugate)[1:]))
    return transpose(columns)


def quaternion(matrix: Matrix) -> Quaternion:
    """
    Recover a rotation quaternion from the largest component of 4*q*q^T.

    :param matrix: Proper Cartesian rotation.
    :return: Unit quaternion with a positive largest component.
    """
    a, b, c = matrix
    trace = a[0] + b[1] + c[2]
    outer = [
        [1 + trace, c[1] - b[2], a[2] - c[0], b[0] - a[1]],
        [c[1] - b[2], 1 + 2 * a[0] - trace, a[1] + b[0], a[2] + c[0]],
        [a[2] - c[0], a[1] + b[0], 1 + 2 * b[1] - trace, b[2] + c[1]],
        [b[0] - a[1], a[2] + c[0], b[2] + c[1], 1 + 2 * c[2] - trace],
    ]
    pivot = max(range(4), key=lambda i: outer[i][i])
    values = outer[pivot]
    norm = math.sqrt(sum(value * value for value in values))
    return values[0] / norm, values[1] / norm, values[2] / norm, values[3] / norm


def basis(angular_momentum: Vector) -> Matrix:
    """
    Independently construct the documented J gauge by two cross products.

    :param angular_momentum: Finite nonzero inertial J.
    :return: Basis columns e1,e2,e3 with the documented seed switch.
    """
    norm = math.sqrt(sum(value * value for value in angular_momentum))
    n = [value / norm for value in angular_momentum]
    e2 = [0.0, n[2], -n[1]] if abs(n[0]) < 0.9 else [-n[2], 0.0, n[0]]
    norm = math.sqrt(sum(value * value for value in e2))
    e2 = [value / norm for value in e2]
    e1 = [
        e2[(i + 1) % 3] * n[(i + 2) % 3] - e2[(i + 2) % 3] * n[(i + 1) % 3]
        for i in range(3)
    ]
    return transpose([e1, e2, n])


def proper_error(matrix: Matrix) -> float:
    """
    Measure both orthogonality and positive unit determinant.

    :param matrix: Measured Cartesian basis or rotation.
    :return: Largest orthogonality or determinant error.
    """
    gram = multiply(transpose(matrix), matrix)
    a, b, c = matrix
    determinant = sum(
        a[i] * (b[(i + 1) % 3] * c[(i + 2) % 3] - b[(i + 2) % 3] * c[(i + 1) % 3])
        for i in range(3)
    )
    return maximum(
        [abs(determinant - 1)]
        + [abs(gram[i][j] - float(i == j)) for i in range(3) for j in range(3)]
    )


@lru_cache(maxsize=128)
def lie_rotation(ell: int, q: Quaternion) -> ComplexMatrix:
    """
    Exponentiate -i*angle*n.L at 70 digits in the m=-ell..ell basis.

    :param ell: Angular-momentum degree.
    :param q: Active rotation quaternion.
    :return: Independent rotation matrix rounded only after exponentiation.
    """
    with mp.workdps(70):
        w, x, y, z = [mp.mpf(value) for value in q]
        length = mp.sqrt(x * x + y * y + z * z)
        size = 2 * ell + 1
        if length == 0:
            result = mp.eye(size)
        else:
            raising = mp.zeros(size)
            for m in range(-ell, ell):
                raising[m + 1 + ell, m + ell] = mp.sqrt(ell * (ell + 1) - m * (m + 1))
            lowering = raising.T
            lx = (raising + lowering) / 2
            ly = (raising - lowering) / (2 * mp.j)
            lz = mp.diag(list(range(-ell, ell + 1)))
            angle = 2 * mp.atan2(length, w)
            result = mp.expm(-mp.j * angle * (x * lx + y * ly + z * lz) / length)
        return tuple(
            tuple(complex(result[i, j]) for j in range(size)) for i in range(size)
        )


def complete_modes(
    modes: Sequence[Mode], values: Sequence[complex]
) -> Dict[Mode, complex]:
    """
    Complete only the coprecessing symmetry, leaving missing inputs zero.

    :param modes: Selected nonnegative input order; an m=0 input is used once.
    :param values: Complex input coefficients.
    :return: Signed coprecessing coefficients.
    """
    result = {
        (ell, m): 0j
        for ell in {mode[0] for mode in modes}
        for m in range(-ell, ell + 1)
    }
    for (ell, m), value in zip(modes, values):
        result[ell, m] = value
        if m != 0:
            result[ell, -m] = (-1) ** ell * value.conjugate()
    return result


def stf_reference(
    source: Dict[Mode, complex], matrix: Matrix, observer: Tuple[float, float]
) -> Tuple[List[complex], complex]:
    """
    Rotate a Cartesian complex STF quadrupole and contract with e_theta-i*e_phi.

    :param source: Signed coprecessing quadrupole coefficients.
    :param matrix: Physical P-to-I rotation.
    :param observer: Inclination and azimuth.
    :return: Full signed inertial quadrupole and h_plus-i*h_cross (no factor 1/2).
    """
    k = math.sqrt(5 / (64 * math.pi))
    k21 = math.sqrt(5 / (16 * math.pi))
    k0 = math.sqrt(15 / (32 * math.pi))
    hm2, hm1, h0, h1, h2 = [source.get((2, m), 0j) for m in range(-2, 3)]
    xx = k * (h2 + hm2) - k0 * h0 / 3
    yy = -k * (h2 + hm2) - k0 * h0 / 3
    xy = 1j * k * (h2 - hm2)
    xz = -k21 * (h1 - hm1) / 2
    yz = -1j * k21 * (h1 + hm1) / 2
    tensor = [[xx, xy, xz], [xy, yy, yz], [xz, yz, 2 * k0 * h0 / 3]]
    rotated = [
        [
            sum(
                matrix[i][a] * tensor[a][b] * matrix[j][b]
                for a in range(3)
                for b in range(3)
            )
            for j in range(3)
        ]
        for i in range(3)
    ]
    full = [
        (rotated[0][0] - rotated[1][1] + 2j * rotated[0][1]) / (4 * k),
        (rotated[0][2] + 1j * rotated[1][2]) / k21,
        3 * rotated[2][2] / (2 * k0),
        (-rotated[0][2] + 1j * rotated[1][2]) / k21,
        (rotated[0][0] - rotated[1][1] - 2j * rotated[0][1]) / (4 * k),
    ]
    theta, phi = observer
    mvector = (
        math.cos(theta) * math.cos(phi) + 1j * math.sin(phi),
        math.cos(theta) * math.sin(phi) - 1j * math.cos(phi),
        -math.sin(theta),
    )
    strain = sum(
        rotated[i][j] * mvector[i] * mvector[j] for i in range(3) for j in range(3)
    )
    return full, strain


@dataclass
class History:
    """Prescribed times, exact P-to-J rotations, and selected source coefficients."""

    times: List[float]
    exact: List[Quaternion]
    angular_momentum: Vector
    amplitudes: List[List[complex]]
    observer: Tuple[float, float] = OBSERVER


@dataclass
class Output:
    """Parsed finite generated-executable output, including bytes for label checks."""

    basis: Matrix
    quaternions: List[Quaternion]
    modes: List[List[complex]]
    strain: List[complex]
    raw: bytes


class Product:
    """Run a bounded generated executable and compare its numerical output."""

    def __init__(
        self,
        work: Path,
        executable: Path,
        modes: Sequence[Mode],
        report: Report,
        prefix: str,
    ) -> None:
        """
        Store the executable and its independently specified input/output orders.

        :param work: Owned temporary directory.
        :param executable: Compiled generated product.
        :param modes: Selected nonnegative coprecessing input order.
        :param report: Shared numerical measurements.
        :param prefix: Configuration label for the JSON report.
        """
        self.work = work
        self.executable = executable
        self.modes = modes
        self.signed = [
            (ell, m)
            for ell in sorted({mode[0] for mode in modes})
            for m in range(-ell, ell + 1)
        ]
        self.report = report
        self.prefix = prefix

    def execute(self, history: History, frequency: int = 0) -> Output:
        """
        Send prescribed rows and require finite, exactly counted output at those times.

        :param history: Deterministic frame and mode samples.
        :param frequency: Choice of the three unused auxiliary-frequency labels.
        :return: Parsed output and original bytes.
        :raises ValueError: If input lengths, output counts, times, or numbers disagree.
        """
        n = len(history.times)
        if (
            not 1 <= n <= MAX_N
            or len(history.exact) != n
            or len(history.amplitudes) != n
        ):
            raise ValueError("Invalid driver input count")
        lines = [
            str(n),
            " ".join(
                format(value, ".17g")
                for value in (
                    *history.angular_momentum,
                    *history.exact[0],
                    *history.observer,
                )
            ),
        ]
        for time, q, amplitudes in zip(
            history.times, history.exact, history.amplitudes
        ):
            if len(amplitudes) != len(self.modes):
                raise ValueError("Invalid driver input mode count")
            omega = (
                0.02,
                0.01 + 0.01 * time,
                0.01 + 0.008 * time + 0.002 * time * time,
            )[frequency]
            axis = [row[2] for row in rotation(q)]
            values = [
                time,
                omega,
                *axis,
                *(value for h in amplitudes for value in (h.real, h.imag)),
            ]
            maximum(abs(value) for value in values)
            lines.append(" ".join(format(value, ".17g") for value in values))
        path = self.work / "input.txt"
        path.write_text("\n".join(lines) + "\n", encoding="utf-8")
        output = self.work / "output.txt"
        run_checked(
            [
                "env",
                "ASAN_OPTIONS=detect_leaks=1:halt_on_error=1",
                "UBSAN_OPTIONS=halt_on_error=1:print_stacktrace=1",
                str(self.executable),
                str(path),
            ],
            self.work,
            output,
            self.work / "run.err",
        )
        raw = output.read_bytes()
        rows = raw.decode("ascii").splitlines()
        if len(rows) != n + 2 or rows[0] != f"N {n}":
            raise ValueError("Generated output count differs from input")
        bvalues = rows[1].split()
        if len(bvalues) != 10 or bvalues[0] != "B":
            raise ValueError("Malformed generated J basis")
        b = [float(value) for value in bvalues[1:]]
        maximum(abs(value) for value in b)
        result = Output([b[0:3], b[3:6], b[6:9]], [], [], [], raw)
        for i, line in enumerate(rows[2:]):
            tokens = line.split()
            if len(tokens) != 8 + 2 * len(self.signed) or tokens[0] != str(i):
                raise ValueError("Malformed or misordered generated row")
            values = [float(value) for value in tokens[1:]]
            maximum(abs(value) for value in values)
            if values[0] != history.times[i]:
                raise ValueError("Generated output changed a requested time")
            result.quaternions.append((values[1], values[2], values[3], values[4]))
            result.modes.append(
                [
                    complex(values[j], values[j + 1])
                    for j in range(5, len(values) - 2, 2)
                ]
            )
            result.strain.append(complex(values[-2], -values[-1]))
        if result.quaternions[0] != history.exact[0]:
            raise ValueError("Constructor changed the supplied initial quaternion")
        self.report.runs += 1
        self.report.rows += n
        return result

    def compare(
        self,
        name: str,
        history: History,
        output: Output,
        quadrupole: bool,
        qbound: Optional[float],
    ) -> float:
        """
        Compare complete rotations, axial phases, signed modes, and polarizations.

        :param name: History label.
        :param history: Analytic frame and selected source modes.
        :param output: Actual executable output.
        :param quadrupole: Use Cartesian STF comparisons on every sample.
        :param qbound: Prospective quaternion bound, if applicable at this resolution.
        :return: Maximum sign-invariant quaternion error.
        """
        report = self.report
        prefix = self.prefix
        expected_b = basis(history.angular_momentum)
        report.measure(
            prefix + "J_basis",
            error(
                [v for row in output.basis for v in row],
                [v for row in expected_b for v in row],
            ),
            ORTHOGONAL_BOUND,
        )
        report.measure(
            prefix + "proper_basis", proper_error(output.basis), ORTHOGONAL_BOUND
        )
        if len(output.quaternions) > 1:
            # These resolved histories have adjacent rotations separated by less
            # than pi. Require dot(q_i,q_{i-1}) >= -16*epsilon: choosing signs
            # independently in the analytic error below must not hide a jump.
            report.measure(
                prefix + name + ".negative_adjacent_dot",
                max(
                    0.0,
                    maximum(
                        -sum(a * b for a, b in zip(left, right))
                        for left, right in zip(
                            output.quaternions[:-1], output.quaternions[1:]
                        )
                    ),
                ),
                CONTINUITY_ROUNDOFF,
            )
        qerrors, rerrors, axial_errors, total_errors = [], [], [], []
        for index, (q, exact, amplitudes) in enumerate(
            zip(output.quaternions, history.exact, history.amplitudes)
        ):
            qerrors.append(
                min(
                    math.sqrt(sum((a - sign * b) ** 2 for a, b in zip(q, exact)))
                    for sign in (-1, 1)
                )
            )
            actual_r = multiply(output.basis, rotation(q))
            exact_r = multiply(expected_b, rotation(exact))
            rerrors.append(
                error(
                    [v for row in actual_r for v in row],
                    [v for row in exact_r for v in row],
                )
            )
            relative = multiply(transpose(rotation(exact)), rotation(q))
            axial_errors.append(
                abs(
                    math.atan2(
                        relative[1][0] - relative[0][1], relative[0][0] + relative[1][1]
                    )
                )
            )
            report.measure(
                prefix + "proper_rotation", proper_error(actual_r), ORTHOGONAL_BOUND
            )
            report.measure(
                prefix + "unit_quaternion",
                abs(sum(value * value for value in q) - 1),
                ORTHOGONAL_BOUND,
            )
            source = complete_modes(self.modes, amplitudes)
            for ell in sorted({mode[0] for mode in self.modes}):
                actual = [
                    h
                    for (degree, _), h in zip(self.signed, output.modes[index])
                    if degree == ell
                ]
                initial = [source[ell, m] for m in range(-ell, ell + 1)]
                report.measure(
                    prefix + "mode_norm",
                    error(
                        [sum(abs(h) ** 2 for h in actual)],
                        [sum(abs(h) ** 2 for h in initial)],
                    ),
                    ORTHOGONAL_BOUND,
                )
            if quadrupole:
                expected, strain = stf_reference(source, actual_r, history.observer)
                expected += [0j] * (len(self.signed) - 5)
                report.measure(
                    prefix + "STF_modes_same_q",
                    error(output.modes[index], expected),
                    POINT_BOUND,
                )
                report.measure(
                    prefix + "STF_strain_same_q",
                    error([output.strain[index]], [strain]),
                    POINT_BOUND,
                )
                exact_modes, exact_strain = stf_reference(
                    source, exact_r, history.observer
                )
                total_errors.append(
                    error(
                        output.modes[index] + [output.strain[index]],
                        exact_modes + [0j] * (len(self.signed) - 5) + [exact_strain],
                    )
                )
            else:
                expected = []
                observer_q = qproduct(
                    turn(2, history.observer[1]), turn(1, history.observer[0])
                )
                strain = 0j
                for ell in sorted({mode[0] for mode in self.modes}):
                    dmatrix = lie_rotation(ell, quaternion(exact_r))
                    source_l = [source[ell, m] for m in range(-ell, ell + 1)]
                    transformed = [
                        sum(d * h for d, h in zip(row, source_l)) for row in dmatrix
                    ]
                    expected.extend(transformed)
                    actual_l = [
                        h
                        for (degree, _), h in zip(self.signed, output.modes[index])
                        if degree == ell
                    ]
                    inverse = [
                        sum(
                            dmatrix[i][j].conjugate() * actual_l[i]
                            for i in range(2 * ell + 1)
                        )
                        for j in range(2 * ell + 1)
                    ]
                    report.measure(
                        prefix + "independent_inverse",
                        error(inverse, source_l),
                        POINT_BOUND,
                    )
                    observer_d = lie_rotation(ell, observer_q)
                    norm = math.sqrt((2 * ell + 1) / (4 * math.pi))
                    strain += sum(
                        h * norm * observer_d[i][ell + 2].conjugate()
                        for i, h in enumerate(transformed)
                    )
                report.measure(
                    prefix + "Lie_signed_modes",
                    error(output.modes[index], expected),
                    POINT_BOUND,
                )
                report.measure(
                    prefix + "Lie_observer",
                    error([output.strain[index]], [strain]),
                    POINT_BOUND,
                )
        qerror = maximum(qerrors)
        report.measure(prefix + name + ".q", qerror, qbound)
        # A quaternion perturbation bounds rotation entries and axial phase by 4*dq.
        report.measure(
            prefix + name + ".rotation",
            maximum(rerrors),
            None if qbound is None else 4 * qbound,
        )
        report.measure(
            prefix + name + ".axial_phase",
            maximum(axial_errors),
            None if qbound is None else 4 * qbound,
        )
        if total_errors:
            # The l=2 rotation and STF contraction amplify dq by less than 32
            # for these prescribed O(1) coefficients and unit observer vectors.
            report.measure(
                prefix + name + ".STF_total",
                maximum(total_errors),
                None if qbound is None else 32 * qbound + POINT_BOUND,
            )
        return qerror


def source_values(
    modes: Sequence[Mode], time: float, quadrupole: bool
) -> List[complex]:
    """
    Supply deterministic complex coefficients with distinct phases and amplitudes.

    :param modes: Selected nonnegative mode order.
    :param time: Prescribed sample time.
    :param quadrupole: Set all degrees above two to zero.
    :return: Selected complex input coefficients.
    """
    return [
        (
            complex(0.0 if m == 0 else 0.31 + 0.07 * i, 0.17 - 0.021 * i)
            * cmath.exp(-0.23j * m * time)
            if not quadrupole or ell == 2
            else 0j
        )
        for i, (ell, m) in enumerate(modes)
    ]


def point_history(
    product: Product,
    physical: Quaternion,
    angular_momentum: Vector,
    values: Optional[List[complex]] = None,
) -> History:
    """
    Express a fixed physical rotation in the independently constructed J gauge.

    :param product: Selected input modes.
    :param physical: Prescribed P-to-I rotation.
    :param angular_momentum: J determining B.
    :param values: Selected coefficients, or deterministic nonzero defaults.
    :return: A singleton history with Q=B^T R and the exact initial quaternion.
    """
    q = quaternion(multiply(transpose(basis(angular_momentum)), rotation(physical)))
    return History(
        [0.0],
        [q],
        angular_momentum,
        [source_values(product.modes, 0.0, False) if values is None else values],
    )


def check_storage(product: Product) -> None:
    """
    Verify measured allocation-failure coverage and bounded driver input handling.

    :param product: Generated executable and report.
    :raises ValueError: If storage results or input-rejection diagnostics disagree.
    """
    work = product.work
    output, diagnostic = work / "storage.out", work / "storage.err"
    run_checked(
        [
            "env",
            "ASAN_OPTIONS=detect_leaks=1:halt_on_error=1",
            "UBSAN_OPTIONS=halt_on_error=1:print_stacktrace=1",
            str(product.executable),
            "--alloc",
        ],
        work,
        output,
        diagnostic,
    )
    lines = output.read_text(encoding="utf-8").splitlines()
    if len(lines) != 3 or lines[0] != "EMPTY 0 OVERFLOW 1":
        raise ValueError("Missing empty/overflow storage results")
    allocations = []
    for n, line in zip((1, 33), lines[1:]):
        tokens = line.split()
        if len(tokens) != 4 or tokens[:2] != ["ALLOC", str(n)]:
            raise ValueError("Malformed allocation-failure results")
        count, failures = int(tokens[2]), int(tokens[3])
        if not 0 < count == failures <= 128:
            raise ValueError("Not every actual constructor allocation was failed")
        allocations.append(count)
        product.report.measure(
            product.prefix + f"n{n}.allocations_failed", float(count)
        )
    if allocations[1] <= allocations[0]:
        raise ValueError("Spline workspace allocations were not exercised")
    bad_input = work / "bad-input.txt"
    for contents in ("258\n", "1\n0 0 1\n", "0\n0 0 1 1 0 0 0 1 .3\nextra\n"):
        bad_input.write_text(contents, encoding="utf-8")
        run_checked(
            [
                "env",
                "ASAN_OPTIONS=detect_leaks=1:halt_on_error=1",
                "UBSAN_OPTIONS=halt_on_error=1:print_stacktrace=1",
                str(product.executable),
                str(bad_input),
            ],
            work,
            output,
            diagnostic,
            expected_status=2,
        )
        if (
            output.read_bytes()
            or diagnostic.read_bytes()
            != b"Malformed or oversized deterministic driver input\n"
        ):
            raise ValueError(
                "Malformed driver input did not produce the required error"
            )
    product.report.measure(product.prefix + "driver_rejections", 3.0)


def check_points(product: Product, small: bool) -> None:
    """
    Check BQ cancellation, source phases, generic signed modes, J charts, and covariance.

    :param product: Generated executable with the selected mode set.
    :param small: Use fewer chart directions and mode-isolation inputs under sanitizers.
    """
    report, prefix = product.report, product.prefix
    generic = qproduct(qproduct(turn(2, 0.39), turn(1, 0.72)), turn(0, -0.33))
    # Step 1: B=Ry(theta), Q=Ry(-theta) gives R=I and n_J=(-.6,0,.8).
    cancellation = point_history(product, IDENTITY, (0.6, 0.0, 0.8))
    cancellation.exact = [turn(1, -math.atan2(0.6, 0.8))]
    cancelled = product.execute(cancellation)
    product.compare("BQ_identity", cancellation, cancelled, False, FIXED_Q_BOUND)
    source = complete_modes(product.modes, cancellation.amplitudes[0])
    report.measure(
        prefix + "BQ_identity_modes",
        error(cancelled.modes[0], [source[mode] for mode in product.signed]),
        POINT_BOUND,
    )
    if (2, 0) in product.modes:
        # Compare directly with the supplied coefficient, independently of the
        # coprecessing completion helper: imaginary m=0 must not be conjugated.
        report.measure(
            prefix + "complex_m0_identity",
            error(
                [cancelled.modes[0][product.signed.index((2, 0))]],
                [cancellation.amplitudes[0][product.modes.index((2, 0))]],
            ),
            POINT_BOUND,
        )
    report.measure(
        prefix + "BQ_identity_axis",
        error([row[2] for row in rotation(cancellation.exact[0])], [-0.6, 0.0, 0.8]),
        ORTHOGONAL_BOUND,
    )
    report.measure(
        prefix + "BQ_identity_rotation",
        error(
            [
                v
                for row in multiply(cancelled.basis, rotation(cancelled.quaternions[0]))
                for v in row
            ],
            [v for row in rotation(IDENTITY) for v in row],
        ),
        ORTHOGONAL_BOUND,
    )

    # Step 2: Nonzero source z phase and noncommuting rotations use every signed m.
    cases = (
        ("source_z_phase", turn(2, 0.47), (0.0, 0.0, 1.0)),
        ("noncommuting", generic, (0.31, -0.47, 0.81)),
        ("other_J", qproduct(turn(0, -0.61), turn(2, 0.28)), (-0.4, 0.7, -0.2)),
    )
    for name, physical, angular_momentum in cases:
        history = point_history(product, physical, angular_momentum)
        output = product.execute(history)
        product.compare(name, history, output, False, FIXED_Q_BOUND)
        if name == "source_z_phase":
            source = complete_modes(product.modes, history.amplitudes[0])
            report.measure(
                prefix + "explicit_z_phase",
                error(
                    output.modes[0],
                    [
                        cmath.exp(-1j * m * 0.47) * source[ell, m]
                        for ell, m in product.signed
                    ],
                ),
                POINT_BOUND,
            )
        q = history.exact[0]
        negated = replace(history, exact=[(-q[0], -q[1], -q[2], -q[3])])
        negative_output = product.execute(negated)
        product.compare(
            name + "_negative_q", negated, negative_output, False, FIXED_Q_BOUND
        )
        report.measure(
            prefix + "q_sign_invariance",
            error(
                negative_output.modes[0] + negative_output.strain,
                output.modes[0] + output.strain,
            ),
            POINT_BOUND,
        )

    # Step 3: Isolated real/imaginary 32 and 43 inputs also exercise every signed output.
    for index, mode in enumerate(product.modes):
        for amplitude in ((0.7 + 0.3j,) if small else (1 + 0j, 1j)):
            values = [0j] * len(product.modes)
            values[index] = amplitude
            history = point_history(product, generic, (0.6, 0.0, 0.8), values)
            output = product.execute(history)
            product.compare(
                f"isolated_{mode[0]}{mode[1]}", history, output, False, FIXED_Q_BOUND
            )

    # Step 4: Closed 20/21/22/33 and highest-weight 44/55 fix observer signs.
    for index, (ell, m) in enumerate(product.modes):
        if (ell, m) not in ((2, 0), (2, 1), (2, 2), (3, 3), (4, 4), (5, 5)):
            continue
        values = [0j] * len(product.modes)
        values[index] = 0.7 + 0.3j
        history = point_history(product, IDENTITY, (0.0, 0.0, 1.0), values)
        output = product.execute(history)
        theta, phi = history.observer
        c, s = math.cos(theta), math.sin(theta)
        if (ell, m) == (2, 0):
            positive, negative = math.sqrt(15 / (32 * math.pi)) * s * s, 0.0
        elif (ell, m) == (2, 1):
            coefficient = math.sqrt(5 / (16 * math.pi))
            positive, negative = coefficient * s * (1 + c), coefficient * s * (1 - c)
        elif ell == 2:
            coefficient = math.sqrt(5 / (64 * math.pi))
            positive, negative = coefficient * (1 + c) ** 2, coefficient * (1 - c) ** 2
        elif ell == 3:
            coefficient = math.sqrt(21 / (128 * math.pi))
            positive, negative = (
                -coefficient * s * (1 + c) ** 2,
                coefficient * s * (1 - c) ** 2,
            )
        else:
            # A single highest-weight monomial; no Wigner factorial sum.
            coefficient = math.sqrt(
                (2 * ell + 1)
                * math.factorial(2 * ell)
                / (4 * math.pi * math.factorial(ell - 2) * math.factorial(ell + 2))
            )
            ch, sh = math.cos(theta / 2), math.sin(theta / 2)
            positive = (-1) ** ell * coefficient * ch ** (ell + 2) * sh ** (ell - 2)
            negative = coefficient * ch ** (ell - 2) * sh ** (ell + 2)
        expected = values[index] * positive * cmath.exp(1j * m * phi) + (
            -1
        ) ** ell * values[index].conjugate() * negative * cmath.exp(-1j * m * phi)
        report.measure(
            prefix + "closed_observer_harmonics",
            error(output.strain, [expected]),
            POINT_BOUND,
        )
        if (ell, m) == (2, 2):
            separation = abs(2 * expected.imag)
            report.measure(prefix + "wrong_cross_sign_separation", separation)
            if separation < 0.05:
                report.failures.append(
                    prefix + "wrong-cross-sign input lost sensitivity"
                )
            report.measure(
                prefix + "cross_sign",
                error([-output.strain[0].imag], [-expected.imag]),
                POINT_BOUND,
            )

    # Step 5: Keep physical R fixed across J gauge changes, including both charts.
    directions: List[Vector] = [
        (
            float(sign * (axis == 0)),
            float(sign * (axis == 1)),
            float(sign * (axis == 2)),
        )
        for axis in range(3)
        for sign in (-1, 1)
    ]
    if not small:
        directions += [
            (x, math.sqrt(1 - x * x), 0.0) for x in (0.99994, 0.999945, 0.99995)
        ]
        directions += [
            (sign * x, 0.0, math.sqrt(1 - x * x))
            for sign in (-1, 1)
            for x in (0.9 - 1e-7, 0.9 + 1e-7)
        ]
    values = source_values(product.modes, 0.0, True)
    reference = product.execute(
        point_history(product, generic, (0.0, 0.0, 1.0), values)
    )
    for direction in directions:
        history = point_history(product, generic, direction, values)
        output = product.execute(history)
        product.compare("J_chart", history, output, True, FIXED_Q_BOUND)
        report.measure(
            prefix + "J_gauge_invariance",
            error(
                output.modes[0] + output.strain, reference.modes[0] + reference.strain
            ),
            POINT_BOUND,
        )
    for theta in (0.0, math.pi):
        history = replace(
            point_history(product, generic, (0.2, -0.4, 0.7)), observer=(theta, 0.63)
        )
        output = product.execute(history)
        product.compare("observer_pole", history, output, False, FIXED_Q_BOUND)

    # Step 6: Rotate source, J, and observer rigidly; account for polarization gauge.
    history = point_history(product, generic, (0.31, -0.47, 0.81))
    output = product.execute(history)
    rigid = rotation(qproduct(turn(0, 0.53), turn(2, -0.41)))
    transformed_j = [
        sum(row[i] * history.angular_momentum[i] for i in range(3)) for row in rigid
    ]
    theta, phi = history.observer
    observer_basis = rotation(qproduct(turn(2, phi), turn(1, theta)))
    moved_observer = multiply(rigid, observer_basis)
    nx, ny, nz = [row[2] for row in moved_observer]
    angles = math.atan2(math.hypot(nx, ny), nz), math.atan2(ny, nx)
    moved_physical = quaternion(multiply(rigid, rotation(generic)))
    moved = replace(
        point_history(
            product,
            moved_physical,
            (transformed_j[0], transformed_j[1], transformed_j[2]),
        ),
        observer=angles,
    )
    moved_output = product.execute(moved)
    product.compare("rigid_covariance", moved, moved_output, False, FIXED_Q_BOUND)
    new_basis = rotation(qproduct(turn(2, angles[1]), turn(1, angles[0])))
    phase = (
        sum(
            complex(new_basis[i][0], -new_basis[i][1])
            * complex(moved_observer[i][0], moved_observer[i][1])
            for i in range(3)
        )
        / 2
    )
    report.measure(
        prefix + "observer_basis_phase", abs(abs(phase) - 1), ORTHOGONAL_BOUND
    )
    report.measure(
        prefix + "source_observer_covariance",
        error(moved_output.strain, [phase * phase * output.strain[0]]),
        POINT_BOUND,
    )


def check_histories(product: Product, small: bool) -> None:
    """
    Compare analytic frame histories on both time grids and measure cone convergence.

    The n=2,3 interpolation path uses zero second derivatives. A fixed axis or
    one meridian stays in a fixed quaternion plane, so this low-order path
    still has exactly zero axial rate. Its sampled frame therefore admits the
    fixed-axis roundoff bound; no high-order cone accuracy is assumed at n<4.

    :param product: Generated executable and numerical report.
    :param small: Use two small grids for representative sanitizer checks.
    """
    report, prefix = product.report, product.prefix
    for n in (2, 3):
        times = [2 * i / (n - 1) for i in range(n)]
        for curve in ("fixed", "meridian"):
            history = History(
                times,
                [
                    qproduct(
                        turn(1, 0.4 if curve == "fixed" else -0.1 + 0.2 * time),
                        turn(2, 0.73),
                    )
                    for time in times
                ],
                (0.32, -0.45, 0.82),
                [source_values(product.modes, time, True) for time in times],
            )
            output = product.execute(history)
            product.compare(f"short.{curve}.n{n}", history, output, True, FIXED_Q_BOUND)
    sizes = (33, 65) if small else (33, 65, 129, 257)
    beta = 0.4
    for nonuniform in (False, True):
        grid = "quadratic" if nonuniform else "uniform"
        for curve in ("fixed", "cone", "north", "south"):
            previous: Optional[float] = None
            for n in sizes:
                times = [
                    2 * (i / (n - 1)) ** (2 if nonuniform else 1) for i in range(n)
                ]
                exact = []
                for time in times:
                    if curve == "fixed":
                        q = qproduct(turn(2, 0.29), turn(1, beta))
                    elif curve == "cone":
                        q = qproduct(
                            qproduct(turn(2, time), turn(1, beta)),
                            turn(2, -time * math.cos(beta)),
                        )
                    else:
                        q = turn(
                            1, (math.pi if curve == "south" else 0.0) - 0.1 + 0.2 * time
                        )
                    exact.append(q)
                history = History(
                    times,
                    exact,
                    (0.32, -0.45, 0.82),
                    [source_values(product.modes, time, True) for time in times],
                )
                output = product.execute(history)
                bound = (
                    FIXED_Q_BOUND
                    if curve == "fixed"
                    else (FINE_Q_BOUND if n == MAX_N else None)
                )
                qerror = product.compare(
                    f"{grid}.{curve}.n{n}", history, output, True, bound
                )
                for frequency in (1, 2):
                    relabeled = product.execute(history, frequency)
                    report.measure(
                        prefix + "frequency_label_byte_mismatch",
                        float(relabeled.raw != output.raw),
                        0.0,
                    )
                if curve == "cone" and previous is not None:
                    report.measure(
                        prefix + f"{grid}.cone.n{n}.quarter_error_ratio",
                        qerror / max(previous / 4, ROUNDOFF_FLOOR),
                        1.0,
                    )
                previous = qerror
                if n != sizes[-1]:
                    continue
                # Gauge and sign changes also cross the constructor's seed branches.
                negative = replace(
                    history, exact=[(-q[0], -q[1], -q[2], -q[3]) for q in exact]
                )
                negative_output = product.execute(negative)
                product.compare(
                    f"{grid}.{curve}.negative_q", negative, negative_output, True, bound
                )
                report.measure(
                    prefix + "history_q_sign_invariance",
                    error(
                        [h for row in negative_output.modes for h in row]
                        + negative_output.strain,
                        [h for row in output.modes for h in row] + output.strain,
                    ),
                    POINT_BOUND,
                )
                gauge = 1.17
                regauged = replace(
                    history,
                    exact=[qproduct(q, turn(2, gauge)) for q in exact],
                    amplitudes=[
                        [
                            h * cmath.exp(1j * m * gauge)
                            for (_, m), h in zip(product.modes, row)
                        ]
                        for row in history.amplitudes
                    ],
                )
                gauge_output = product.execute(regauged)
                product.compare(
                    f"{grid}.{curve}.axial_gauge", regauged, gauge_output, True, bound
                )
                report.measure(
                    prefix + "constant_axial_gauge_covariance",
                    error(
                        [h for row in gauge_output.modes for h in row]
                        + gauge_output.strain,
                        [h for row in output.modes for h in row] + output.strain,
                    ),
                    POINT_BOUND,
                )


def check_seed_history(product: Product) -> None:
    """
    Resolve a C3-joined minimal-rotation history visiting e_z, e_x, and -e_y.

    With s(u)=35u^4-84u^5+70u^6-20u^7, the first half is Ry(pi*s(t)/2)
    and the second is Rz(-pi*s(t-1)/2)*Ry(pi/2). Both angular velocities
    are perpendicular to the instantaneous axis. The first three derivatives
    vanish at the join and endpoints. This exercises a history whose axes
    encounter all Cartesian seed choices, including an antipodal endpoint.

    The finest quaternion bound is 5e-10, as for the cone. Quaternion,
    full-matrix, and axial-phase errors must fall by at least four per halving
    until 1e-13. These bounds are fixed before measuring this new history.

    :param product: Generated executable and numerical report.
    """
    previous: Dict[str, float] = {}
    for n in (33, 65, 129, 257):
        times = [2 * i / (n - 1) for i in range(n)]
        exact = []
        for time in times:
            u = time if time <= 1 else time - 1
            smooth = u**4 * (35 + u * (-84 + u * (70 - 20 * u)))
            angle = math.pi * smooth / 2
            exact.append(
                turn(1, angle)
                if time <= 1
                else qproduct(turn(2, -angle), turn(1, math.pi / 2))
            )
        history = History(
            times,
            exact,
            (0.32, -0.45, 0.82),
            [source_values(product.modes, time, True) for time in times],
        )
        output = product.execute(history)
        name = f"joined_seed.n{n}"
        product.compare(
            name, history, output, True, FINE_Q_BOUND if n == MAX_N else None
        )
        product.report.measure(
            product.prefix + name + ".unit_quaternion",
            maximum(abs(sum(v * v for v in q) - 1) for q in output.quaternions),
            ORTHOGONAL_BOUND,
        )
        for quantity in ("q", "rotation", "axial_phase"):
            value = product.report.metrics[product.prefix + name + "." + quantity]
            if quantity in previous:
                product.report.measure(
                    product.prefix + name + f".{quantity}_quarter_error_ratio",
                    value / max(previous[quantity] / 4, ROUNDOFF_FLOOR),
                    1.0,
                )
            previous[quantity] = value


def generate(work: Path, selection: str) -> None:
    """
    Emit the public functions and an I/O-only driver in a fresh generation process.

    :param work: Parent-owned temporary product directory.
    :param selection: Default seven, 22-only, or reordered complex-m=0 selection.
    """
    # Lazy imports keep no-argument metric doctests independent of code generation.
    # pylint: disable=import-outside-toplevel
    import sympy as sp

    import nrpy.c_function as cfc
    import nrpy.params as par
    from nrpy.infrastructures.BHaH.seobnr.SEOBNRv5_coprecessing_angles import (
        register_CFunction_SEOBNRv5_coprecessing_frame,
    )
    from nrpy.infrastructures.BHaH.seobnr.SEOBNRv5_coprecessing_rotations import (
        register_CFunction_SEOBNRv5_coprecessing_rotations,
        register_CFunction_SEOBNRv5_J_frame,
    )

    # pylint: enable=import-outside-toplevel

    cfc.CFunction_dict.clear()
    par.set_parval_from_str("enable_parallel_codegen", False)
    par.set_parval_from_str("parallelization", "openmp")
    register_CFunction_SEOBNRv5_J_frame()
    register_CFunction_SEOBNRv5_coprecessing_frame()
    modes = MODE_SELECTIONS[selection]
    register_CFunction_SEOBNRv5_coprecessing_rotations(
        modes=None if selection == "default" else list(modes)
    )
    ninput = len(modes)
    noutput = sum(2 * ell + 1 for ell in {mode[0] for mode in modes})
    (work / "BHaH_defines.h").write_text(
        f"#define NINPUT {ninput}\n#define NOUTPUT {noutput}\n" + DEFINES,
        encoding="utf-8",
    )
    cfc.register_CFunction(
        includes=["BHaH_defines.h", "BHaH_function_prototypes.h"],
        prefunc=DRIVER_HELPERS,
        desc="""Read bounded prescribed inputs and print complete numerical outputs.
@param argc Argument count.
@param[in] argv Input filename or --alloc.
@return 0 on success, 2 on malformed input, 3 on a storage or output failure.
""",
        cfunc_type="int",
        name="main",
        params="int argc, char **argv",
        include_CodeParameters_h=False,
        body=DRIVER_BODY,
    )
    (work / "BHaH_function_prototypes.h").write_text(
        "\n".join(
            function.function_prototype for function in cfc.CFunction_dict.values()
        )
        + "\n",
        encoding="utf-8",
    )
    for name, function in cfc.CFunction_dict.items():
        (work / f"{name}.c").write_text(function.full_function, encoding="utf-8")
    print(json.dumps({"sympy": sp.__version__}))


def main(sanitizers: bool, seed_history_only: bool = False) -> int:
    """
    Generate the selected configurations, compile, check numerics, and print JSON.

    :param sanitizers: Also build ASan/UBSan products and run representative inputs.
    :param seed_history_only: Run only the joined history with the 22-only product.
    :return: Zero on complete success, one if any measured requirement fails.
    """
    report = Report()
    versions = {"python": sys.version.split()[0], "mpmath": str(mp.__version__)}
    compiler = os.environ.get("CC", "gcc")
    with tempfile.TemporaryDirectory(prefix="seobnr-frame-") as directory:
        root = Path(directory)
        try:
            for tool in (compiler, "clang-format", "prlimit"):
                run_checked(
                    [tool, "--version"],
                    root,
                    root / "version.out",
                    root / "version.err",
                )
                versions[tool] = (
                    (root / "version.out").read_text(encoding="utf-8").splitlines()[0]
                )
            for selection in (("22",) if seed_history_only else tuple(MODE_SELECTIONS)):
                work = root / selection
                work.mkdir()
                try:
                    run_checked(
                        [
                            "env",
                            "PYTHONDONTWRITEBYTECODE=1",
                            "PYTHONHASHSEED=0",
                            "OPENBLAS_NUM_THREADS=1",
                            "MKL_NUM_THREADS=1",
                            f"PYTHONPATH={Path(__file__).resolve().parents[3]}",
                            f"XDG_CACHE_HOME={work / 'cache'}",
                            f"TMPDIR={work}",
                            sys.executable,
                            str(Path(__file__).resolve()),
                            "--generate",
                            str(work),
                            "--selection",
                            selection,
                        ],
                        work,
                        work / "generate.out",
                        work / "generate.err",
                    )
                    versions["sympy"] = str(
                        json.loads(
                            (work / "generate.out")
                            .read_text(encoding="utf-8")
                            .splitlines()[-1]
                        )["sympy"]
                    )
                    sources = [
                        str(work / f"{name}.c")
                        for name in (
                            "SEOBNRv5_J_frame",
                            "SEOBNRv5_coprecessing_frame",
                            "SEOBNRv5_coprecessing_rotations",
                            "SEOBNRv5_observer_strain",
                            "main",
                        )
                    ]
                    for sanitized in ((False, True) if sanitizers else (False,)):
                        label = "asan_ubsan" if sanitized else "double"
                        prefix = f"{selection}.{label}."
                        executable = work / label
                        flags = (
                            [
                                "-O1",
                                "-fsanitize=address,undefined",
                                "-fno-omit-frame-pointer",
                                "-fno-pie",
                                "-no-pie",
                            ]
                            if sanitized
                            else ["-O2"]
                        )
                        run_checked(
                            [
                                compiler,
                                "-std=gnu99",
                                "-Wall",
                                "-Wextra",
                                *flags,
                                "-fno-builtin-malloc",
                                "-fno-builtin-calloc",
                                "-fno-builtin-free",
                                "-I",
                                str(work),
                                *sources,
                                "-Wl,--wrap=malloc",
                                "-Wl,--wrap=calloc",
                                "-Wl,--wrap=free",
                                "-lm",
                                "-o",
                                str(executable),
                            ],
                            work,
                            work / "compile.out",
                            work / "compile.err",
                        )
                        product = Product(
                            work,
                            executable,
                            MODE_SELECTIONS[selection],
                            report,
                            prefix,
                        )
                        check_seed_history(product)
                        if not seed_history_only:
                            check_storage(product)
                            check_points(product, sanitized)
                            check_histories(product, sanitized)
                except (RuntimeError, ValueError, OSError) as exc:
                    report.failures.append(f"{selection}: {exc}")
        except (RuntimeError, ValueError, OSError) as exc:
            report.failures.append(str(exc))
    print(
        json.dumps(
            {
                "validation_layer": "generated-product numerical and storage behavior",
                "passed": not report.failures,
                "versions": versions,
                "toolchain_scope": "Resolved local tools; unpinned system compilers limit reproducibility to the named run.",
                "runs": report.runs,
                "rows": report.rows,
                "metrics": report.metrics,
                "upper_bounds": report.bounds,
                "failures": report.failures,
            },
            indent=2,
            sort_keys=True,
            allow_nan=False,
        )
    )
    return int(bool(report.failures))


if __name__ == "__main__":
    import argparse
    import doctest

    results = doctest.testmod()
    if results.failed:
        print(f"Doctest failed: {results.failed} of {results.attempted}")
        sys.exit(1)
    parser = argparse.ArgumentParser(
        description="Check generated SEOBNRv5 precessing-frame numerics."
    )
    parser.add_argument(
        "--run",
        action="store_true",
        help="Generate, compile, and check all three mode selections.",
    )
    parser.add_argument(
        "--sanitizers",
        action="store_true",
        help="Also run ASan/UBSan checks; requires --run.",
    )
    parser.add_argument(
        "--seed-history-only",
        action="store_true",
        help="Check only the C3-joined seed-axis history; requires --run.",
    )
    parser.add_argument("--generate", type=Path, help=argparse.SUPPRESS)
    parser.add_argument(
        "--selection",
        choices=tuple(MODE_SELECTIONS),
        default="default",
        help=argparse.SUPPRESS,
    )
    args = parser.parse_args()
    if args.sanitizers and not args.run:
        parser.error("--sanitizers requires --run")
    if args.seed_history_only and not args.run:
        parser.error("--seed-history-only requires --run")
    if args.generate is not None:
        if args.run:
            parser.error("--generate is reserved for the fresh generation subprocess")
        generate(args.generate, args.selection)
    elif args.run:
        sys.exit(main(args.sanitizers, args.seed_history_only))
    else:
        print(f"Doctest passed: All {results.attempted} test(s) passed")
