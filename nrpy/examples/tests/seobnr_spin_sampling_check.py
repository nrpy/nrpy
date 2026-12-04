"""
Check generated SEOBNRv5 PN spin integration and frequency sampling for P4.

``--run`` generates complete, gridless GCC/GSL products through the public spin
dynamics registrar in fresh processes. ``--sanitizers`` additionally checks
representative products with ASan/UBSan. ``--default-only`` restricts the run to
default mean-axis single-spin, q3, and T2 inputs. With no arguments, only metric
and output-parser doctests run. ``--output-dir DIR`` retains generated sources,
compiler diagnostics, numerical rows, and results.json in a caller-owned empty
directory; otherwise a temporary directory is removed unconditionally.

The reference integrates the same generated RHS in orbital frequency with GSL
RKF45 and independently refines its tolerance. It tests integration and spline
accuracy, not PN coefficients or waveform/NR accuracy. The production RK8PD
trajectory is observed at link time, never independently reproduced. Masses
satisfy M=1, spins satisfy S_A=m_A^2*chi_A, and physical orbital angular momentum
is nu times the returned reduced Eq. (65) vector. Every mean-axis profile,
including unchanged default integration settings, must meet the prospective
1e-7 absolute bound on all sixteen returned components and spin magnitudes.
The requested frequency window is 0.01118 through 0.35. If the original PN
termination leaves any of that window unavailable, the report retains the
measured support and missing fixed frequencies without extrapolation.
The first interval, knots, interior midpoints, and common frequencies are
measured separately. Additional OFFMID queries use each interval's quarter and
three-quarter points. SWITCH queries approach each four-knot stencil change
from both sides at 1e-6 of the adjacent interval width. Only queries within
the analysis window and actual support are used. Worst errors retain their
frequency, component, and interval or central-knot index. These finite samples
do not establish a global error bound or second-derivative continuity. No
Hermite polynomial is duplicated as a reference.
Requested first steps are held fixed during ODE refinement,
but GSL can reject them; the accepted first-interval widths are also reported.
Both exact support endpoints are checked against the observed ODE knots. Mean
sampling must reject out-of-support and nonfinite frequencies with its stated
diagnostic. Generated cleanup releases every spline, accelerator, and PN-slope
allocation, including via an exit handler after intentional rejection.

The projected-attachment checker's run_checked supplies a 180-second
process-group timeout, one OpenMP thread, and a 64-MiB per-file limit. Code
generation is serial; this checker never changes TMPDIR or its parent's cwd or
environment. System GCC/GSL versions are recorded rather than assumed pinned.

Author: NRPy contributors
"""

import json
import math
import os
import re
import shlex
import sys
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

from nrpy.examples.tests.sebobv2_projected_attachment_check import run_checked

Vector = Tuple[float, float, float]
COMPONENT_BOUND = 1e-7
REFERENCE_BOUND = 1e-9
GEOMETRY_BOUND = 5e-14
RHS_BOUND = 5e-12
INITIAL_OMEGA = 0.01118
WINDOW_END = 0.35
FIXED_OMEGA = (
    0.01118,
    0.0112,
    0.0115,
    0.012,
    0.015,
    0.02,
    0.025,
    0.03,
    0.035,
    0.04,
    0.06,
    0.1,
    0.2,
    0.3,
    0.35,
)
# T1 and T2 here name deterministic high-tilt inputs, not external reference data.
CASES: Dict[str, Tuple[float, Vector, Vector]] = {
    "q2": (2.0, (0.35, -0.2, 0.4), (-0.15, 0.3, -0.25)),
    "q3": (3.0, (0.48, 0.16, -0.6), (-0.2, 0.42, 0.1)),
    "T1": (1.0, (0.475, 0.0, -0.8227241335952168), (0.0, 0.475, -0.8227241335952168)),
    "T2": (2.0, (0.7, 0.0, -0.3), (0.0, -0.6, 0.2)),
    "zero": (1.0, (0.0, 0.0, 0.0), (0.0, 0.0, 0.0)),
    "aligned": (3.0, (0.0, 0.0, 0.6), (0.0, 0.0, -0.3)),
    "single": (2.0, (0.5, -0.3, 0.4), (0.0, 0.0, 0.0)),
}
# ODE refinement holds the requested first step fixed; GSL may shorten it.
# Initial-step refinement holds ODE tolerance fixed.
PROFILES: Dict[str, Tuple[bool, float, float, float]] = {
    "raw_default": (False, 1e-12, 1e-11, 5.0),
    "mean_default": (True, 1e-12, 1e-11, 5.0),
    "mean_ode_fine": (True, 1e-14, 1e-13, 5.0),
    "mean_step_fine": (True, 1e-14, 1e-13, 50.0),
}
COMPONENT_NAMES = (
    "chi1_x",
    "chi1_y",
    "chi1_z",
    "chi2_x",
    "chi2_y",
    "chi2_z",
    "lnhat_x",
    "lnhat_y",
    "lnhat_z",
)
SLOPE_NAMES = COMPONENT_NAMES[6:] + COMPONENT_NAMES[:6]
SAMPLE_FIELDS = COMPONENT_NAMES + (
    "L_x",
    "L_y",
    "L_z",
    "chi1_lnhat",
    "chi2_lnhat",
    "chi1_l",
    "chi2_l",
)
QUERY_KINDS = ("KNOT", "MIDPOINT", "FIRST_INTERVAL", "FIXED", "OFFMID", "SWITCH")
QUERY_METRICS = ("knot", "midpoint", "first_interval", "fixed", "offmid", "switch")
LOCATION_METRICS = ("components", "offmid", "switch", "additional")
SPLINES = (
    "chi1_x_spline",
    "chi1_y_spline",
    "chi1_z_spline",
    "chi2_x_spline",
    "chi2_y_spline",
    "chi2_z_spline",
    "lnhat_x",
    "lnhat_y",
    "lnhat_z",
    "L_x",
    "L_y",
    "L_z",
    "chi1_lnhat",
    "chi2_lnhat",
    "chi1_l",
    "chi2_l",
)

HEADER = r"""
#ifndef BHAH_DEFINES_H
#define BHAH_DEFINES_H
#include <math.h>
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <gsl/gsl_errno.h>
#include <gsl/gsl_odeiv2.h>
#include <gsl/gsl_spline.h>
#include "spline_struct.h"
typedef double REAL;
#define NUMVARS_SPIN 10
#define LN_X 0
#define LN_Y 1
#define LN_Z 2
#define CHI1_X 3
#define CHI1_Y 4
#define CHI1_Z 5
#define CHI2_X 6
#define CHI2_Y 7
#define CHI2_Z 8
#define OMEGA_PN 9
@REGISTERED_TYPE@
typedef struct {
  REAL m1, m2, initial_omega, chi1_x, chi1_y, chi1_z, chi2_x, chi2_y, chi2_z;
  REAL omega_spin_min, omega_spin_max;
@SPLINE_FIELDS@
} commondata_struct; // END STRUCT: minimal PN parameters
#endif // BHAH_DEFINES_H
"""

DRIVER = r"""
#include "BHaH_defines.h"
#include "BHaH_function_prototypes.h"
#define MAXK 16384
#define MAXQ (6*MAXK+32)
#define OFFMID 4
#define SWITCH 5
static REAL observed[MAXK][NUMVARS_SPIN];
static size_t observed_count = 0;
static int observing = 0;
typedef struct {
  REAL omega, saved[16];
  size_t knot;
  int kind;
} query; // END STRUCT: bounded frequency queries
static query queries[MAXQ];
static size_t query_count = 0;
static commondata_struct *rejected_parameters = NULL;

/** Reject invalid driver data or nonfinite intermediate quantities. */
static void require(int condition, const char *message) {
  if (!condition) {
    fprintf(stderr, "%s\n", message);
    exit(3);
  } // END IF: failed numerical precondition
} // END FUNCTION: require

/** Check every component before maxima can hide a NaN. */
static void finite_values(const REAL *values, size_t count) {
  for (size_t i = 0; i < count; i++)
    require(isfinite(values[i]), "Nonfinite numerical value");
} // END FUNCTION: finite_values

/** Release PN storage through the generated function and verify cleared pointers. */
static void release_spin(commondata_struct *p) {
  spline_data *series[16] = {@CLEANUP_SPLINE_POINTERS@};
  SEOBNRv5_quasi_precessing_spin_dynamics_free(p);
  for (size_t i = 0; i < 16; i++)
    require(series[i]->spline == NULL && series[i]->acc == NULL, "PN cleanup retained a spline or accelerator");
  require(p->spin_domega == NULL, "PN cleanup retained frequency derivatives");
  SEOBNRv5_quasi_precessing_spin_dynamics_free(p);
  printf("CLEANUP 33\n");
} // END FUNCTION: release_spin

/** Free the static driver parameters when the public sampler rejects a frequency. */
static void rejection_cleanup(void) {
  release_spin(rejected_parameters);
} // END FUNCTION: rejection_cleanup

int __real_gsl_odeiv2_evolve_apply(gsl_odeiv2_evolve *, gsl_odeiv2_control *,
  gsl_odeiv2_step *, const gsl_odeiv2_system *, double *, double, double *, double *);

/** Observe actual accepted production steps without changing their state. */
int __wrap_gsl_odeiv2_evolve_apply(gsl_odeiv2_evolve *e, gsl_odeiv2_control *c,
    gsl_odeiv2_step *s, const gsl_odeiv2_system *sys, double *t, double t1,
    double *h, double *y) {
  const int status = __real_gsl_odeiv2_evolve_apply(e, c, s, sys, t, t1, h, y);
  if (observing && status == GSL_SUCCESS) {
    require(observed_count < MAXK, "Production step observation capacity exceeded");
    finite_values(y, NUMVARS_SPIN);
    memcpy(observed[observed_count++], y, NUMVARS_SPIN*sizeof(REAL));
  } // END IF: accepted production step
  return status;
} // END FUNCTION: __wrap_gsl_odeiv2_evolve_apply

/** Evaluate the public RHS and check its immutable input and finite output. */
static void checked_rhs(commondata_struct *p, const REAL z[10], REAL rates[10]) {
  REAL original[10];
  finite_values(z, 10);
  memcpy(original, z, sizeof(original));
  require(SEOBNRv5_quasi_precessing_spin_equations(0.0, z, rates, p) == GSL_SUCCESS,
          "Generated RHS failed");
  require(memcmp(z, original, sizeof(original)) == 0, "RHS mutated its input");
  finite_values(rates, 10);
} // END FUNCTION: checked_rhs

/** Evaluate d(axis,chi1,chi2)/domega from generated time derivatives. */
static int omega_rhs(REAL omega, const REAL *state, REAL *rates, void *parameters) {
  REAL z[10], dt[10];
  memcpy(z, state, 9*sizeof(REAL));
  z[OMEGA_PN] = omega;
  checked_rhs((commondata_struct *)parameters, z, dt);
  require(dt[OMEGA_PN] > 0.0, "Reference frequency is not increasing");
  for (size_t i = 0; i < 9; i++)
    rates[i] = dt[i]/dt[OMEGA_PN];
  finite_values(rates, 9);
  return GSL_SUCCESS;
} // END FUNCTION: omega_rhs

/** Flatten named sample fields without relying on structure padding. */
static void flatten(const SEOBNRv5_spin_state *s, REAL a[16]) {
  for (size_t i = 0; i < 3; i++) {
    a[i] = s->chi1[i];
    a[i+3] = s->chi2[i];
    a[i+6] = s->lnhat[i];
    a[i+9] = s->L[i];
  } // END LOOP: sample vector components
  a[12] = s->chi1_lnhat;
  a[13] = s->chi2_lnhat;
  a[14] = s->chi1_l;
  a[15] = s->chi2_l;
  finite_values(a, 16);
} // END FUNCTION: flatten

/** Form geometry from a reference ODE state, retaining raw-axis L when selected. */
static void reference_sample(commondata_struct *p, const REAL state[9], REAL omega, REAL a[16]) {
  REAL z[10], L[3];
  memcpy(z, state, 9*sizeof(REAL));
  z[9] = omega;
  const REAL norm = sqrt(z[0]*z[0]+z[1]*z[1]+z[2]*z[2]);
  require(isfinite(norm) && norm > 0.0, "Reference axis is unresolved");
  for (size_t i = 0; i < 3; i++) {
    a[i] = z[i+3];
    a[i+3] = z[i+6];
    a[i+6] = z[i]/norm;
    if (MEAN_AXIS)
      z[i] = a[i+6];
  } // END LOOP: reference vectors
  require(SEOBNRv5_quasi_precessing_spin_angular_momentum(z, L, p) == GSL_SUCCESS,
          "Reference L evaluation failed");
  const REAL Lnorm = sqrt(L[0]*L[0]+L[1]*L[1]+L[2]*L[2]);
  require(isfinite(Lnorm) && Lnorm > 0.0, "Reference L is unresolved");
  for (size_t i = 0; i < 3; i++)
    a[i+9] = L[i];
  for (size_t body = 0; body < 2; body++) {
    a[12+body] = a[3*body]*a[6]+a[3*body+1]*a[7]+a[3*body+2]*a[8];
    a[14+body] = (a[3*body]*L[0]+a[3*body+1]*L[1]+a[3*body+2]*L[2])/Lnorm;
  } // END LOOP: reference projections
  finite_values(a, 16);
} // END FUNCTION: reference_sample

/** Print complete finite arrays at double precision. */
static void print_values(const REAL *a, size_t count) {
  finite_values(a, count);
  for (size_t i = 0; i < count; i++)
    printf(" %.17g", a[i]);
} // END FUNCTION: print_values

/** Print generated point rates for independent Cartesian checks in Python. */
static void point(const char *name, commondata_struct *p, REAL z[10]) {
  REAL f[10], L[3];
  checked_rhs(p, z, f);
  require(SEOBNRv5_quasi_precessing_spin_angular_momentum(z, L, p) == GSL_SUCCESS,
          "Point L evaluation failed");
  printf("P %s %.17g %.17g", name, p->m1, p->m2);
  print_values(z, 10);
  print_values(f, 10);
  print_values(L, 3);
  printf("\n");
} // END FUNCTION: point

/** Exercise a nonzero Eq. (72) input, exchange, proper rotation, and local normalization. */
static void points(void) {
  commondata_struct p = {0};
  p.m1 = 2.0/3.0;
  p.m2 = 1.0/3.0;
  REAL z[10] = {0.36, 0.48, 0.8, 0.35, -0.2, 0.4, -0.15, 0.3, -0.25, 0.015625};
  REAL transformed[10];
  point("base", &p, z);
  memcpy(transformed, z, sizeof(z));
  for (size_t i = 0; i < 3; i++) {
    transformed[i+3] = z[i+6];
    transformed[i+6] = z[i+3];
  } // END LOOP: exchanged dimensionless spins
  p.m1 = 1.0/3.0;
  p.m2 = 2.0/3.0;
  point("exchange", &p, transformed);
  p.m1 = 2.0/3.0;
  p.m2 = 1.0/3.0;
  const REAL R[3][3] = {{-10.0/15, 2.0/15, 11.0/15},
                        {10.0/15, -5.0/15, 10.0/15}, {5.0/15, 14.0/15, 2.0/15}};
  for (size_t vector = 0; vector < 3; vector++) {
    for (size_t i = 0; i < 3; i++) {
      transformed[3*vector+i] = 0.0;
      for (size_t j = 0; j < 3; j++)
        transformed[3*vector+i] += R[i][j]*z[3*vector+j];
    } // END LOOP: rotated components
  } // END LOOP: three physical vectors
  point("rotation", &p, transformed);
  memcpy(transformed, z, sizeof(z));
  for (size_t i = 0; i < 3; i++)
    transformed[i] *= 1.37;
  point("scaled_axis", &p, transformed);
} // END FUNCTION: points

/** Add only frequencies inside the actual spline interval and analysis window. */
static void add_query(REAL omega, int kind, size_t knot, const commondata_struct *p) {
  require(isfinite(omega), "Nonfinite requested frequency");
  if (omega < p->omega_spin_min || omega > p->omega_spin_max || omega > @WINDOW_END@)
    return;
  require(query_count < MAXQ, "Frequency query capacity exceeded");
  queries[query_count].omega = omega;
  queries[query_count].kind = kind;
  queries[query_count++].knot = knot;
} // END FUNCTION: add_query

/** Order reference targets by frequency, retaining repeated targets as separate checks. */
static int compare_query(const void *a, const void *b) {
  const query *left = (const query *)a, *right = (const query *)b;
  if (left->omega != right->omega)
    return left->omega < right->omega ? -1 : 1;
  return left->kind-right->kind;
} // END FUNCTION: compare_query

/** Run one deterministic input through the public integrator and sampler. */
int main(int argc, char **argv) {
  require(argc == 2 || argc == 3, "Expected an input file and optional rejection case");
  FILE *input = fopen(argv[1], "r");
  require(input != NULL, "Cannot open deterministic input");
  REAL data[8];
  for (size_t i = 0; i < 8; i++)
    require(fscanf(input, "%lf", &data[i]) == 1, "Malformed deterministic input");
  char extra;
  require(fscanf(input, " %c", &extra) == EOF, "Extra deterministic input");
  require(fclose(input) == 0, "Cannot close deterministic input");
  finite_values(data, 8);
  require(data[0] > 0 && data[7] > 0, "Nonpositive mass ratio or frequency");
  static commondata_struct p = {0};
  p.m1 = data[0]/(1.0+data[0]);
  p.m2 = 1.0/(1.0+data[0]);
  p.chi1_x = data[1]; p.chi1_y = data[2]; p.chi1_z = data[3];
  p.chi2_x = data[4]; p.chi2_y = data[5]; p.chi2_z = data[6];
  p.initial_omega = data[7];
  REAL initial[10] = {0, 0, 1, data[1], data[2], data[3], data[4], data[5], data[6], data[7]};
  memcpy(observed[0], initial, sizeof(initial));
  observed_count = 1;
  observing = 1;
  SEOBNRv5_quasi_precessing_spin_dynamics(&p);
  observing = 0;
  spline_data *series[16] = {@SPLINE_POINTERS@};
  const size_t n = series[0]->spline->size;
  require(n >= 2 && n <= observed_count && observed_count-n <= 1,
          "Spline knots do not match observed production steps");
  for (size_t i = 0; i < 16; i++) {
    require(series[i]->spline->size == n, "Different PN spline sizes");
    finite_values(series[i]->spline->x, n);
    finite_values(series[i]->spline->y, n);
    for (size_t j = 0; j < n; j++) {
      require(series[i]->spline->x[j] == observed[j][9], "Spline/ODE frequency mismatch");
      if (j > 0)
        require(series[i]->spline->x[j] > series[i]->spline->x[j-1], "Unordered PN frequencies");
    } // END LOOP: every stored frequency
  } // END LOOP: all sixteen finite series
  const REAL *knots = series[0]->spline->x;
  require(p.omega_spin_min == knots[0] && p.omega_spin_max == knots[n-1], "Incorrect spline support");
  require(MEAN_AXIS ? p.spin_domega != NULL : p.spin_domega == NULL, "Incorrect PN derivative allocation selection");
  REAL slope_error[9] = {0};
  if (MEAN_AXIS) {
    finite_values(p.spin_domega, 9*n);
    for (size_t i = 0; i < n; i++) {
      REAL state[10], rates[10];
      for (size_t j = 0; j < 9; j++)
        state[j] = series[j < 3 ? j+6 : j-3]->spline->y[i];
      state[9] = knots[i];
      checked_rhs(&p, state, rates);
      require(rates[9] != 0.0, "Stored PN chirp is not invertible");
      for (size_t j = 0; j < 9; j++) {
        const REAL expected = rates[j]/rates[9];
        const REAL residual = fabs(p.spin_domega[9*i+j]-expected)/(1.0+fabs(expected));
        finite_values(&expected, 1);
        finite_values(&residual, 1);
        slope_error[j] = fmax(slope_error[j], residual);
      } // END LOOP: all nine derivative components in ODE-state order
    } // END LOOP: retained knots including the final interval
  } // END IF: PN-slope Hermite interpolation
  if (argc == 3) {
    require(MEAN_AXIS, "Rejection checks require the mean-axis sampler");
    REAL omega;
    if (strcmp(argv[2], "below") == 0)
      omega = nextafter(knots[0], -INFINITY);
    else if (strcmp(argv[2], "above") == 0)
      omega = nextafter(knots[n-1], INFINITY);
    else if (strcmp(argv[2], "nan") == 0)
      omega = NAN;
    else if (strcmp(argv[2], "positive_infinity") == 0)
      omega = INFINITY;
    else if (strcmp(argv[2], "negative_infinity") == 0)
      omega = -INFINITY;
    else {
      require(0, "Unknown rejection case");
      return 3;
    } // END ELSE: invalid driver argument
    rejected_parameters = &p;
    require(atexit(rejection_cleanup) == 0, "Cannot register rejection cleanup");
    printf("REQUEST %s %.17g %.17g %.17g\n", argv[2], omega, knots[0], knots[n-1]);
    SEOBNRv5_spin_state sample;
    SEOBNRv5_quasi_precessing_spin_sample(&p, omega, &sample);
    fprintf(stderr, "Invalid frequency was accepted\n");
    return 3;
  } // END IF: intentional public sampler rejection
  printf("DOMAIN %zu %zu %.17g %.17g %.17g\n", n, observed_count,
         p.omega_spin_min, p.omega_spin_max, knots[1]-knots[0]);
  points();
  for (size_t endpoint = 0; endpoint < 2; endpoint++) {
    const size_t i = endpoint == 0 ? 0 : n-1;
    SEOBNRv5_spin_state sample;
    REAL actual[16], expected[16];
    SEOBNRv5_quasi_precessing_spin_sample(&p, knots[i], &sample);
    flatten(&sample, actual);
    if (MEAN_AXIS)
      reference_sample(&p, observed[i], knots[i], expected);
    else {
      for (size_t j = 0; j < 16; j++)
        expected[j] = series[j]->spline->y[i];
    } // END ELSE: literal raw knot values at the inclusive endpoints
    printf("E %zu %.17g", endpoint, knots[i]);
    print_values(actual, 16);
    print_values(expected, 16);
    printf("\n");
  } // END LOOP: exact first and last support queries before reversing the cache
  printf("D %d", MEAN_AXIS);
  print_values(slope_error, 9);
  printf("\n");
  for (size_t i = 0; i < n; i++) {
    add_query(knots[i], 0, i, &p);
    if (i+1 < n)
      add_query(0.5*(knots[i]+knots[i+1]), 1, i, &p);
  } // END LOOP: knots and every midpoint in the window
  for (size_t i = 0; i+1 < n; i++) {
    const REAL width = knots[i+1]-knots[i];
    for (size_t quarter = 1; quarter <= 3; quarter += 2)
      add_query(knots[i]+width*quarter/4.0, OFFMID, i, &p);
  } // END LOOP: exactly two off-midpoint candidates per retained interval
  // Consecutive four-knot stencils change at knots 2 through n-3.
  for (size_t i = 2; i+2 < n; i++) {
    const REAL left = knots[i]-1e-6*(knots[i]-knots[i-1]);
    const REAL right = knots[i]+1e-6*(knots[i+1]-knots[i]);
    require(knots[i-1] < left && left < knots[i] && knots[i] < right && right < knots[i+1],
            "Near-switch queries are not resolved on both sides of the knot");
    add_query(left, SWITCH, i, &p);
    add_query(right, SWITCH, i, &p);
  } // END LOOP: exactly two candidates per interior stencil-change knot
  for (size_t i = 1; i < 8; i++)
    add_query(knots[0]+(knots[1]-knots[0])*i/8.0, 2, 0, &p);
  const REAL fixed[] = {@FIXED_OMEGA@};
  for (size_t i = 0; i < sizeof(fixed)/sizeof(fixed[0]); i++)
    add_query(fixed[i], 3, i, &p);
  qsort(queries, query_count, sizeof(query), compare_query);
  gsl_odeiv2_system system = {omega_rhs, NULL, 9, &p};
  gsl_odeiv2_driver *coarse = gsl_odeiv2_driver_alloc_y_new(&system, gsl_odeiv2_step_rkf45, 1e-7, 1e-13, 1e-13);
  gsl_odeiv2_driver *fine = gsl_odeiv2_driver_alloc_y_new(&system, gsl_odeiv2_step_rkf45, 1e-8, 1e-15, 1e-14);
  require(coarse != NULL && fine != NULL, "Reference allocation failed");
  require(gsl_odeiv2_driver_set_nmax(coarse, 1000000) == GSL_SUCCESS &&
          gsl_odeiv2_driver_set_nmax(fine, 1000000) == GSL_SUCCESS, "Reference step cap failed");
  REAL wc = initial[9], wf = initial[9], yc[9], yf[9];
  memcpy(yc, initial, sizeof(yc));
  memcpy(yf, initial, sizeof(yf));
  gsl_interp_accel *independent_acc = gsl_interp_accel_alloc();
  require(independent_acc != NULL, "Independent spline accelerator allocation failed");
  for (size_t i = 0; i < query_count; i++) {
    query *q = &queries[i];
    const REAL w = q->omega;
    require(w >= p.omega_spin_min && w <= p.omega_spin_max, "Query outside spline support");
    SEOBNRv5_spin_state sample;
    SEOBNRv5_quasi_precessing_spin_sample(&p, w, &sample);
    flatten(&sample, q->saved);
    REAL independent[16], rc[16], rf[16], state[10], rates[10], Lstate[3], Lsample[3];
    for (size_t j = 0; j < 16; j++) {
      gsl_interp_accel_reset(independent_acc);
      independent[j] = gsl_spline_eval(series[j]->spline, w, independent_acc);
    } // END LOOP: independent raw spline calls
    if (w > wc)
      require(gsl_odeiv2_driver_apply(coarse, &wc, w, yc) == GSL_SUCCESS, "Coarse RKF45 failed");
    if (w > wf)
      require(gsl_odeiv2_driver_apply(fine, &wf, w, yf) == GSL_SUCCESS, "Fine RKF45 failed");
    reference_sample(&p, yc, w, rc);
    reference_sample(&p, yf, w, rf);
    for (size_t j = 0; j < 3; j++) {
      state[j] = sample.lnhat[j];
      state[j+3] = sample.chi1[j];
      state[j+6] = sample.chi2[j];
    } // END LOOP: same sampled vectors for direct L evaluation
    state[9] = w;
    require(SEOBNRv5_quasi_precessing_spin_angular_momentum(state, Lsample, &p) == GSL_SUCCESS,
            "Sampled-state L evaluation failed");
    if (q->kind == 0)
      memcpy(state, observed[q->knot], sizeof(state));
    checked_rhs(&p, state, rates);
    require(SEOBNRv5_quasi_precessing_spin_angular_momentum(state, Lstate, &p) == GSL_SUCCESS,
            "ODE-state L evaluation failed");
    printf("S %d %zu %.17g", q->kind, q->knot, w);
    print_values(q->saved, 16);
    print_values(independent, 16);
    print_values(rc, 16);
    print_values(rf, 16);
    print_values(state, 10);
    print_values(rates, 10);
    print_values(Lstate, 3);
    print_values(Lsample, 3);
    printf("\n");
  } // END LOOP: all requested frequencies and independently refined references
  REAL order_error = 0.0;
  for (size_t i = query_count; i > 0; i--) {
    for (size_t repeat = 0; repeat < 2; repeat++) {
      SEOBNRv5_spin_state sample;
      REAL values[16];
      SEOBNRv5_quasi_precessing_spin_sample(&p, queries[i-1].omega, &sample);
      flatten(&sample, values);
      for (size_t j = 0; j < 16; j++)
        order_error = fmax(order_error, fabs(values[j]-queries[i-1].saved[j]));
    } // END LOOP: repeated point query
  } // END LOOP: reversed query order
  gsl_interp_accel_free(independent_acc);
  gsl_odeiv2_driver_free(coarse);
  gsl_odeiv2_driver_free(fine);
  release_spin(&p);
  printf("END %zu %.17g\n", query_count, order_error);
  return ferror(stdout) ? 3 : 0;
} // END FUNCTION: main
"""


def finite_max(values: Iterable[float]) -> float:
    """
    Reject every nonfinite value before taking a nonempty maximum.

    :param values: Numerical measurements.
    :return: Finite maximum.
    :raises ValueError: If the input is empty or contains any nonfinite value.

    Doctests:
    >>> finite_max([0.0, 0.25, 0.125])
    0.25
    >>> finite_max([0.0, float('nan')])
    Traceback (most recent call last):
    ...
    ValueError: Empty or nonfinite numerical measurement
    >>> finite_max([])
    Traceback (most recent call last):
    ...
    ValueError: Empty or nonfinite numerical measurement
    """
    measured = list(values)
    if not measured or not all(math.isfinite(value) for value in measured):
        raise ValueError("Empty or nonfinite numerical measurement")
    return max(measured)


def error(actual: Sequence[float], expected: Sequence[float]) -> float:
    """
    Measure absolute component error without masking nonfinite inputs or overflow.

    :param actual: Measured components.
    :param expected: Reference components in the same order.
    :return: Largest absolute difference.
    :raises ValueError: If lengths differ or a component or difference is nonfinite.

    Doctests:
    >>> error([1.0, -0.25], [0.875, -0.25])
    0.125
    >>> error([1.0], [1.0, 2.0])
    Traceback (most recent call last):
    ...
    ValueError: Component counts differ
    >>> error([1e308], [-1e308])
    Traceback (most recent call last):
    ...
    ValueError: Empty or nonfinite numerical measurement
    """
    if len(actual) != len(expected):
        raise ValueError("Component counts differ")
    finite_max(actual)
    finite_max(expected)
    return finite_max(abs(a - b) for a, b in zip(actual, expected))


def dot(left: Sequence[float], right: Sequence[float]) -> float:
    """
    Contract three Cartesian components.

    :param left: First vector.
    :param right: Second vector.
    :return: Euclidean dot product.
    """
    return sum(a * b for a, b in zip(left, right))


def norm(vector: Sequence[float]) -> float:
    """
    Compute a Cartesian vector magnitude.

    :param vector: Vector components.
    :return: Euclidean magnitude.
    """
    return math.sqrt(dot(vector, vector))


@dataclass
class Sample:
    """Finite generated sample and independent integration measurements at one frequency."""

    kind: int
    index: int
    omega: float
    actual: List[float]
    splines: List[float]
    coarse: List[float]
    fine: List[float]
    state: List[float]
    rates: List[float]
    state_L: List[float]
    sample_L: List[float]


def parse_sample(line: str) -> Sample:
    """
    Parse exactly one complete finite row from the compiled checker.

    :param line: A generated S row with identifiers and all numerical comparisons.
    :return: Parsed sample.
    :raises ValueError: If fields are missing, extra, nonfinite, or invalid.

    Doctests:
    >>> parse_sample('S 0 0 0.02 1.0')
    Traceback (most recent call last):
    ...
    ValueError: Malformed generated sample
    >>> row = 'S 2 0 0.02 ' + ' '.join(str(i) for i in range(90))
    >>> sample = parse_sample(row)
    >>> sample.kind, sample.omega, sample.actual[15], sample.coarse[0], sample.fine[-1]
    (2, 0.02, 15.0, 32.0, 63.0)
    >>> sample.state[9], sample.rates[9], sample.sample_L[2]
    (73.0, 83.0, 89.0)
    >>> parse_sample(row.replace('0.02', 'inf'))
    Traceback (most recent call last):
    ...
    ValueError: Empty or nonfinite numerical measurement
    """
    tokens = line.split()
    if len(tokens) != 94 or tokens[0] != "S":
        raise ValueError("Malformed generated sample")
    kind, index = int(tokens[1]), int(tokens[2])
    values = [float(value) for value in tokens[3:]]
    finite_max(values)
    if (
        kind not in range(len(QUERY_KINDS))
        or not 0 <= index < 16384
        or (kind == 3 and index >= len(FIXED_OMEGA))
        or values[0] <= 0
    ):
        raise ValueError("Invalid generated sample identifiers")
    a = values[1:]
    return Sample(
        kind,
        index,
        values[0],
        a[:16],
        a[16:32],
        a[32:48],
        a[48:64],
        a[64:74],
        a[74:84],
        a[84:87],
        a[87:90],
    )


def point_metrics(lines: Sequence[str], mean: bool) -> Dict[str, float]:
    """
    Check compiled point rates against geometric identities and body exchange.

    :param lines: Four P rows, including a known nonzero raw Eq. (72) example.
    :param mean: Select normalized local mean-axis behavior.
    :return: Numerical residuals and the raw normal-component magnitude.
    :raises ValueError: If point records are malformed or nonfinite.
    """
    points: Dict[str, List[float]] = {}
    for line in lines:
        fields = line.split()
        if len(fields) != 27 or fields[0] != "P" or fields[1] in points:
            raise ValueError("Malformed generated point")
        values = [float(value) for value in fields[2:]]
        finite_max(values)
        points[fields[1]] = values
    if set(points) != {"base", "exchange", "rotation", "scaled_axis"}:
        raise ValueError("Incomplete generated point comparisons")
    base = points["base"]
    z, rates, L = base[2:12], base[12:22], base[22:25]
    swapped = points["exchange"][12:]
    expected = rates[:3] + rates[6:9] + rates[3:6] + rates[9:] + L
    rotation = (
        (-10 / 15, 2 / 15, 11 / 15),
        (10 / 15, -5 / 15, 10 / 15),
        (5 / 15, 14 / 15, 2 / 15),
    )
    rotated = [
        dot(row, rates[start : start + 3]) for start in (0, 3, 6) for row in rotation
    ]
    rotated += [rates[9]] + [dot(row, L) for row in rotation]
    # Eq. (72) uses physical S_A=m_A^2 chi_A, not dimensionless chi_A directly.
    m1, m2 = base[:2]
    S1 = [m1 * m1 * x for x in z[3:6]]
    S2 = [m2 * m2 * x for x in z[6:9]]
    cross = [
        S1[(i + 1) % 3] * S2[(i + 2) % 3] - S1[(i + 2) % 3] * S2[(i + 1) % 3]
        for i in range(3)
    ]
    nu, v = m1 * m2, z[9] ** (1 / 3)
    normal = dot(z[:3], rates[:3])
    eq72 = (
        dot(z[:3], cross) / nu * (m1 - m2) * (-(v**9) / 4 + (35 * nu - 54) * v**11 / 96)
    )
    result = {
        "raw_normal_magnitude": abs(normal),
        "eq72_expected_magnitude": abs(eq72),
        "axis_tangency": abs(normal) / max(norm(rates[:3]), 1e-300),
    }
    # Scale each rate/vector separately: O(1) reduced L must not hide a rate error.
    for name, actual, reference in (
        ("exchange", swapped, expected),
        ("rotation", points["rotation"][12:], rotated),
    ):
        result[name] = finite_max(
            error(actual[start:stop], reference[start:stop])
            / finite_max(abs(x) for x in reference[start:stop])
            for start, stop in ((0, 3), (3, 6), (6, 9), (9, 10), (10, 13))
        )
    if mean:
        result["local_axis_normalization"] = error(
            points["scaled_axis"][12:22], rates
        ) / finite_max(abs(x) for x in rates)
    else:
        result["eq72_relative"] = abs(normal - eq72) / abs(eq72)
    return result


def measure_output(
    path: Path, case: str, mean: bool
) -> Tuple[Dict[str, float], Dict[float, List[float]]]:
    """
    Measure sampler geometry, actual ODE knots, and independently refined accuracy.

    :param path: Complete saved numerical output.
    :param case: Deterministic input name.
    :param mean: Generated axis choice.
    :return: Finite measurements and actual samples at shared fixed frequencies.
    :raises ValueError: If rows, coverage, support, or query accounting disagree.
    """
    lines = path.read_text(encoding="ascii").splitlines()
    if len(lines) < 11:
        raise ValueError("Incomplete compiled output")
    header, end = lines[0].split(), lines[-1].split()
    if len(header) != 6 or header[0] != "DOMAIN" or len(end) != 3 or end[0] != "END":
        raise ValueError("Malformed compiled output endpoints")
    if lines[-2] != "CLEANUP 33":
        raise ValueError("Generated PN cleanup did not clear all pointers")
    samples = [parse_sample(line) for line in lines[8:-2]]
    if len(samples) != int(end[1]) or not samples:
        raise ValueError("Compiled sample count mismatch")
    metrics = point_metrics(lines[1:5], mean)
    metrics.update(
        {
            "knots_total": float(header[1]),
            "accepted_steps_plus_initial": float(header[2]),
            "omega_min": float(header[3]),
            "omega_max": float(header[4]),
            "first_interval_width": float(header[5]),
            "queries": float(len(samples)),
            "query_order": float(end[2]),
            "cleanup_null_pointers": 33.0,
        }
    )
    for index, line in enumerate(lines[5:7]):
        fields = line.split()
        if len(fields) != 35 or fields[:2] != ["E", str(index)]:
            raise ValueError("Malformed inclusive endpoint output")
        values = [float(value) for value in fields[2:]]
        finite_max(values)
        if values[0] != metrics["omega_min" if index == 0 else "omega_max"]:
            raise ValueError("Endpoint query did not use the exact support boundary")
        metrics["endpoint_first" if index == 0 else "endpoint_last"] = error(
            values[1:17], values[17:33]
        )
    fields = lines[7].split()
    if len(fields) != 11 or fields[:2] != ["D", str(int(mean))]:
        raise ValueError("Malformed PN frequency derivative output")
    for name, value in zip(SLOPE_NAMES, fields[2:]):
        metrics[f"slope_rhs.{name}"] = float(value)
    q, chi1, chi2 = CASES[case]
    masses = (q / (1 + q), 1 / (1 + q))
    nu = masses[0] * masses[1]
    fixed: Dict[float, List[float]] = {}
    errors: Dict[str, List[float]] = {
        name: []
        for name in (
            "components",
            "spin_components",
            "axis_components",
            "reduced_L",
            "physical_L",
            "projection_lnhat",
            "projection_l",
            "reference_refinement",
            "first_interval",
            "midpoint",
            "knot",
            "fixed",
            "offmid",
            "switch",
            "additional",
            "spin_magnitude",
            "physical_spin_magnitude",
            "axis_norm",
            "projection_geometry",
            "L_geometry",
            "raw_spline",
            "spin_spline",
            "knot_state",
            "knot_L",
            "knot_projections",
            "ode_axis_norm",
            "torque_tangency",
            "mean_rhs_tangency",
            "physical_L_magnitude",
        )
    }
    errors.update({f"component.{name}": [] for name in COMPONENT_NAMES})
    counts = [0] * len(QUERY_KINDS)
    locations: Dict[str, Sample] = {}
    last_omega = metrics["omega_min"]
    for sample in samples:
        a, b = sample.actual, sample.fine
        if (
            not metrics["omega_min"]
            <= last_omega
            <= sample.omega
            <= min(WINDOW_END, metrics["omega_max"])
        ):
            raise ValueError("Unordered or out-of-support sample")
        last_omega = sample.omega
        counts[sample.kind] += 1
        component_error = error(a, b)
        groups: Tuple[str, ...] = ("components", QUERY_METRICS[sample.kind])
        if sample.kind in (4, 5):
            groups += ("additional",)
        for group in groups:
            errors[group].append(component_error)
            if group in LOCATION_METRICS and (
                group not in locations or component_error > metrics[group]
            ):
                metrics[group] = component_error
                locations[group] = sample
        for index, name in enumerate(COMPONENT_NAMES):
            errors[f"component.{name}"].append(abs(a[index] - b[index]))
        for name, start, stop in (
            ("spin_components", 0, 6),
            ("axis_components", 6, 9),
            ("reduced_L", 9, 12),
            ("projection_lnhat", 12, 14),
            ("projection_l", 14, 16),
        ):
            errors[name].append(error(a[start:stop], b[start:stop]))
        errors["physical_L"].append(nu * error(a[9:12], b[9:12]))
        errors["physical_L_magnitude"].append(nu * norm(a[9:12]))
        errors["reference_refinement"].append(error(sample.coarse, b))
        if sample.kind == 3:
            if sample.omega != FIXED_OMEGA[sample.index] or sample.omega in fixed:
                raise ValueError("Incorrect fixed-frequency output")
            fixed[sample.omega] = a
        errors["axis_norm"].append(abs(norm(a[6:9]) - 1))
        projections = [dot(a[start : start + 3], a[6:9]) for start in (0, 3)]
        projections += [
            dot(a[start : start + 3], a[9:12]) / norm(a[9:12]) for start in (0, 3)
        ]
        errors["projection_geometry"].append(error(a[12:16], projections))
        errors["L_geometry"].append(error(a[9:12], sample.sample_L))
        errors["raw_spline"].append(error(a, sample.splines))
        errors["spin_spline"].append(error(a[:6], sample.splines[:6]))
        for body, chi in enumerate((chi1, chi2)):
            magnitude_error = abs(norm(a[3 * body : 3 * body + 3]) - norm(chi))
            errors["spin_magnitude"].append(magnitude_error)
            errors["physical_spin_magnitude"].append(
                masses[body] ** 2 * magnitude_error
            )
        state, rates = sample.state, sample.rates
        for start in (3, 6):
            scale = norm(state[start : start + 3]) * norm(rates[start : start + 3])
            errors["torque_tangency"].append(
                abs(dot(state[start : start + 3], rates[start : start + 3]))
                / max(scale, 1e-300)
            )
        errors["mean_rhs_tangency"].append(
            abs(dot(state[:3], rates[:3]))
            / max(norm(state[:3]) * norm(rates[:3]), 1e-300)
        )
        if sample.kind == 0:
            expected = state[3:9] + [x / norm(state[:3]) for x in state[:3]]
            errors["knot_state"].append(error(a[:9], expected))
            # Mean storage uses the normalized axis; raw storage uses actual ODE L.
            errors["knot_L"].append(
                error(a[9:12], sample.sample_L if mean else sample.state_L)
            )
            errors["knot_projections"].append(error(a[12:16], projections))
            errors["ode_axis_norm"].append(abs(norm(state[:3]) - 1))
    for name, values in errors.items():
        metrics[name] = finite_max(values)
    for group, sample in locations.items():
        component_errors = [abs(a - b) for a, b in zip(sample.actual, sample.fine)]
        component = max(range(len(SAMPLE_FIELDS)), key=component_errors.__getitem__)
        metrics[f"{group}_omega"] = sample.omega
        metrics[f"{group}_component"] = float(component)
        metrics[f"{group}_query_index"] = float(sample.index)
        metrics[f"{group}_query_kind"] = float(sample.kind)
    for name, count in zip(
        ("knots_window", "midpoints_window", "first_interval_queries", "fixed_queries"),
        counts,
    ):
        metrics[name] = float(count)
    metrics["offmid_queries"] = float(counts[4])
    metrics["switch_queries"] = float(counts[5])
    metrics["knots_beyond_window"] = metrics["knots_total"] - counts[0]
    metrics["window_available"] = float(
        metrics["omega_min"] <= INITIAL_OMEGA and metrics["omega_max"] >= WINDOW_END
    )
    supported_fixed = {
        omega
        for omega in FIXED_OMEGA
        if metrics["omega_min"] <= omega <= metrics["omega_max"]
    }
    if (
        counts[2] != 7
        or set(fixed) != supported_fixed
        or counts[0] < 2
        or counts[1] < 1
    ):
        raise ValueError("First interval or available fixed frequencies not covered")
    # Every interval entirely in the window has two quarter queries. Each
    # stencil-change knot with both adjacent knots in the window has two sides.
    for kind, indices in (
        (4, range(counts[0] - 1)),
        (5, range(2, min(counts[0] - 1, int(metrics["knots_total"]) - 2))),
    ):
        for index in indices:
            selected = [s for s in samples if s.kind == kind and s.index == index]
            if len(selected) != 2 or selected[0].omega >= selected[1].omega:
                raise ValueError(
                    f"Incomplete {QUERY_KINDS[kind]} pair at index {index}"
                )
    finite_max(metrics.values())
    return metrics, fixed


def generate(work: Path, profile: str) -> None:
    """
    Emit the public PN functions and a minimal driver in a fresh Python process.

    :param work: Owned output directory.
    :param profile: Generation-time mean-axis, tolerance, and initial-step selection.
    """
    # Lazy imports keep metric doctests independent of symbolic generation.
    # pylint: disable=import-outside-toplevel
    import sympy as sp

    import nrpy.c_function as cfc
    import nrpy.params as par
    from nrpy.infrastructures.BHaH.seobnr.dynamics.SEOBNRv5_quasi_precessing_spin_dynamics import (
        register_CFunction_SEOBNRv5_quasi_precessing_spin_dynamics,
    )
    from nrpy.infrastructures.BHaH.seobnr.utils.handle_gsl_return_status import (
        register_CFunction_handle_gsl_return_status,
    )

    # pylint: enable=import-outside-toplevel

    par.set_parval_from_str("enable_parallel_codegen", False)
    par.set_parval_from_str("parallelization", "openmp")
    mean, atol, rtol, divisor = PROFILES[profile]
    if profile == "raw_default":
        register_CFunction_SEOBNRv5_quasi_precessing_spin_dynamics()
    elif profile == "mean_default":
        register_CFunction_SEOBNRv5_quasi_precessing_spin_dynamics(
            enable_mean_axis=True
        )
    else:
        register_CFunction_SEOBNRv5_quasi_precessing_spin_dynamics(
            enable_mean_axis=mean,
            ode_atol=atol,
            ode_rtol=rtol,
            initial_step_divisor=divisor,
        )
    register_CFunction_handle_gsl_return_status()
    registered_type = str(
        par.glb_extras_dict["BHaH_defines"][
            "nrpy.infrastructures.BHaH.seobnr.dynamics.SEOBNRv5_quasi_precessing_spin_sample"
        ]
    )
    fields = "\n".join(
        f"  {par.glb_code_params_dict[name].cparam_type} {name};"
        for name in (*SPLINES, "spin_domega")
    )
    header = HEADER.replace("@REGISTERED_TYPE@", registered_type).replace(
        "@SPLINE_FIELDS@", fields
    )
    (work / "BHaH_defines.h").write_text(header, encoding="utf-8")
    source = (
        Path(__file__).resolve().parents[2]
        / "infrastructures/BHaH/seobnr/spline_struct.h"
    )
    (work / "spline_struct.h").write_bytes(source.read_bytes())
    (work / "BHaH_function_prototypes.h").write_text(
        "\n".join(
            function.function_prototype for function in cfc.CFunction_dict.values()
        )
        + "\n",
        encoding="utf-8",
    )
    for name, function in cfc.CFunction_dict.items():
        (work / f"{name}.c").write_text(function.full_function, encoding="utf-8")
    driver = DRIVER.replace(
        "@SPLINE_POINTERS@", ", ".join(f"&p.{name}" for name in SPLINES)
    )
    driver = driver.replace(
        "@CLEANUP_SPLINE_POINTERS@", ", ".join(f"&p->{name}" for name in SPLINES)
    )
    driver = driver.replace(
        "@FIXED_OMEGA@", ", ".join(format(w, ".17g") for w in FIXED_OMEGA)
    )
    driver = driver.replace("@WINDOW_END@", format(WINDOW_END, ".17g"))
    (work / "driver.c").write_text(
        f"#define MEAN_AXIS {int(mean)}\n" + driver, encoding="utf-8"
    )
    print(json.dumps({"sympy": sp.__version__}, allow_nan=False))


def bounds(mean: bool) -> Dict[str, float]:
    """
    Supply fixed numerical acceptance bounds before inspecting results.

    :param mean: Apply unit-axis geometry rather than literal raw-spline behavior.
    :return: Upper bounds keyed by measured quantity.
    """
    result = {name: RHS_BOUND for name in ("exchange", "rotation", "torque_tangency")}
    result.update(
        {
            name: GEOMETRY_BOUND
            for name in (
                "knot_state",
                "knot_L",
                "knot_projections",
                "endpoint_first",
                "endpoint_last",
            )
        }
    )
    result.update(
        {
            "query_order": 0.0,
            "reference_refinement": REFERENCE_BOUND,
        }
    )
    if mean:
        result.update({f"slope_rhs.{name}": RHS_BOUND for name in SLOPE_NAMES})
        result.update(
            {
                name: GEOMETRY_BOUND
                for name in ("axis_norm", "projection_geometry", "L_geometry")
            }
        )
        result.update(
            {
                name: RHS_BOUND
                for name in (
                    "local_axis_normalization",
                    "axis_tangency",
                    "mean_rhs_tangency",
                )
            }
        )
        result.update(
            {
                name: COMPONENT_BOUND
                for name in (
                    "components",
                    "spin_magnitude",
                    "offmid",
                    "switch",
                    "additional",
                )
            }
        )
    else:
        result.update(
            {"raw_spline": 0.0, "spin_spline": 0.0, "eq72_relative": RHS_BOUND}
        )
    return result


def refinement_metrics(measured: Dict[str, Dict[str, float]]) -> Dict[str, object]:
    """
    Report separate tolerance and first-step trends on matching cases and frequencies.

    :param measured: Completed profile/case measurements.
    :return: Error sequences, ratios, and monotonicity without hiding roundoff plateaus.
    """
    result: Dict[str, object] = {}
    for case in ("q2", "q3", "single", "T2"):
        for name, profiles in (
            ("ode", ("mean_default", "mean_ode_fine")),
            ("initial_step", ("mean_ode_fine", "mean_step_fine")),
        ):
            keys = [f"{profile}.double.{case}" for profile in profiles]
            if not all(key in measured for key in keys):
                continue
            for metric in (
                "components",
                "first_interval",
                "fixed",
                "knot",
                "midpoint",
                "offmid",
                "switch",
                "additional",
                "first_interval_width",
            ):
                values = [measured[key][metric] for key in keys]
                ratios = [b / max(a, 1e-300) for a, b in zip(values[:-1], values[1:])]
                finite_max(ratios)
                result[f"{case}.{name}.{metric}"] = {
                    "profiles": profiles,
                    "values": values,
                    "fine_over_coarse": ratios,
                    "monotonic": all(b <= a for a, b in zip(values[:-1], values[1:])),
                }
    return result


def check_rejection(
    work: Path,
    executable: Path,
    input_path: Path,
    rejection: str,
    support: Tuple[float, float],
) -> Dict[str, float]:
    """
    Require the public mean sampler's domain diagnostic and generated heap cleanup.

    :param work: Owned directory for rejection output and diagnostics.
    :param executable: Generated mean-axis executable, optionally sanitized.
    :param input_path: Deterministic q3 input already measured at valid frequencies.
    :param rejection: Below, above, NaN, or either signed infinity selection.
    :param support: Independently observed support from the ordinary q3 run.
    :return: Finite support and cleared-pointer measurements after rejection.
    :raises ValueError: If the diagnostic, rejected frequency, or cleanup disagrees.
    """
    prefix = f"{executable.name}.reject.{rejection}"
    output, diagnostic = work / f"{prefix}.out", work / f"{prefix}.err"
    run_checked(
        [
            "env",
            "ASAN_OPTIONS=detect_leaks=1:halt_on_error=1",
            "UBSAN_OPTIONS=halt_on_error=1:print_stacktrace=1",
            str(executable),
            str(input_path),
            rejection,
        ],
        work,
        output,
        diagnostic,
        expected_status=1,
    )
    lines = output.read_text(encoding="ascii").splitlines()
    if len(lines) != 2 or lines[1] != "CLEANUP 33":
        raise ValueError("Rejection did not complete generated PN cleanup")
    fields = lines[0].split()
    if len(fields) != 5 or fields[:2] != ["REQUEST", rejection]:
        raise ValueError("Malformed rejected frequency output")
    omega, low, high = [float(value) for value in fields[2:]]
    finite_max([low, high])
    if not 0 < low < high or (low, high) != support:
        raise ValueError("Rejection support differs from observed production support")
    invalid = {
        "below": math.isfinite(omega) and omega < low,
        "above": math.isfinite(omega) and omega > high,
        "nan": math.isnan(omega),
        "positive_infinity": omega == math.inf,
        "negative_infinity": omega == -math.inf,
    }
    if not invalid[rejection]:
        raise ValueError("Rejection input did not exercise the requested domain error")
    match = re.fullmatch(
        r"Error: in SEOBNRv5_quasi_precessing_spin_sample\(\), omega (\S+) "
        r"is nonfinite or outside PN support \[(\S+), (\S+)\]\n",
        diagnostic.read_text(encoding="ascii"),
    )
    if match is None or match.groups() != tuple(fields[2:]):
        raise ValueError("Missing or incorrect public sampler rejection diagnostic")
    return {"omega_min": low, "omega_max": high, "cleanup_null_pointers": 33.0}


def main(
    sanitizers: bool, output_dir: Optional[Path], default_only: bool = False
) -> int:
    """
    Generate, compile, execute bounded products, and retain all numerical failures.

    :param sanitizers: Also execute representative ASan/UBSan inputs.
    :param output_dir: Caller-owned empty directory, or temporary output when absent.
    :param default_only: Measure default mean-axis single-spin, q3, and T2 first.
    :return: Zero only when all scoped measurements satisfy their fixed bounds.
    """
    measured: Dict[str, Dict[str, float]] = {}
    fixed_samples: Dict[str, Dict[float, List[float]]] = {}
    upper_bounds: Dict[str, Dict[str, float]] = {}
    rejections: Dict[str, Dict[str, float]] = {}
    unavailable: Dict[str, Dict[str, List[float]]] = {}
    failures: List[str] = []
    versions = {"python": sys.version.split()[0]}
    compiler = os.environ.get("CC", "gcc")
    selected_profiles = {
        name: values
        for name, values in PROFILES.items()
        if not default_only or name == "mean_default"
    }
    default_cases = ("single", "q3", "T2") if default_only else tuple(CASES)
    with tempfile.TemporaryDirectory(prefix="seobnr-spin-") as temporary:
        root = Path(temporary) if output_dir is None else output_dir.resolve()
        try:
            root.mkdir(parents=True, exist_ok=True)
            for tool, option in (
                (compiler, "--version"),
                ("gsl-config", "--version"),
                ("clang-format", "--version"),
                ("prlimit", "--version"),
            ):
                run_checked(
                    [tool, option], root, root / "version.out", root / "version.err"
                )
                versions[tool] = (
                    (root / "version.out").read_text(encoding="utf-8").splitlines()[0]
                )
            run_checked(
                ["gsl-config", "--cflags", "--libs"],
                root,
                root / "gsl-flags.out",
                root / "gsl-flags.err",
            )
            gsl_flags = shlex.split(
                (root / "gsl-flags.out").read_text(encoding="utf-8")
            )
            for profile, (mean, _, _, _) in selected_profiles.items():
                work = root / profile
                try:
                    work.mkdir()
                    run_checked(
                        [
                            "env",
                            "PYTHONDONTWRITEBYTECODE=1",
                            "PYTHONHASHSEED=0",
                            "OPENBLAS_NUM_THREADS=1",
                            "MKL_NUM_THREADS=1",
                            f"PYTHONPATH={Path(__file__).resolve().parents[3]}",
                            f"XDG_CACHE_HOME={work / 'cache'}",
                            sys.executable,
                            str(Path(__file__).resolve()),
                            "--generate",
                            str(work),
                            "--profile",
                            profile,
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
                    builds = (
                        (False, True)
                        if sanitizers and profile in ("raw_default", "mean_default")
                        else (False,)
                    )
                    for sanitized in builds:
                        label = "asan_ubsan" if sanitized else "double"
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
                                "-I",
                                str(work),
                                *(str(path) for path in sorted(work.glob("*.c"))),
                                "-Wl,--wrap=gsl_odeiv2_evolve_apply",
                                *gsl_flags,
                                "-lm",
                                "-o",
                                str(executable),
                            ],
                            work,
                            work / f"{label}.compile.out",
                            work / f"{label}.compile.err",
                        )
                        names = (
                            tuple(CASES)
                            if profile
                            in ("raw_default", "mean_default", "mean_ode_fine")
                            else ("q2", "q3", "single", "T2")
                        )
                        if sanitized:
                            names = (
                                ("q2",) if not mean else ("q3", "zero", "single", "T2")
                            )
                        if default_only:
                            names = default_cases
                        for case in names:
                            key = f"{profile}.{label}.{case}"
                            try:
                                q, chi1, chi2 = CASES[case]
                                values = (q, *chi1, *chi2, INITIAL_OMEGA)
                                finite_max(values)
                                input_path = work / f"{case}.in"
                                input_path.write_text(
                                    " ".join(format(value, ".17g") for value in values)
                                    + "\n",
                                    encoding="ascii",
                                )
                                output = work / f"{label}.{case}.out"
                                run_checked(
                                    [
                                        "env",
                                        "ASAN_OPTIONS=detect_leaks=1:halt_on_error=1",
                                        "UBSAN_OPTIONS=halt_on_error=1:print_stacktrace=1",
                                        str(executable),
                                        str(input_path),
                                    ],
                                    work,
                                    output,
                                    work / f"{label}.{case}.err",
                                )
                                metrics, fixed = measure_output(output, case, mean)
                                measured[key], fixed_samples[key] = metrics, fixed
                                if not metrics["window_available"]:
                                    unavailable[key] = {
                                        "requested_window": [INITIAL_OMEGA, WINDOW_END],
                                        "retained_support": [
                                            metrics["omega_min"],
                                            metrics["omega_max"],
                                        ],
                                        "missing_fixed_frequencies": [
                                            omega
                                            for omega in FIXED_OMEGA
                                            if omega not in fixed
                                        ],
                                    }
                                limits = bounds(mean)
                                upper_bounds[key] = limits
                                for name, bound in limits.items():
                                    if metrics[name] > bound:
                                        failures.append(
                                            f"{key}.{name}: {metrics[name]:.17g} > {bound:.17g}"
                                        )
                                if (
                                    not mean
                                    and metrics["raw_normal_magnitude"] <= 1e-12
                                ):
                                    failures.append(
                                        f"{key}: raw Eq. (72) input lost nonzero sensitivity"
                                    )
                                if profile == "mean_default" and case == "q3":
                                    for rejection in (
                                        "below",
                                        "above",
                                        "nan",
                                        "positive_infinity",
                                        "negative_infinity",
                                    ):
                                        rejection_key = f"{profile}.{label}.{rejection}"
                                        try:
                                            rejections[rejection_key] = check_rejection(
                                                work,
                                                executable,
                                                input_path,
                                                rejection,
                                                (
                                                    metrics["omega_min"],
                                                    metrics["omega_max"],
                                                ),
                                            )
                                        except (
                                            RuntimeError,
                                            ValueError,
                                            OSError,
                                        ) as exc:
                                            failures.append(f"{rejection_key}: {exc}")
                            except (RuntimeError, ValueError, OSError) as exc:
                                failures.append(f"{key}: {exc}")
                except (RuntimeError, ValueError, OSError) as exc:
                    failures.append(f"{profile}: {exc}")
        except (RuntimeError, ValueError, OSError) as exc:
            failures.append(str(exc))
        comparison: Dict[str, float] = {}
        for case in CASES:
            raw, mean_key = f"raw_default.double.{case}", f"mean_default.double.{case}"
            if raw in fixed_samples and mean_key in fixed_samples:
                comparison[case] = finite_max(
                    error(fixed_samples[raw][w], fixed_samples[mean_key][w])
                    for w in FIXED_OMEGA
                    if w in fixed_samples[raw] and w in fixed_samples[mean_key]
                )
        report = {
            "validation_layer": "generated-product PN integration and interpolation",
            "passed": not failures and not unavailable,
            "versions": versions,
            "toolchain_scope": "Resolved local tools; system GCC/GSL are not pinned.",
            "component_absolute_bound": COMPONENT_BOUND,
            "mean_interpolation": "Four-knot degree-seven Hermite using PN slopes on retained production ODE knots",
            "default_only": default_only,
            "default_accuracy_passed": all(
                f"mean_default.double.{case}" in measured
                and bool(measured[f"mean_default.double.{case}"]["window_available"])
                and measured[f"mean_default.double.{case}"]["components"]
                <= COMPONENT_BOUND
                and measured[f"mean_default.double.{case}"]["spin_magnitude"]
                <= COMPONENT_BOUND
                for case in default_cases
            ),
            "reference": {
                "method": "GSL RKF45 in omega; generated time RHS divided by omega_dot",
                "coarse_atol_rtol": [1e-13, 1e-13],
                "fine_atol_rtol": [1e-15, 1e-14],
            },
            "profiles": selected_profiles,
            "cases": CASES,
            "fixed_frequencies": FIXED_OMEGA,
            "query_kinds": dict(enumerate(QUERY_KINDS)),
            "additional_query_selection": {
                "OFFMID": "Two per interval at fractions 0.25 and 0.75; index is the left knot.",
                "SWITCH": "Two per stencil-change knot, 1e-6 of each adjacent width away; index is the central knot.",
                "window": [INITIAL_OMEGA, WINDOW_END],
            },
            "metrics": measured,
            "worst_samples": {
                key: {
                    group: {
                        "absolute_error": values[group],
                        "omega": values[f"{group}_omega"],
                        "component": SAMPLE_FIELDS[int(values[f"{group}_component"])],
                        "query_kind": QUERY_KINDS[int(values[f"{group}_query_kind"])],
                        "query_index": int(values[f"{group}_query_index"]),
                    }
                    for group in LOCATION_METRICS
                }
                for key, values in measured.items()
            },
            "upper_bounds": upper_bounds,
            "domain_rejections": rejections,
            "unavailable_windows": unavailable,
            "failures": failures,
            "accuracy_passed": {
                key: bool(values["window_available"])
                and values["components"] <= COMPONENT_BOUND
                and values["spin_magnitude"] <= COMPONENT_BOUND
                for key, values in measured.items()
            },
            "refinement": refinement_metrics(measured),
            "raw_mean_fixed_difference": comparison,
            "resources": {
                "subprocess_timeout_seconds": 180,
                "per_file_bytes": 67108864,
                "threads": 1,
                "max_observed_knots": 16384,
                "max_queries": 98336,
            },
            "output_directory": (
                str(root) if output_dir is not None else "temporary; removed"
            ),
        }
        text = json.dumps(report, indent=2, sort_keys=True, allow_nan=False)
        if output_dir is not None:
            (root / "results.json").write_text(text + "\n", encoding="utf-8")
        print(text)
    return int(bool(failures or unavailable))


if __name__ == "__main__":
    import argparse
    import doctest

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--run",
        action="store_true",
        help="Generate and check compiled PN sampling products.",
    )
    parser.add_argument(
        "--sanitizers",
        action="store_true",
        help="Also run representative ASan/UBSan products.",
    )
    parser.add_argument(
        "--default-only",
        action="store_true",
        help="Measure only default mean-axis single-spin, q3, and T2 inputs.",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        help="Retain numerical output in this caller-owned empty directory.",
    )
    parser.add_argument("--generate", type=Path, help=argparse.SUPPRESS)
    parser.add_argument(
        "--profile",
        choices=tuple(PROFILES),
        default="raw_default",
        help=argparse.SUPPRESS,
    )
    args = parser.parse_args()
    if args.generate is not None:
        generate(args.generate, args.profile)
        sys.exit(0)
    if args.sanitizers and not args.run:
        parser.error("--sanitizers requires --run")
    if args.output_dir is not None and not args.run:
        parser.error("--output-dir requires --run")
    if args.default_only and not args.run:
        parser.error("--default-only requires --run")
    if (
        args.output_dir is not None
        and args.output_dir.exists()
        and any(args.output_dir.iterdir())
    ):
        parser.error("--output-dir must be empty; previous results are retained")
    if args.run:
        sys.exit(main(args.sanitizers, args.output_dir, args.default_only))
    doctest_result = doctest.testmod()
    print(
        f"Doctests: {doctest_result.attempted} attempted, {doctest_result.failed} failed"
    )
    sys.exit(int(bool(doctest_result.failed)))
