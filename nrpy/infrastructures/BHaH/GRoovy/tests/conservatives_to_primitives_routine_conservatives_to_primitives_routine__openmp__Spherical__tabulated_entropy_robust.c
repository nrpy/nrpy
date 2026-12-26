#include "BHaH_defines.h"
#include "BHaH_function_prototypes.h"

enum { c2p_table = 1, c2p_entropy = 1, c2p_rank = 1 };

static inline bool c2p_finite_vector(const double v[3]) { return isfinite(v[0]) && isfinite(v[1]) && isfinite(v[2]); }

// Energy and entropy requirements depend on the method.
static inline bool c2p_common_inputs(const ghl_conservative_quantities *c) {
  return isfinite(c->rho) && c->rho > 0 && c2p_finite_vector(c->SD) && (!c2p_table || (isfinite(c->Y_e) && isfinite(c->Y_e / c->rho)));
}

static inline bool c2p_complete_state(const ghl_conservative_quantities *c) {
  return c2p_common_inputs(c) && isfinite(c->tau) && (!c2p_entropy || isfinite(c->entropy));
}

static inline bool c2p_valid_primitives(const ghl_primitive_quantities *p) {
  return isfinite(p->rho) && p->rho > 0 && c2p_finite_vector(p->vU) && isfinite(p->press) && isfinite(p->eps) && isfinite(p->u0) && p->u0 > 0 &&
         (!c2p_entropy || isfinite(p->entropy)) && (!c2p_table || (isfinite(p->Y_e) && isfinite(p->temperature) && p->temperature > 0));
}

// The grid reader leaves eps and u0 unset. GRHayL computes both, using
// (rho, Y_e, T) for a table or (rho, P) for a hybrid or simple EOS.
static inline bool c2p_limit(const ghl_parameters *params, const ghl_eos_parameters *eos, const ghl_metric_quantities *metric,
                             ghl_primitive_quantities *p, bool *speed_limited) {
  if (!isfinite(p->rho) || p->rho <= 0 || !c2p_finite_vector(p->vU))
    return false;
  if (c2p_table) {
    if (!isfinite(p->Y_e) || !isfinite(p->temperature) || p->temperature <= 0)
      return false;
  } else if (!isfinite(p->press)) {
    return false;
  }
  return ghl_enforce_primitive_limits_and_compute_u0(params, eos, metric, p, speed_limited) == ghl_success && c2p_valid_primitives(p);
} // END FUNCTION: c2p_limit

static inline bool c2p_limit_and_convert(const ghl_parameters *params, const ghl_eos_parameters *eos, const ghl_metric_quantities *metric,
                                         const ghl_ADM_aux_quantities *aux, ghl_primitive_quantities *p, bool *speed_limited,
                                         ghl_conservative_quantities *c) {
  if (!c2p_limit(params, eos, metric, p, speed_limited))
    return false;
  ghl_compute_conservs(metric, aux, p, c);
  return c2p_complete_state(c);
} // END FUNCTION: c2p_limit_and_convert

static inline void c2p_atmosphere(const ghl_parameters *params, const ghl_eos_parameters *eos, const ghl_metric_quantities *metric,
                                  const ghl_ADM_aux_quantities *aux, ghl_primitive_quantities *p, bool *speed_limited, ghl_conservative_quantities *c,
                                  const double prescribed_T, const int pass, const int i, const int j, const int k) {
  ghl_set_prims_to_constant_atm(eos, p);
  if (c2p_table && !params->evolve_temp)
    p->temperature = prescribed_T;
  *speed_limited = false;
  if (!c2p_limit_and_convert(params, eos, metric, aux, p, speed_limited, c)) {
    fprintf(stderr, "C2P pass %d failed to initialize atmosphere at (%d,%d,%d)\n", pass, i, j, k);
    exit(EXIT_FAILURE);
  }
} // END FUNCTION: c2p_atmosphere

static inline void c2p_report_change(const char *field, const long double change, const long double reference, const int skipped) {
  printf("  %s L1 change %.3Le, reference %.3Le, skipped nonfinite inputs %d, ", field, change, reference, skipped);
  if (reference == 0)
    printf("relative change undefined (zero reference)\n");
  else if (!isfinite(change) || !isfinite(reference))
    printf("relative change undefined (overflow)\n");
  else
    printf("relative change %.3Le\n", change / reference);
} // END FUNCTION: c2p_report_change

/**
 * Recover TabulatedEntropy primitives from GRHD conservatives using GRHayL.
 * Rank the tabulated energy and entropy solutions by conservative mismatch. At fixed table temperature use only Palenzuela.
 * Finish interior neighbor retries before rewriting conservatives.
 *
 * @param[in] commondata Common simulation data and diagnostics settings.
 * @param[in] params Grid-local runtime parameters.
 * @param[in] ghl_params GRHayL hydrodynamics parameters.
 * @param[in] eos GRHayL equation-of-state parameters.
 * @param[in] xx Reference-metric coordinate arrays.
 * @param[in,out] evol_gfs Conservative gridfunctions.
 * @param[in,out] auxevol_gfs Primitive and auxiliary gridfunctions.
 */
void conservatives_to_primitives_routine__rfm__Spherical(const commondata_struct *restrict commondata, const params_struct *restrict params,
                                                         const ghl_parameters *restrict ghl_params, const ghl_eos_parameters *restrict eos,
                                                         REAL *restrict xx[3], REAL *restrict evol_gfs, REAL *restrict auxevol_gfs) {
#include "set_CodeParameters.h"
  const char *recovery_name = "TabulatedEntropyRobust";

  const int imin = NGHOSTS, imax = Nxx_plus_2NGHOSTS0 - NGHOSTS;
  const int jmin = NGHOSTS, jmax = Nxx_plus_2NGHOSTS1 - NGHOSTS;
  const int kmin = NGHOSTS, kmax = Nxx_plus_2NGHOSTS2 - NGHOSTS;
  const int pointcount = (imax - imin) * (jmax - jmin) * (kmax - kmin);
  if (c2p_table != (eos->eos_type == ghl_eos_tabulated) || c2p_entropy != ghl_params->evolve_entropy) {
    fprintf(stderr, "C2P %s requires matching GRHayL EOS and entropy settings\n", recovery_name);
    exit(EXIT_FAILURE);
  }
  const bool fixed_T = c2p_table && !ghl_params->evolve_temp;

  // At fixed T the two Palenzuela callbacks coincide and Newman inverts for T.
  const ghl_con2prim_id_t methods[] = {ghl_con2prim_id_Palenzuela1D, ghl_con2prim_id_Newman1D, ghl_con2prim_id_Palenzuela1D_entropy,
                                       ghl_con2prim_id_Newman1D_entropy};
  const int nmethods = fixed_T ? 1 : 4;

  // Step 1. Recover only primitives. Separate calls to the GRHayL selectors
  // keep failed-method flags out of the accepted solution.
  int failures = 0, failures_inhoriz = 0, pointcount_inhoriz = 0;
  int velocity_limits = 0, tau_limits = 0, momentum_limits = 0;
  int density_resets = 0, averaged = 0;
  long long calls[5] = {0}, accepted[5] = {0}, nn_calls = 0;
  long long successful_iterations = 0, accepted_iterations = 0;
#pragma omp parallel for reduction(+ : failures, failures_inhoriz, pointcount_inhoriz, velocity_limits, tau_limits, momentum_limits, density_resets, \
                                       averaged, calls, accepted, nn_calls, successful_iterations, accepted_iterations) schedule(static)
  for (int k = kmin; k < kmax; k++) {
    for (int j = jmin; j < jmax; j++) {
      for (int i = imin; i < imax; i++) {

        const int index = IDX3(i, j, k);
        ghl_primitive_quantities prims = {0};
        ghl_conservative_quantities cons_orig = {0};
        ghl_metric_quantities ADM_metric = {0};
        basis_transform_rfm_basis_to_Cartesian(commondata, params, &prims, &cons_orig, &ADM_metric, i, j, k, xx, auxevol_gfs, evol_gfs);
        const double volume = ADM_metric.sqrt_detgamma;
        if (!isfinite(volume) || volume <= 0 || !isfinite(1.0 / volume) || !isfinite(ADM_metric.lapse) || ADM_metric.lapse <= 0 ||
            !isfinite(ADM_metric.lapseinv2) || !c2p_finite_vector(ADM_metric.betaU)) {
          fprintf(stderr, "C2P found invalid ADM geometry at (%d,%d,%d)\n", i, j, k);
          exit(EXIT_FAILURE);
        }
        const double prescribed_T = prims.temperature;
        if (fixed_T && (!isfinite(prescribed_T) || prescribed_T <= 0 || prescribed_T < eos->T_min || prescribed_T > eos->T_max)) {
          fprintf(stderr, "C2P prescribed temperature %.17g outside EOS domain at (%d,%d,%d)\n", prescribed_T, i, j, k);
          exit(EXIT_FAILURE);
        }
        ghl_ADM_aux_quantities metric_aux = {0};
        ghl_compute_ADM_auxiliaries(&ADM_metric, &metric_aux);

        const bool in_horizon = volume > ghl_params->psi6threshold;
        pointcount_inhoriz += in_horizon;
        const bool reset_density = isfinite(cons_orig.rho) && cons_orig.rho <= 0;
        const ghl_primitive_quantities grid_guess = prims;
        ghl_con2prim_diagnostics selected = {0};
        ghl_initialize_diagnostics(&selected);
        int winner = -1;
        double best_score = 0;

        ghl_conservative_quantities mean = {0};
        int n_avg = 0;
        // Weight zero uses the original state. Try the same methods at each
        // increasing neighbor weight, then Font on the original hybrid state.
        const int last = eos->eos_type == ghl_eos_hybrid ? 5 : 4;
        for (int weight = 0; !reset_density && winner < 0 && weight <= last; ++weight) {
          ghl_conservative_quantities target = cons_orig;
          if (weight == 1) {
            averaged++;
            for (int ka = NRPYMAX(kmin, k - 1); ka < NRPYMIN(kmax, k + 2); ++ka) {
              for (int ja = NRPYMAX(jmin, j - 1); ja < NRPYMIN(jmax, j + 2); ++ja) {
                for (int ia = NRPYMAX(imin, i - 1); ia < NRPYMIN(imax, i + 2); ++ia) {
                  if (ia == i && ja == j && ka == k)
                    continue;
                  ghl_conservative_quantities neighbor = {0};
                  ghl_metric_quantities metric = {0};
                  basis_transform_rfm_basis_to_Cartesian__read_cons_only(commondata, params, &neighbor, &metric, ia, ja, ka, xx, auxevol_gfs,
                                                                         evol_gfs);
                  // Average complete densitized Cartesian states. All methods
                  // compare to the same target at the center volume.
                  if (!c2p_complete_state(&neighbor) || !isfinite(metric.sqrt_detgamma) || metric.sqrt_detgamma <= 0)
                    continue;
                  mean.rho += neighbor.rho;
                  mean.tau += neighbor.tau;
                  mean.SD[0] += neighbor.SD[0];
                  mean.SD[1] += neighbor.SD[1];
                  mean.SD[2] += neighbor.SD[2];
                  mean.Y_e += neighbor.Y_e;
                  mean.entropy += neighbor.entropy;

                  n_avg++;
                } // END LOOP: for ia over neighboring cells
              } // END LOOP: for ja over neighboring rows
            } // END LOOP: for ka over neighboring planes
            if (n_avg > 0 && c2p_complete_state(&mean)) {
              mean.rho /= n_avg;
              mean.tau /= n_avg;
              mean.SD[0] /= n_avg;
              mean.SD[1] /= n_avg;
              mean.SD[2] /= n_avg;
              mean.Y_e /= n_avg;
              mean.entropy /= n_avg;

            } // END IF: normalize valid neighbor sum
            else {
              n_avg = 0;
            }
          } // END IF: accumulate neighbors on first retry
          if (weight >= 1 && weight <= 4) {
            if (!n_avg || !c2p_complete_state(&mean))
              continue;
            // Assign the pure mean directly so that zero never multiplies NaN.
            target = mean;
            if (weight < 4) {
              if (!c2p_common_inputs(&cons_orig))
                continue;
              const double w = 0.25 * weight;
              target.rho = w * mean.rho + (1 - w) * cons_orig.rho;
              target.tau = w * mean.tau + (1 - w) * cons_orig.tau;
              target.SD[0] = w * mean.SD[0] + (1 - w) * cons_orig.SD[0];
              target.SD[1] = w * mean.SD[1] + (1 - w) * cons_orig.SD[1];
              target.SD[2] = w * mean.SD[2] + (1 - w) * cons_orig.SD[2];
              target.Y_e = w * mean.Y_e + (1 - w) * cons_orig.Y_e;
              target.entropy = w * mean.entropy + (1 - w) * cons_orig.entropy;

            } // END IF: blend center and neighbor mean
          } // END IF: retry with averaged conservatives
          if (!c2p_common_inputs(&target))
            continue;

          ghl_con2prim_diagnostics limits = {0};
          ghl_initialize_diagnostics(&limits);
          ghl_conservative_quantities local = target, undens = {0};
          if (!c2p_table)
            ghl_apply_conservative_limits(ghl_params, eos, &ADM_metric, &grid_guess, &local, &limits);
          ghl_undensitize_conservatives(volume, &local, &undens);
          if (!c2p_common_inputs(&undens) || !isfinite(1.0 / undens.rho))
            continue;

          // Always start with a fresh copy. Even an atmosphere guess must
          // use the composition transported by this particular blend.
          const double Ye = c2p_table ? ghl_clamp(undens.Y_e / undens.rho, eos->Y_e_min, eos->Y_e_max) : 0;
          ghl_primitive_quantities guess = grid_guess;
          if (!c2p_rank && !fixed_T && ghl_params->calc_prim_guess && (!c2p_table || isfinite(undens.tau)))
            ghl_guess_primitives(ghl_params, eos, &ADM_metric, &undens, &guess);
          if (c2p_table)
            guess.Y_e = Ye;
          if (fixed_T)
            guess.temperature = prescribed_T;
          bool guess_limited = false;
          if (!c2p_limit(ghl_params, eos, &ADM_metric, &guess, &guess_limited)) {
            ghl_set_prims_to_constant_atm(eos, &guess);
            if (c2p_table)
              guess.Y_e = Ye;
            if (fixed_T)
              guess.temperature = prescribed_T;
            guess_limited = false;
            if (!c2p_limit(ghl_params, eos, &ADM_metric, &guess, &guess_limited))
              continue;
          } // END IF: replace invalid guess with atmosphere

          const bool font_retry = weight == 5;
          const bool try_nn = c2p_table && !c2p_rank && !fixed_T && isfinite(undens.tau) && eos->enable_neural_net_c2p;
          for (int m = font_retry ? 4 : 0; m < (font_retry ? 5 : nmethods); ++m) {
            const ghl_con2prim_id_t method = font_retry ? ghl_con2prim_id_Font1D : methods[m];
            const bool palenzuela_entropy = method == ghl_con2prim_id_Palenzuela1D_entropy;
            if (fixed_T) {
              // Both Palenzuela variants use the prescribed temperature directly.
              if (method != ghl_con2prim_id_Palenzuela1D && !palenzuela_entropy)
                continue;
            } else {
              const bool entropy_only = palenzuela_entropy || method == ghl_con2prim_id_Noble1D_entropy || method == ghl_con2prim_id_Noble1D_entropy2;
              // Newman entropy uses both tau and entropy. Font uses neither.
              if ((entropy_only || method == ghl_con2prim_id_Newman1D_entropy) &&
                  (!c2p_entropy || !isfinite(undens.entropy) || (c2p_table && !isfinite(undens.entropy / undens.rho))))
                continue;
              if (!entropy_only && method != ghl_con2prim_id_Font1D && !isfinite(undens.tau))
                continue;
            } // END ELSE: check method-specific conservative inputs
            for (int use_nn = 0; use_nn <= (int)try_nn; ++use_nn) {
              ghl_primitive_quantities candidate = guess;
              if (use_nn) {
                ghl_c2p_nn_guess_primitives(ghl_params, eos, &ADM_metric, &undens, &candidate);
                candidate.Y_e = Ye;
                guess_limited = false;
                if (!c2p_limit(ghl_params, eos, &ADM_metric, &candidate, &guess_limited))
                  continue;
                nn_calls++;
              } // END IF: neural network primitive guess
              ghl_con2prim_diagnostics diag = limits;
              calls[m]++;
              const ghl_error_codes_t error = ghl_con2prim_tabulated_select_method(

                  method, ghl_params, eos, &ADM_metric, &metric_aux, &undens, &candidate, &diag);
              if (error != ghl_success)
                continue;
              // GRHayL only defines n_iter on successful solves.
              successful_iterations += diag.n_iter;
              ghl_conservative_quantities rebuilt = {0};
              if (!c2p_valid_primitives(&candidate) || (fixed_T && candidate.temperature != prescribed_T) ||
                  !c2p_limit_and_convert(ghl_params, eos, &ADM_metric, &metric_aux, &candidate, &diag.speed_limited, &rebuilt))
                continue;

              // Compare densitized electron density and energy in code units.
              // Both scales have a 1e-100 floor. Entropy can change at shocks.
              // Without a finite energy target, rank by electron density alone.
              double score = fabs(rebuilt.Y_e - target.Y_e) / fmax(fabs(target.Y_e), 1e-100);
              if (isfinite(target.tau))
                score += fabs(rebuilt.tau - target.tau) / fmax(fabs(target.tau), 1e-100);
              if (!isfinite(score) || (winner >= 0 && score >= best_score))
                continue;
              best_score = score;

              winner = m;
              prims = candidate;
              selected = diag;
              break;
            } // END LOOP: for use_nn over initial guesses
            if (!c2p_rank && winner >= 0)
              break;
          } // END LOOP: for m over recovery methods
        } // END LOOP: for weight over recovery attempts

        if (winner < 0) {
          density_resets += reset_density;
          failures += !reset_density;
          failures_inhoriz += !reset_density && in_horizon;
          ghl_conservative_quantities atm_cons = {0};
          c2p_atmosphere(ghl_params, eos, &ADM_metric, &metric_aux, &prims, &selected.speed_limited, &atm_cons, prescribed_T, 1, i, j, k);
        } // END IF: reset unrecovered primitives to atmosphere
        else {
          accepted[winner]++;
          accepted_iterations += selected.n_iter;
          tau_limits += selected.tau_fix;
          momentum_limits += selected.Stilde_fix;
        } // END ELSE: count accepted recovery
        velocity_limits += selected.speed_limited;

        MAYBE_UNUSED const REAL xx0 = xx[0][i];
        MAYBE_UNUSED const REAL xx1 = xx[1][j];
        MAYBE_UNUSED const REAL xx2 = xx[2][k];
        const REAL vx = prims.vU[0], vy = prims.vU[1], vz = prims.vU[2];
        REAL velocity[3];
        /*
         *  Original SymPy expressions:
         *  "[velocity[0] = vx*sin(xx1)*cos(xx2) + vy*sin(xx1)*sin(xx2) + vz*cos(xx1)]"
         *  "[velocity[1] = vx*cos(xx1)*cos(xx2) + vy*sin(xx2)*cos(xx1) - vz*sin(xx1)]"
         *  "[velocity[2] = -vx*sin(xx2) + vy*cos(xx2)]"
         */
        const REAL tmp0 = cos(xx1);
        const REAL tmp1 = sin(xx1);
        const REAL tmp2 = cos(xx2);
        const REAL tmp4 = sin(xx2);
        velocity[0] = tmp0 * vz + tmp1 * tmp2 * vx + tmp1 * tmp4 * vy;
        velocity[1] = tmp0 * tmp2 * vx + tmp0 * tmp4 * vy - tmp1 * vz;
        velocity[2] = tmp2 * vy - tmp4 * vx;

        if (!c2p_finite_vector(velocity)) {
          fprintf(stderr, "C2P failed to transform velocity at (%d,%d,%d)\n", i, j, k);
          exit(EXIT_FAILURE);
        }
        auxevol_gfs[IDX4pt(RHOBGF, index)] = prims.rho;
        auxevol_gfs[IDX4pt(PGF, index)] = prims.press;
        auxevol_gfs[IDX4pt(RESCALEDVU0GF, index)] = velocity[0];
        auxevol_gfs[IDX4pt(RESCALEDVU1GF, index)] = velocity[1];
        auxevol_gfs[IDX4pt(RESCALEDVU2GF, index)] = velocity[2];

        auxevol_gfs[IDX4pt(YEGF, index)] = prims.Y_e;
        auxevol_gfs[IDX4pt(TEMPERATUREGF, index)] = prims.temperature;

        auxevol_gfs[IDX4pt(SGF, index)] = prims.entropy;

      } // END LOOP: recover primitives along i
    } // END LOOP: recover primitives across j
  } // END LOOP: recover primitives across k

  // Step 2. No neighboring point can still be reading the old conservatives.
  int rewrite_failures = 0, rewrite_limits = 0;
  enum { nfields = 7 };

  long double change[nfields] = {0}, reference[nfields] = {0};
  int skipped[nfields] = {0};
#pragma omp parallel for reduction(+ : rewrite_failures, rewrite_limits, change, reference, skipped) schedule(static)
  for (int k = kmin; k < kmax; k++) {
    for (int j = jmin; j < jmax; j++) {
      for (int i = imin; i < imax; i++) {

        const int index = IDX3(i, j, k);
        ghl_primitive_quantities prims = {0};
        ghl_conservative_quantities cons_orig = {0};
        ghl_metric_quantities ADM_metric = {0};
        basis_transform_rfm_basis_to_Cartesian(commondata, params, &prims, &cons_orig, &ADM_metric, i, j, k, xx, auxevol_gfs, evol_gfs);
        const double volume = ADM_metric.sqrt_detgamma;
        if (!isfinite(volume) || volume <= 0 || !isfinite(1.0 / volume) || !isfinite(ADM_metric.lapse) || ADM_metric.lapse <= 0 ||
            !isfinite(ADM_metric.lapseinv2) || !c2p_finite_vector(ADM_metric.betaU)) {
          fprintf(stderr, "C2P found invalid ADM geometry at (%d,%d,%d)\n", i, j, k);
          exit(EXIT_FAILURE);
        }
        const double prescribed_T = prims.temperature;
        if (fixed_T && (!isfinite(prescribed_T) || prescribed_T <= 0 || prescribed_T < eos->T_min || prescribed_T > eos->T_max)) {
          fprintf(stderr, "C2P prescribed temperature %.17g outside EOS domain at (%d,%d,%d)\n", prescribed_T, i, j, k);
          exit(EXIT_FAILURE);
        }
        ghl_ADM_aux_quantities metric_aux = {0};
        ghl_compute_ADM_auxiliaries(&ADM_metric, &metric_aux);

        ghl_conservative_quantities cons = {0};
        bool speed_limited = false;
        if (!c2p_limit_and_convert(ghl_params, eos, &ADM_metric, &metric_aux, &prims, &speed_limited, &cons)) {
          rewrite_failures++;
          c2p_atmosphere(ghl_params, eos, &ADM_metric, &metric_aux, &prims, &speed_limited, &cons, prescribed_T, 2, i, j, k);
        }
        rewrite_limits += speed_limited;
        basis_transform_Cartesian_to_rfm_basis(commondata, params, &prims, &cons, i, j, k, xx, auxevol_gfs, evol_gfs);
        auxevol_gfs[IDX4pt(U4UTGF, index)] = prims.u0;
        const double before[nfields] = {cons_orig.rho,   cons_orig.tau, cons_orig.SD[0],  cons_orig.SD[1],
                                        cons_orig.SD[2], cons_orig.Y_e, cons_orig.entropy};
        const double after[nfields] = {cons.rho, cons.tau, cons.SD[0], cons.SD[1], cons.SD[2], cons.Y_e, cons.entropy};

        for (int f = 0; f < nfields; ++f) {
          if (isfinite(before[f])) {
            change[f] += fabsl((long double)after[f] - before[f]);
            reference[f] += fabsl(before[f]);
          } else {
            skipped[f]++;
          }
        } // END LOOP: for f over conserved fields
      } // END LOOP: rewrite conservatives along i
    } // END LOOP: rewrite conservatives across j
  } // END LOOP: rewrite conservatives across k

  if (rewrite_failures)
    fprintf(stderr, "C2P conservative rewrite reset %d points to atmosphere\n", rewrite_failures);
  if (commondata->C2P_diagnostics_every > 0 && commondata->nn % commondata->C2P_diagnostics_every == 0) {
    printf("C2P[%s] NumPts= %d | Failures: %d InHoriz= %d / %d | Tried averaging= %d\n"
           "  Atmosphere resets from nonpositive density= %d, failed recovery= %d, rewrite= %d\n"
           "  Speed limits in recovery= %d, rewrite= %d | tau limits= %d, momentum limits= %d\n"
           "  Iterations in successful solves= %lld, accepted= %lld\n",
           recovery_name, pointcount, failures, failures_inhoriz, pointcount_inhoriz, averaged, density_resets, failures, rewrite_failures,
           velocity_limits, rewrite_limits, tau_limits, momentum_limits, successful_iterations, accepted_iterations);
    for (int m = 0; m < nmethods; ++m) {
      const char *method_name = ghl_get_con2prim_routine_name(methods[m]);
      printf("  %s %s calls= %lld, accepted= %lld\n", c2p_rank ? "candidate" : (m == 0 ? "main" : "backup"), method_name ? method_name : "unknown",
             calls[m], accepted[m]);
    } // END LOOP: for m over method statistics
    if (eos->eos_type == ghl_eos_hybrid)
      printf("  Final Font1D calls= %lld, accepted= %lld\n", calls[4], accepted[4]);
    if (nn_calls)
      printf("  Calls with neural-network guesses= %lld\n", nn_calls);
    c2p_report_change("rho", change[0], reference[0], skipped[0]);
    c2p_report_change("tau", change[1], reference[1], skipped[1]);
    c2p_report_change("SD[0]", change[2], reference[2], skipped[2]);
    c2p_report_change("SD[1]", change[3], reference[3], skipped[3]);
    c2p_report_change("SD[2]", change[4], reference[4], skipped[4]);
    c2p_report_change("Y_e", change[5], reference[5], skipped[5]);
    c2p_report_change("entropy", change[6], reference[6], skipped[6]);
  } // END IF: report recovery diagnostics
} // END FUNCTION: conservatives_to_primitives_routine__rfm__Spherical
