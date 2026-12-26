"""
C function registration for GRHayLHD conservative-to-primitive recovery in GRoovy.

Author: Terrence Pierre Jacques
        terrencepierrej **at** gmail **dot** com
"""

from inspect import currentframe as cfr
from types import FrameType as FT
from typing import Union, cast

import sympy as sp
from typing_extensions import Literal

import nrpy.c_codegen as ccg
import nrpy.c_function as cfc
import nrpy.helpers.parallel_codegen as pcg
import nrpy.params as par
import nrpy.reference_metric as refmetric
from nrpy.equations.rotation.SO3_rotations import SO3Expressions
from nrpy.infrastructures.BHaH.GRoovy import fluid


def _select_recovery_mode(
    evolving_temperature: bool,
    evolving_entropy: bool,
) -> Literal["Hybrid", "HybridEntropy", "Tabulated", "TabulatedEntropy"]:
    """
    Determine the conservative-to-primitive recovery mode from the evolved variables.

    :param evolving_temperature: Whether the grid contains tabulated EOS fields.
    :param evolving_entropy: Whether entropy is evolved.
    :return: The recovery-mode label.
    """
    if evolving_temperature:
        if evolving_entropy:
            return "TabulatedEntropy"
        return "Tabulated"
    if evolving_entropy:
        return "HybridEntropy"
    return "Hybrid"


def _build_store_recovered_primitives_code(
    CoordSystem: str,
    evolving_temperature: bool,
    evolving_entropy: bool,
) -> str:
    """
    Build C code that stores recovered primitives back to the rfm-basis gridfunctions.

    Only primitive data are written here so the conservative averaging logic remains
    deterministic across threads. We intentionally do not call
    `basis_transform_Cartesian_to_rfm_basis()` in this first pass, since that
    helper also updates `evol_gfs`, and changing conservatives in-place would
    contaminate neighboring-point averaging fallbacks.

    :param CoordSystem: The coordinate system.
    :param evolving_temperature: Whether the grid contains tabulated EOS fields.
    :param evolving_entropy: Whether entropy is evolved.
    :return: The generated C code snippet.
    """
    # Step 1: Project onto the same orthonormal basis as the rewrite pass.
    Q = refmetric.reference_metric[CoordSystem].UnitVectors
    vU_Cart = list(sp.symbols("vx vy vz", real=True))
    rescaledvU = SO3Expressions.apply_R_to_vector(Q, vU_Cart)

    # Step 2: Check the transformed velocity before writing any fields.
    body = r"""
MAYBE_UNUSED const REAL xx0 = xx[0][i];
MAYBE_UNUSED const REAL xx1 = xx[1][j];
MAYBE_UNUSED const REAL xx2 = xx[2][k];
const REAL vx = prims.vU[0], vy = prims.vU[1], vz = prims.vU[2];
REAL velocity[3];
"""
    body += ccg.c_codegen(
        rescaledvU,
        ["velocity[0]", "velocity[1]", "velocity[2]"],
        enable_simd=False,
        enable_fd_codegen=False,
        include_braces=False,
    )
    body += r"""
if (!c2p_finite_vector(velocity)) {
  fprintf(stderr, "C2P failed to transform velocity at (%d,%d,%d)\n", i, j, k);
  exit(EXIT_FAILURE);
}
auxevol_gfs[IDX4pt(RHOBGF, index)] = prims.rho;
auxevol_gfs[IDX4pt(PGF, index)] = prims.press;
auxevol_gfs[IDX4pt(RESCALEDVU0GF, index)] = velocity[0];
auxevol_gfs[IDX4pt(RESCALEDVU1GF, index)] = velocity[1];
auxevol_gfs[IDX4pt(RESCALEDVU2GF, index)] = velocity[2];
"""
    if evolving_temperature:
        body += r"""
auxevol_gfs[IDX4pt(YEGF, index)] = prims.Y_e;
auxevol_gfs[IDX4pt(TEMPERATUREGF, index)] = prims.temperature;
"""
    if evolving_entropy:
        body += r"""
auxevol_gfs[IDX4pt(SGF, index)] = prims.entropy;
"""
    return body


def _build_conservatives_to_primitives_routine_body(
    CoordSystem: str,
    mode: Literal["Hybrid", "HybridEntropy", "Tabulated", "TabulatedEntropy"],
    tabulated_entropy_robust: bool,
) -> str:
    """
    Build the C body for a conservative-to-primitive recovery mode.

    :param CoordSystem: The coordinate system.
    :param mode: Recovery-mode label.
    :param tabulated_entropy_robust: Whether to rank tabulated candidates.
    :return: The generated C function body.
    """
    evolving_temperature = mode in ("Tabulated", "TabulatedEntropy")
    evolving_entropy = mode in ("HybridEntropy", "TabulatedEntropy")
    fields = ["rho", "tau", "SD[0]", "SD[1]", "SD[2]"]
    if evolving_temperature:
        fields.append("Y_e")
    if evolving_entropy:
        fields.append("entropy")

    # Both passes read the original conservatives at this point. The second
    # pass reads the recovered primitives to rebuild the conservatives.
    # Fixed temperature is prescribed pointwise and cannot be reconstructed
    # from pressure or the atmosphere.
    read_point = r"""
        const int index = IDX3(i, j, k);
        ghl_primitive_quantities prims = {0};
        ghl_conservative_quantities cons_orig = {0};
        ghl_metric_quantities ADM_metric = {0};
        basis_transform_rfm_basis_to_Cartesian(
            commondata, params, &prims, &cons_orig, &ADM_metric,
            i, j, k, xx, auxevol_gfs, evol_gfs);
        const double volume = ADM_metric.sqrt_detgamma;
        if (!isfinite(volume) || volume <= 0 || !isfinite(1.0 / volume)
            || !isfinite(ADM_metric.lapse) || ADM_metric.lapse <= 0
            || !isfinite(ADM_metric.lapseinv2) || !c2p_finite_vector(ADM_metric.betaU)) {
          fprintf(stderr, "C2P found invalid ADM geometry at (%d,%d,%d)\n", i,j,k);
          exit(EXIT_FAILURE);
        }
        const double prescribed_T = prims.temperature;
        if (fixed_T && (!isfinite(prescribed_T) || prescribed_T <= 0
                        || prescribed_T < eos->T_min || prescribed_T > eos->T_max)) {
          fprintf(stderr, "C2P prescribed temperature %.17g outside EOS domain at (%d,%d,%d)\n",
                  prescribed_T, i,j,k);
          exit(EXIT_FAILURE);
        }
        ghl_ADM_aux_quantities metric_aux = {0};
        ghl_compute_ADM_auxiliaries(&ADM_metric, &metric_aux);
"""
    name = mode + ("Robust" if tabulated_entropy_robust else "")
    body = f'  const char *recovery_name = "{name}";\n'
    body += r"""
  const int imin = NGHOSTS, imax = Nxx_plus_2NGHOSTS0 - NGHOSTS;
  const int jmin = NGHOSTS, jmax = Nxx_plus_2NGHOSTS1 - NGHOSTS;
  const int kmin = NGHOSTS, kmax = Nxx_plus_2NGHOSTS2 - NGHOSTS;
  const int pointcount = (imax - imin) * (jmax - jmin) * (kmax - kmin);
  if (c2p_table != (eos->eos_type == ghl_eos_tabulated)
      || c2p_entropy != ghl_params->evolve_entropy) {
    fprintf(stderr, "C2P %s requires matching GRHayL EOS and entropy settings\n", recovery_name);
    exit(EXIT_FAILURE);
  }
  const bool fixed_T = c2p_table && !ghl_params->evolve_temp;
"""
    if tabulated_entropy_robust:
        body += r"""
  // At fixed T the two Palenzuela callbacks coincide and Newman inverts for T.
  const ghl_con2prim_id_t methods[] = {
      ghl_con2prim_id_Palenzuela1D, ghl_con2prim_id_Newman1D,
      ghl_con2prim_id_Palenzuela1D_entropy, ghl_con2prim_id_Newman1D_entropy};
  const int nmethods = fixed_T ? 1 : 4;
"""
    else:
        body += r"""
  ghl_con2prim_id_t methods[4] = {ghl_params->main_routine};
  int nmethods = 1;
  for (int b = 0; b < 3 && ghl_params->backup_routine[b] != ghl_con2prim_id_None; ++b)
    methods[nmethods++] = ghl_params->backup_routine[b];
  if (fixed_T) {
    bool have_palenzuela = false;
    for (int m = 0; m < nmethods; ++m)
      have_palenzuela |= methods[m] == ghl_con2prim_id_Palenzuela1D
                         || methods[m] == ghl_con2prim_id_Palenzuela1D_entropy;
    if (!have_palenzuela) {
      fprintf(stderr, "C2P at fixed temperature requires a Palenzuela1D method\n");
      exit(EXIT_FAILURE);
    }
  } // END IF: prescribed temperature requires Palenzuela
"""
    body += r"""
  // Step 1. Recover only primitives. Separate calls to the GRHayL selectors
  // keep failed-method flags out of the accepted solution.
  int failures = 0, failures_inhoriz = 0, pointcount_inhoriz = 0;
  int velocity_limits = 0, tau_limits = 0, momentum_limits = 0;
  int density_resets = 0, averaged = 0;
  long long calls[5] = {0}, accepted[5] = {0}, nn_calls = 0;
  long long successful_iterations = 0, accepted_iterations = 0;
#pragma omp parallel for reduction(+:failures,failures_inhoriz,pointcount_inhoriz,velocity_limits,tau_limits,momentum_limits,density_resets,averaged,calls,accepted,nn_calls,successful_iterations,accepted_iterations) schedule(static)
  for (int k = kmin; k < kmax; k++) {
    for (int j = jmin; j < jmax; j++) {
      for (int i = imin; i < imax; i++) {
"""
    body += read_point
    body += r"""
        const bool in_horizon = volume > ghl_params->psi6threshold;
        pointcount_inhoriz += in_horizon;
        const bool reset_density = isfinite(cons_orig.rho) && cons_orig.rho <= 0;
        const ghl_primitive_quantities grid_guess = prims;
        ghl_con2prim_diagnostics selected = {0};
        ghl_initialize_diagnostics(&selected);
        int winner = -1;
"""
    if tabulated_entropy_robust:
        body += "        double best_score = 0;\n"
    body += r"""
        ghl_conservative_quantities mean = {0};
        int n_avg = 0;
        // Weight zero uses the original state. Try the same methods at each
        // increasing neighbor weight, then Font on the original hybrid state.
        const int last = eos->eos_type == ghl_eos_hybrid ? 5 : 4;
        for (int weight = 0; !reset_density && winner < 0 && weight <= last; ++weight) {
          ghl_conservative_quantities target = cons_orig;
          if (weight == 1) {
            averaged++;
            for (int ka = NRPYMAX(kmin,k-1); ka < NRPYMIN(kmax,k+2); ++ka) {
              for (int ja = NRPYMAX(jmin,j-1); ja < NRPYMIN(jmax,j+2); ++ja) {
                for (int ia = NRPYMAX(imin,i-1); ia < NRPYMIN(imax,i+2); ++ia) {
                  if (ia == i && ja == j && ka == k)
                    continue;
                  ghl_conservative_quantities neighbor = {0};
                  ghl_metric_quantities metric = {0};
                  basis_transform_rfm_basis_to_Cartesian__read_cons_only(
                      commondata, params, &neighbor, &metric,
                      ia, ja, ka, xx, auxevol_gfs, evol_gfs);
                  // Average complete densitized Cartesian states. All methods
                  // compare to the same target at the center volume.
                  if (!c2p_complete_state(&neighbor) || !isfinite(metric.sqrt_detgamma)
                      || metric.sqrt_detgamma <= 0)
                    continue;
"""
    for field in fields:
        body += f"                  mean.{field} += neighbor.{field};\n"
    body += r"""
                  n_avg++;
                } // END LOOP: for ia over neighboring cells
              } // END LOOP: for ja over neighboring rows
            } // END LOOP: for ka over neighboring planes
            if (n_avg > 0 && c2p_complete_state(&mean)) {
"""
    for field in fields:
        body += f"              mean.{field} /= n_avg;\n"
    body += r"""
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
"""
    for field in fields:
        body += f"              target.{field} = w * mean.{field} + (1-w) * cons_orig.{field};\n"
    body += r"""
            } // END IF: blend center and neighbor mean
          } // END IF: retry with averaged conservatives
          if (!c2p_common_inputs(&target))
            continue;

          ghl_con2prim_diagnostics limits = {0};
          ghl_initialize_diagnostics(&limits);
          ghl_conservative_quantities local = target, undens = {0};
          if (!c2p_table)
            ghl_apply_conservative_limits(
                ghl_params, eos, &ADM_metric, &grid_guess, &local, &limits);
          ghl_undensitize_conservatives(volume, &local, &undens);
          if (!c2p_common_inputs(&undens) || !isfinite(1.0 / undens.rho))
            continue;

          // Always start with a fresh copy. Even an atmosphere guess must
          // use the composition transported by this particular blend.
          const double Ye = c2p_table
              ? ghl_clamp(undens.Y_e / undens.rho, eos->Y_e_min, eos->Y_e_max) : 0;
          ghl_primitive_quantities guess = grid_guess;
          if (!c2p_rank && !fixed_T && ghl_params->calc_prim_guess
              && (!c2p_table || isfinite(undens.tau)))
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
          const bool try_nn = c2p_table && !c2p_rank && !fixed_T
                              && isfinite(undens.tau) && eos->enable_neural_net_c2p;
          for (int m = font_retry ? 4 : 0; m < (font_retry ? 5 : nmethods); ++m) {
            const ghl_con2prim_id_t method = font_retry ? ghl_con2prim_id_Font1D : methods[m];
            const bool palenzuela_entropy = method == ghl_con2prim_id_Palenzuela1D_entropy;
            if (fixed_T) {
              // Both Palenzuela variants use the prescribed temperature directly.
              if (method != ghl_con2prim_id_Palenzuela1D && !palenzuela_entropy)
                continue;
            } else {
              const bool entropy_only = palenzuela_entropy || method == ghl_con2prim_id_Noble1D_entropy
                                        || method == ghl_con2prim_id_Noble1D_entropy2;
              // Newman entropy uses both tau and entropy. Font uses neither.
              if ((entropy_only || method == ghl_con2prim_id_Newman1D_entropy)
                  && (!c2p_entropy || !isfinite(undens.entropy)
                      || (c2p_table && !isfinite(undens.entropy / undens.rho))))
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
"""
    family = "tabulated" if evolving_temperature else "hybrid"
    body += f"              const ghl_error_codes_t error = ghl_con2prim_{family}_select_method(\n"
    body += r"""
                  method, ghl_params, eos, &ADM_metric, &metric_aux, &undens,
                  &candidate, &diag);
              if (error != ghl_success)
                continue;
              // GRHayL only defines n_iter on successful solves.
              successful_iterations += diag.n_iter;
              ghl_conservative_quantities rebuilt = {0};
              if (!c2p_valid_primitives(&candidate)
                  || (fixed_T && candidate.temperature != prescribed_T)
                  || !c2p_limit_and_convert(ghl_params, eos, &ADM_metric, &metric_aux,
                                            &candidate, &diag.speed_limited, &rebuilt))
                continue;
"""
    if tabulated_entropy_robust:
        body += r"""
              // Compare densitized electron density and energy in code units.
              // Both scales have a 1e-100 floor. Entropy can change at shocks.
              // Without a finite energy target, rank by electron density alone.
              double score = fabs(rebuilt.Y_e - target.Y_e) / fmax(fabs(target.Y_e), 1e-100);
              if (isfinite(target.tau))
                score += fabs(rebuilt.tau - target.tau) / fmax(fabs(target.tau), 1e-100);
              if (!isfinite(score) || (winner >= 0 && score >= best_score))
                continue;
              best_score = score;
"""
    body += r"""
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
          c2p_atmosphere(ghl_params, eos, &ADM_metric, &metric_aux, &prims,
                         &selected.speed_limited, &atm_cons, prescribed_T, 1, i,j,k);
        } // END IF: reset unrecovered primitives to atmosphere
        else {
          accepted[winner]++;
          accepted_iterations += selected.n_iter;
          tau_limits += selected.tau_fix;
          momentum_limits += selected.Stilde_fix;
        } // END ELSE: count accepted recovery
        velocity_limits += selected.speed_limited;
"""
    body += _build_store_recovered_primitives_code(
        CoordSystem, evolving_temperature, evolving_entropy
    )
    body += r"""
      } // END LOOP: recover primitives along i
    } // END LOOP: recover primitives across j
  } // END LOOP: recover primitives across k

  // Step 2. No neighboring point can still be reading the old conservatives.
  int rewrite_failures = 0, rewrite_limits = 0;
"""
    body += f"  enum {{ nfields = {len(fields)} }};\n"
    body += r"""
  long double change[nfields] = {0}, reference[nfields] = {0};
  int skipped[nfields] = {0};
#pragma omp parallel for reduction(+:rewrite_failures,rewrite_limits,change,reference,skipped) schedule(static)
  for (int k = kmin; k < kmax; k++) {
    for (int j = jmin; j < jmax; j++) {
      for (int i = imin; i < imax; i++) {
"""
    body += read_point
    body += r"""
        ghl_conservative_quantities cons = {0};
        bool speed_limited = false;
        if (!c2p_limit_and_convert(ghl_params, eos, &ADM_metric, &metric_aux,
                                   &prims, &speed_limited, &cons)) {
          rewrite_failures++;
          c2p_atmosphere(ghl_params, eos, &ADM_metric, &metric_aux, &prims,
                         &speed_limited, &cons, prescribed_T, 2, i,j,k);
        }
        rewrite_limits += speed_limited;
        basis_transform_Cartesian_to_rfm_basis(
            commondata, params, &prims, &cons, i, j, k, xx, auxevol_gfs, evol_gfs);
        auxevol_gfs[IDX4pt(U4UTGF, index)] = prims.u0;
"""
    for var, source in (("before", "cons_orig"), ("after", "cons")):
        components = ", ".join(f"{source}.{field}" for field in fields)
        body += f"        const double {var}[nfields] = {{{components}}};\n"
    body += r"""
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
  if (commondata->C2P_diagnostics_every > 0
      && commondata->nn % commondata->C2P_diagnostics_every == 0) {
    printf("C2P[%s] NumPts= %d | Failures: %d InHoriz= %d / %d | Tried averaging= %d\n"
           "  Atmosphere resets from nonpositive density= %d, failed recovery= %d, rewrite= %d\n"
           "  Speed limits in recovery= %d, rewrite= %d | tau limits= %d, momentum limits= %d\n"
           "  Iterations in successful solves= %lld, accepted= %lld\n",
           recovery_name, pointcount, failures, failures_inhoriz, pointcount_inhoriz, averaged,
           density_resets, failures, rewrite_failures, velocity_limits, rewrite_limits,
           tau_limits, momentum_limits, successful_iterations, accepted_iterations);
    for (int m = 0; m < nmethods; ++m) {
      const char *method_name = ghl_get_con2prim_routine_name(methods[m]);
      printf("  %s %s calls= %lld, accepted= %lld\n",
             c2p_rank ? "candidate" : (m == 0 ? "main" : "backup"),
             method_name ? method_name : "unknown", calls[m], accepted[m]);
    } // END LOOP: for m over method statistics
    if (eos->eos_type == ghl_eos_hybrid)
      printf("  Final Font1D calls= %lld, accepted= %lld\n", calls[4], accepted[4]);
    if (nn_calls)
      printf("  Calls with neural-network guesses= %lld\n", nn_calls);
"""
    for idx, field in enumerate(fields):
        body += f'    c2p_report_change("{field}", change[{idx}], reference[{idx}], skipped[{idx}]);\n'
    return body + "  } // END IF: report recovery diagnostics\n"


def register_CFunction_conservatives_to_primitives_routine(
    CoordSystem: str,
    evolving_temperature: bool = False,
    evolving_entropy: bool = False,
    tabulated_entropy_robust: bool = False,
) -> Union[None, pcg.NRPyEnv_type]:
    """
    Register the GRHayLHD conservative-to-primitive recovery routine for GRoovy.

    The supported output modes are:
    `Hybrid`, `Hybrid+Entropy`, `Tabulated`, `Tabulated+Entropy`, and
    `Tabulated+Entropy+Robust`.

    Standard recovery uses the configured GRHayL guesses and backup order.
    Robust recovery ranks independent solutions seeded from the grid.
    With a prescribed temperature, only Palenzuela methods are eligible.
    Recover primitives on the entire interior before rewriting conservatives.

    :param CoordSystem: The coordinate system.
    :param evolving_temperature: Whether the grid contains tabulated EOS fields.
    :param evolving_entropy: Whether entropy is evolved.
    :param tabulated_entropy_robust: Whether to use the robust tabulated-entropy
        recovery that tries multiple tabulated methods explicitly.
    :return: None if in registration phase, else the updated NRPy environment.
    :raises ValueError: If `tabulated_entropy_robust` is requested outside the
        tabulated-entropy mode.

    Doctests:
    >>> import contextlib
    >>> import io
    >>> from nrpy.helpers.generic import clang_format, validate_strings
    >>> import nrpy.c_function as cfc
    >>> import nrpy.params as par
    >>> par.set_parval_from_str("parallelization", "openmp")
    >>> cfc.CFunction_dict.clear()
    >>> with contextlib.redirect_stdout(io.StringIO()):
    ...     _ = register_CFunction_conservatives_to_primitives_routine(
    ...         "Spherical",
    ...         evolving_temperature=True,
    ...         evolving_entropy=True,
    ...         tabulated_entropy_robust=True,
    ...     )
    >>> generated_str = clang_format(
    ...     cfc.CFunction_dict["conservatives_to_primitives_routine__rfm__Spherical"].full_function
    ... )
    >>> _ = validate_strings(
    ...     generated_str,
    ...     "conservatives_to_primitives_routine__openmp__Spherical__tabulated_entropy_robust",
    ...     file_ext="c",
    ... )
    """
    # Step 1: Validate the requested recovery mode.
    fluid.check_config(CoordSystem)
    if tabulated_entropy_robust and not (evolving_temperature and evolving_entropy):
        raise ValueError(
            "tabulated_entropy_robust requires evolving_temperature=True "
            "and evolving_entropy=True."
        )

    # Step 2: Register the function with NRPy's parallel codegen infrastructure.
    if pcg.pcg_registration_phase():
        pcg.register_func_call(f"{__name__}.{cast(FT, cfr()).f_code.co_name}", locals())
        return None

    # Step 3: Register a parameter to control the frequency of Conservative-to-Primitive (C2P)
    # diagnostic output. This is useful for debugging C2P failures or monitoring
    # the health of the primitive recovery routine.
    _ = par.register_CodeParameter(
        "int",
        __name__,
        "C2P_diagnostics_every",
        2,
        commondata=True,
        add_to_parfile=True,
    )

    # Step 4: Build the mode-specific C function body.
    mode = _select_recovery_mode(evolving_temperature, evolving_entropy)
    strategy_desc = (
        "Rank the tabulated energy and entropy solutions by conservative mismatch."
        if tabulated_entropy_robust
        else "Try the main method and configured backups in order."
    )
    desc = f"""Recover {mode} primitives from GRHD conservatives using GRHayL.
{strategy_desc} At fixed table temperature use only Palenzuela.
Finish interior neighbor retries before rewriting conservatives.

@param[in] commondata Common simulation data and diagnostics settings.
@param[in] params Grid-local runtime parameters.
@param[in] ghl_params GRHayL hydrodynamics parameters.
@param[in] eos GRHayL equation-of-state parameters.
@param[in] xx Reference-metric coordinate arrays.
@param[in,out] evol_gfs Conservative gridfunctions.
@param[in,out] auxevol_gfs Primitive and auxiliary gridfunctions."""

    includes = ["BHaH_defines.h", "BHaH_function_prototypes.h"]
    body = _build_conservatives_to_primitives_routine_body(
        CoordSystem,
        mode,
        tabulated_entropy_robust,
    )

    # File-local checks shared by recovery and the conservative rewrite.
    prefunc = (
        rf"""
enum {{
  c2p_table = {int(evolving_temperature)},
  c2p_entropy = {int(evolving_entropy)},
  c2p_rank = {int(tabulated_entropy_robust)}
}};
"""
        + r"""
static inline bool c2p_finite_vector(const double v[3]) {
  return isfinite(v[0]) && isfinite(v[1]) && isfinite(v[2]);
}

// Energy and entropy requirements depend on the method.
static inline bool c2p_common_inputs(const ghl_conservative_quantities *c) {
  return isfinite(c->rho) && c->rho > 0 && c2p_finite_vector(c->SD)
         && (!c2p_table || (isfinite(c->Y_e) && isfinite(c->Y_e / c->rho)));
}

static inline bool c2p_complete_state(const ghl_conservative_quantities *c) {
  return c2p_common_inputs(c) && isfinite(c->tau)
         && (!c2p_entropy || isfinite(c->entropy));
}

static inline bool c2p_valid_primitives(const ghl_primitive_quantities *p) {
  return isfinite(p->rho) && p->rho > 0 && c2p_finite_vector(p->vU)
         && isfinite(p->press) && isfinite(p->eps)
         && isfinite(p->u0) && p->u0 > 0
         && (!c2p_entropy || isfinite(p->entropy))
         && (!c2p_table || (isfinite(p->Y_e) && isfinite(p->temperature)
                            && p->temperature > 0));
}

// The grid reader leaves eps and u0 unset. GRHayL computes both, using
// (rho, Y_e, T) for a table or (rho, P) for a hybrid or simple EOS.
static inline bool c2p_limit(const ghl_parameters *params, const ghl_eos_parameters *eos,
                             const ghl_metric_quantities *metric,
                             ghl_primitive_quantities *p, bool *speed_limited) {
  if (!isfinite(p->rho) || p->rho <= 0 || !c2p_finite_vector(p->vU))
    return false;
  if (c2p_table) {
    if (!isfinite(p->Y_e) || !isfinite(p->temperature) || p->temperature <= 0)
      return false;
  } else if (!isfinite(p->press)) {
    return false;
  }
  return ghl_enforce_primitive_limits_and_compute_u0(
             params, eos, metric, p, speed_limited) == ghl_success
         && c2p_valid_primitives(p);
} // END FUNCTION: c2p_limit

static inline bool c2p_limit_and_convert(
    const ghl_parameters *params, const ghl_eos_parameters *eos,
    const ghl_metric_quantities *metric, const ghl_ADM_aux_quantities *aux,
    ghl_primitive_quantities *p, bool *speed_limited, ghl_conservative_quantities *c) {
  if (!c2p_limit(params, eos, metric, p, speed_limited))
    return false;
  ghl_compute_conservs(metric, aux, p, c);
  return c2p_complete_state(c);
} // END FUNCTION: c2p_limit_and_convert

static inline void c2p_atmosphere(
    const ghl_parameters *params, const ghl_eos_parameters *eos,
    const ghl_metric_quantities *metric, const ghl_ADM_aux_quantities *aux,
    ghl_primitive_quantities *p, bool *speed_limited, ghl_conservative_quantities *c,
    const double prescribed_T, const int pass, const int i, const int j, const int k) {
  ghl_set_prims_to_constant_atm(eos, p);
  if (c2p_table && !params->evolve_temp)
    p->temperature = prescribed_T;
  *speed_limited = false;
  if (!c2p_limit_and_convert(params, eos, metric, aux, p, speed_limited, c)) {
    fprintf(stderr, "C2P pass %d failed to initialize atmosphere at (%d,%d,%d)\n",
            pass, i, j, k);
    exit(EXIT_FAILURE);
  }
} // END FUNCTION: c2p_atmosphere

static inline void c2p_report_change(const char *field, const long double change,
                                     const long double reference, const int skipped) {
  printf("  %s L1 change %.3Le, reference %.3Le, skipped nonfinite inputs %d, ",
         field, change, reference, skipped);
  if (reference == 0)
    printf("relative change undefined (zero reference)\n");
  else if (!isfinite(change) || !isfinite(reference))
    printf("relative change undefined (overflow)\n");
  else
    printf("relative change %.3Le\n", change / reference);
} // END FUNCTION: c2p_report_change
"""
    )

    # Step 5: Register the final C function.
    cfunc_type = "void"
    name = "conservatives_to_primitives_routine"
    params = (
        "const commondata_struct *restrict commondata, "
        "const params_struct *restrict params, "
        "const ghl_parameters *restrict ghl_params, "
        "const ghl_eos_parameters *restrict eos, "
        "REAL *restrict xx[3], "
        "REAL *restrict evol_gfs, "
        "REAL *restrict auxevol_gfs"
    )

    cfc.register_CFunction(
        include_CodeParameters_h=True,
        includes=includes,
        prefunc=prefunc,
        desc=desc,
        cfunc_type=cfunc_type,
        CoordSystem_for_wrapper_func=CoordSystem,
        name=name,
        params=params,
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
