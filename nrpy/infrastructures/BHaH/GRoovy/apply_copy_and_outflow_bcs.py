"""
C function to apply copy boundary conditions to scalar primitives and outflow boundary conditions to fluid velocities.

Author: Terrence Pierre Jacques
        terrencepierrej **at** gmail **dot* com
"""

from inspect import currentframe as cfr
from types import FrameType as FT
from typing import Union, cast

import nrpy.c_codegen as ccg
import nrpy.c_function as cfc
import nrpy.helpers.parallel_codegen as pcg
import nrpy.reference_metric as refmetric
from nrpy.infrastructures.BHaH.GRoovy import fluid


def register_CFunction_apply_copy_and_outflow_bcs(
    CoordSystem: str,
    enable_GoldenKernels: bool = False,
    evolving_temperature: bool = False,
    evolving_spacetime: bool = True,
    evolving_neutrinos: bool = False,
    evolving_entropy: bool = False,
) -> Union[None, pcg.NRPyEnv_type]:
    """
    Register the outer-boundary update routine for primitive hydrodynamic data.

    Copy primitives from the first interior point and remove inward transport.
    If limiting the Lorentz factor restores inflow, limit the tangential
    Eulerian velocity at zero normal transport. Fill the inner boundary from
    the precomputed parity map. Register auxiliary parity with set_parity_on_auxevol=True.

    :param CoordSystem: The coordinate system.
    :param enable_GoldenKernels: Boolean to enable Golden Kernels.
    :param evolving_temperature: Whether temperature is an evolved primitive.
    :param evolving_spacetime: Whether the spacetime metric is evolved in `in_gfs`.
    :param evolving_neutrinos: Whether NRPyLeakage variables are active.
    :param evolving_entropy: Whether entropy is an evolved primitive.
    :return: None if in registration phase, else the updated NRPy environment.
    """
    # Step 1: Register the function with NRPy's parallel codegen infrastructure.
    fluid.check_config(CoordSystem)
    if pcg.pcg_registration_phase():
        pcg.register_func_call(f"{__name__}.{cast(FT, cfr()).f_code.co_name}", locals())
        return None

    # Step 2: Function skeleton
    includes = ["BHaH_defines.h", "BHaH_function_prototypes.h"]
    cfunc_type = "void"
    name = "apply_copy_and_outflow_bcs"
    desc = (
        "Apply copy boundary conditions to scalar primitives and outflow boundary "
        "conditions to the velocity."
    )
    params = (
        "const commondata_struct *restrict commondata, "
        "const params_struct *restrict params, "
        "const ghl_parameters *restrict ghl_params, "
        "const bc_struct *restrict bcstruct, "
        "REAL *restrict xx[3], "
        "REAL *restrict in_gfs, "
        "REAL *restrict auxevol_gfs"
    )

    metric = "in_gfs" if evolving_spacetime else "auxevol_gfs"
    fluid.require_metric("EVOL" if evolving_spacetime else "AUXEVOL")
    fluid.require_primitives(evolving_temperature, evolving_entropy)
    fluid.require_fields(["u4Ut"], "AUXEVOL")
    fluid.register_rescaled_metric()
    fields = [
        "RHOBGF",
        "PGF",
        "RESCALEDVU0GF",
        "RESCALEDVU1GF",
        "RESCALEDVU2GF",
        "U4UTGF",
    ]
    if evolving_temperature:
        fields.extend(["YEGF", "TEMPERATUREGF"])
    if evolving_entropy:
        fields.append("SGF")
    body = rf"""
  const bc_info_struct *bc_info = &bcstruct->bc_info;
  const int NUM_PRIM_GFs = {len(fields)};
  const int prims_gfs[] = {{{", ".join(fields)}}};
"""
    if evolving_neutrinos:
        body += r"""

  const int NUM_LEAKAGE_GFs = 12;
  const int leakage_gfs[12] = {
      TAU_0_NUEGF,    TAU_1_NUEGF,
      TAU_0_ANUEGF,   TAU_1_ANUEGF,
      TAU_0_NUXGF,    TAU_1_NUXGF,
      KAPPA_0_NUEGF,  KAPPA_1_NUEGF,
      KAPPA_0_ANUEGF, KAPPA_1_ANUEGF,
      KAPPA_0_NUXGF,  KAPPA_1_NUXGF};
"""
    body += r"""

  ////////////////////////////////////////////////////////
  // Step 1 of 2: Apply outer-boundary conditions first.
  //              We sweep from the innermost ghost zone
  //              outward so edge and corner values are
  //              available as soon as they are needed.
  #pragma omp parallel
  {
    for(int which_gz=0;which_gz<NGHOSTS;which_gz++) for(int dirn=0;dirn<3;dirn++) {
      if(bc_info->num_pure_outer_boundary_points[which_gz][dirn] > 0) {
#pragma omp for
        for(int idx2d=0;
            idx2d<bc_info->num_pure_outer_boundary_points[which_gz][dirn];
            idx2d++) {
          const short i0 = bcstruct->pure_outer_bc_array[dirn + (3*which_gz)][idx2d].i0;
          const short i1 = bcstruct->pure_outer_bc_array[dirn + (3*which_gz)][idx2d].i1;
          const short i2 = bcstruct->pure_outer_bc_array[dirn + (3*which_gz)][idx2d].i2;
          const short FACEX0 =
              bcstruct->pure_outer_bc_array[dirn + (3*which_gz)][idx2d].FACEX0;
          const short FACEX1 =
              bcstruct->pure_outer_bc_array[dirn + (3*which_gz)][idx2d].FACEX1;
          const short FACEX2 =
              bcstruct->pure_outer_bc_array[dirn + (3*which_gz)][idx2d].FACEX2;
          const int idx = IDX3(i0,i1,i2);
          const int idx_offset1 = IDX3(i0+1*FACEX0,i1+1*FACEX1,i2+1*FACEX2);
          for(int which_gf=0;which_gf<NUM_PRIM_GFs;which_gf++) {
            auxevol_gfs[IDX4pt(prims_gfs[which_gf], idx)] =
                auxevol_gfs[IDX4pt(prims_gfs[which_gf], idx_offset1)];
          }
"""
    if evolving_neutrinos:
        body += r"""
          // Set leakage variables to zero on the outer boundary.
          for(int which_gf=0;which_gf<NUM_LEAKAGE_GFs;which_gf++) {
            auxevol_gfs[IDX4pt(leakage_gfs[which_gf], idx)] = 0.0;
          }
"""
    body += r"""

          // Update all velocity components together before recomputing u^t.
        MAYBE_UNUSED const REAL xx0 = xx[0][i0];
        MAYBE_UNUSED const REAL xx1 = xx[1][i1];
        MAYBE_UNUSED const REAL xx2 = xx[2][i2];
        double scale[3];
"""
    body += ccg.c_codegen(
        refmetric.reference_metric[CoordSystem].ReD,
        [f"scale[{i}]" for i in range(3)],
        enable_fd_codegen=False,
        include_braces=False,
        enable_GoldenKernels=enable_GoldenKernels,
    )
    reads = ", ".join(f"{metric}[IDX4pt({gf},idx)]" for gf in fluid.CELL_METRIC_GFS)
    body += f"const double cell[11] = {{{reads}}};\n"
    body += r"""
          // FACEX points into the domain. Use only the sign of the conversion
          // to outward transport so a tiny inward component cannot underflow.
          const int inward[3] = {FACEX0,FACEX1,FACEX2};
          const int vel[3] = {RESCALEDVU0GF,RESCALEDVU1GF,RESCALEDVU2GF};
          const int k = dirn;
          const double outward = -inward[k] * copysign(1.0, scale[k]);
          ghl_metric_quantities metric;
          if (!groovy_rescaled_metric(cell, &metric) || !(metric.gammaUU[k][k] > 0.0))
            ghl_error("Invalid boundary metric at (%d,%d,%d)\n",i0,i1,i2);

          ghl_primitive_quantities prims = {0};
          for (int i = 0; i < 3; ++i)
            prims.vU[i] = auxevol_gfs[IDX4pt(vel[i],idx)];
          const double vk = prims.vU[k];
          if (outward * vk < 0) {
            // Project along the metric dual of the face covector.
            const double projection = vk / metric.gammaUU[k][k];
            for (int i = 0; i < 3; ++i)
              prims.vU[i] -= projection * metric.gammaUU[i][k];
            prims.vU[k] = 0.0;
          } // END IF: remove inward transport

          bool limited = false;
          if (ghl_limit_v_and_compute_u0(ghl_params, &metric, &prims, &limited) != ghl_success)
            ghl_error("Velocity normalization failed at (%d,%d,%d)\n",i0,i1,i2);

          if (outward * prims.vU[k] < 0) {
            // GRHayL scales v + beta. With an outward shift, this can restore inflow.
            // At v^k = 0 the minimum-norm v + beta is beta^k gamma^{ik}/gamma^{kk}.
            // Keep that normal part and scale only the copied tangential part.
            const double *beta = metric.betaU;
            double normal[3], tangent[3];
            for (int i = 0; i < 3; ++i) {
              const double n = metric.gammaUU[i][k] / metric.gammaUU[k][k];
              normal[i] = beta[k] * n;
              tangent[i] = (auxevol_gfs[IDX4pt(vel[i],idx)] + beta[i]) - (vk + beta[k]) * n;
            } // END LOOP: split shifted velocity components
            const double beta_over_lapse = beta[k] * metric.lapseinv;
            const double qn = beta_over_lapse * beta_over_lapse / metric.gammaUU[k][k];
            const double qt = ghl_compute_vec2_from_vec3D(metric.gammaDD, tangent) * metric.lapseinv2;
            const double cap = 1.0 - ghl_params->inv_sq_max_Lorentz_factor;
            if (!isfinite(qn) || !isfinite(qt))
              ghl_error("Nonfinite boundary speed at (%d,%d,%d)\n",i0,i1,i2);

            // Check the rounded velocity with GRHayL. Doubling the margin spans
            // the full cap in at most 54 retries, ending at zero tangent.
            double budget = fmax(0.0, cap - qn);
            for (double step = cap - nextafter(cap, 0.0); ; step *= 2.0) {
              const double factor = qt > 0.0 ? sqrt(fmin(1.0, budget / qt)) : 0.0;
              for (int i = 0; i < 3; ++i)
                prims.vU[i] = (normal[i] + factor * tangent[i]) - beta[i];
              prims.vU[k] = 0.0;
              limited = false;
              if (ghl_limit_v_and_compute_u0(ghl_params, &metric, &prims, &limited) == ghl_success && !limited)
                break;
              if (budget == 0.0)
                ghl_error("Cannot satisfy outflow and the Lorentz limit at (%d,%d,%d), direction %d (normal speed squared=%.17g, cap=%.17g)\n",
                          i0,i1,i2,k,qn,cap);
              budget = fmax(0.0, budget - step);
            } // END LOOP: reduce tangential speed for roundoff
          } // END IF: limiting restored inward transport
          if (!isfinite(outward * prims.vU[k]) || outward * prims.vU[k] < 0 || !(prims.u0 > 0.0))
            ghl_error("Invalid outflow velocity at (%d,%d,%d)\n",i0,i1,i2);
          for (int i = 0; i < 3; ++i)
            auxevol_gfs[IDX4pt(vel[i],idx)] = prims.vU[i];
          auxevol_gfs[IDX4pt(U4UTGF,idx)] = prims.u0;
        } // END LOOP: for idx2d over outer points
      } // END IF: face contains outer points
    } // END LOOP: for dirn over outer faces
  } // END OMP PARALLEL: fill outer ghost layers

  ///////////////////////////////////////////////////////
  // Step 2 of 2: Populate inner-boundary points from
  //              their mapped source points once the
  //              outer boundary data are available.
"""

    if evolving_neutrinos:
        body += r"""
  // collapse(2) improves throughput here, especially in 2D.
#pragma omp parallel for collapse(2)
  for(int which_gf=0;which_gf<NUM_PRIM_GFs;which_gf++) {
    for(int pt=0;pt<bc_info->num_inner_boundary_points;pt++) {
      const int dstpt = bcstruct->inner_bc_array[pt].dstpt;
      const int srcpt = bcstruct->inner_bc_array[pt].srcpt;
      auxevol_gfs[IDX4pt(prims_gfs[which_gf], dstpt)] =
          bcstruct->inner_bc_array[pt].parity[auxevol_gf_parity[prims_gfs[which_gf]]] *
          auxevol_gfs[IDX4pt(prims_gfs[which_gf], srcpt)];
    }
  }

#pragma omp parallel for collapse(2)
  for(int which_gf=0;which_gf<NUM_LEAKAGE_GFs;which_gf++) {
    for(int pt=0;pt<bc_info->num_inner_boundary_points;pt++) {
      const int dstpt = bcstruct->inner_bc_array[pt].dstpt;
      const int srcpt = bcstruct->inner_bc_array[pt].srcpt;
      auxevol_gfs[IDX4pt(leakage_gfs[which_gf], dstpt)] =
          bcstruct->inner_bc_array[pt].parity[
              auxevol_gf_parity[leakage_gfs[which_gf]]] *
          auxevol_gfs[IDX4pt(leakage_gfs[which_gf], srcpt)];
    }
  }
"""
    else:
        body += r"""
  // collapse(2) improves throughput here, especially in 2D.
#pragma omp parallel for collapse(2)
  for(int which_gf=0;which_gf<NUM_PRIM_GFs;which_gf++) {
    for(int pt=0;pt<bc_info->num_inner_boundary_points;pt++) {
      const int dstpt = bcstruct->inner_bc_array[pt].dstpt;
      const int srcpt = bcstruct->inner_bc_array[pt].srcpt;
      auxevol_gfs[IDX4pt(prims_gfs[which_gf], dstpt)] =
          bcstruct->inner_bc_array[pt].parity[auxevol_gf_parity[prims_gfs[which_gf]]] *
          auxevol_gfs[IDX4pt(prims_gfs[which_gf], srcpt)];
    }
  }
"""

    # Step 8: Register the final C function.
    cfc.register_CFunction(
        include_CodeParameters_h=True,
        includes=includes,
        desc=desc,
        cfunc_type=cfunc_type,
        CoordSystem_for_wrapper_func=CoordSystem,
        name=name,
        params=params,
        body=body,
        enable_simd=False,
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
