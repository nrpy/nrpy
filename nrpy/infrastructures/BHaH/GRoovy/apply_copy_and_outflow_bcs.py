"""
C function to apply copy boundary conditions to scalar primitives and outflow boundary conditions to fluid velocities.

Author: Terrence Pierre Jacques
        terrencepierrej **at** gmail **dot* com
"""

from inspect import currentframe as cfr
from types import FrameType as FT
from typing import Union, cast

import nrpy.c_function as cfc
import nrpy.helpers.parallel_codegen as pcg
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

    Primitives are copied from the first interior point, and the
    velocity is projected to prevent inflow through the outer boundary. Inner
    boundary points are then populated from the precomputed parity map. Register auxiliary parity with set_parity_on_auxevol=True.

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
    body = f"""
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
"""
    body += r"""
        MAYBE_UNUSED const REAL xx0 = xx[0][i0];
        MAYBE_UNUSED const REAL xx1 = xx[1][i1];
        MAYBE_UNUSED const REAL xx2 = xx[2][i2];
"""
    body += fluid.coordinate_scales(CoordSystem, enable_GoldenKernels)
    body += r"""
          // FACEX points into the domain. The scale converts rescaled
          // velocity to coordinate transport across the selected face.
          const int inward[3] = {FACEX0,FACEX1,FACEX2};
          const int vel[3] = {RESCALEDVU0GF,RESCALEDVU1GF,RESCALEDVU2GF};
          const int k = dirn, a = (k+1)%3, b = (k+2)%3;
          const double outward = -inward[k] / scale[k];
          double *vk = &auxevol_gfs[IDX4pt(vel[k],idx)];
          if (outward * *vk < 0) {
            // Project along gamma^{ik}/gamma^{kk}. The conformal
            // factor and determinant cancel in this ratio.
            const int hgf[3][3] = {{HDD00GF,HDD01GF,HDD02GF},
                                   {HDD01GF,HDD11GF,HDD12GF},
                                   {HDD02GF,HDD12GF,HDD22GF}};
            const double aa = 1 + METRIC[IDX4pt(hgf[a][a],idx)];
            const double bb = 1 + METRIC[IDX4pt(hgf[b][b],idx)];
            const double ab = METRIC[IDX4pt(hgf[a][b],idx)];
            const double ak = METRIC[IDX4pt(hgf[a][k],idx)];
            const double bk = METRIC[IDX4pt(hgf[b][k],idx)];
            const double minor = aa*bb - ab*ab;
            if (!(minor > 0) || !isfinite(minor))
              ghl_error("Invalid boundary metric at (%d,%d,%d)\n",i0,i1,i2);
            auxevol_gfs[IDX4pt(vel[a],idx)] += *vk * (bb*ak-ab*bk)/minor;
            auxevol_gfs[IDX4pt(vel[b],idx)] += *vk * (aa*bk-ab*ak)/minor;
            *vk = 0;
          }
""".replace("METRIC", metric)
    body += fluid.normalize_velocity(metric, "ghl_params")
    body += r"""
          if (!isfinite(outward * *vk) || outward * *vk < 0)
            ghl_error("Speed limiting produced inflow at (%d,%d,%d)\n",i0,i1,i2);
        }
      }
    }
  }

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
