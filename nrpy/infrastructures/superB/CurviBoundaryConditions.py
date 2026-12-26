"""
C function for setting up the boundary condition struct for the local chare grid using the boundary condition struct for the global grid for Curvilinear boundary conditions.

Authors: Zachariah B. Etienne
         zachetie **at** gmail **dot* com
         Terrence Pierre Jacques
         Nishita Jadoo
         njadoo **at** uidaho **dot* edu
"""

# Step P1: Import needed NRPy core modules:
from typing import Set

import nrpy.c_function as cfc
from nrpy.infrastructures import BHaH
from nrpy.infrastructures.BHaH.CurviBoundaryConditions.apply_bcs_inner_only import (
    APPLY_PARITY_BRANCHLESS_PREFUNC,
)


def register_CFunction_apply_bcs_inner_only_nonlocal() -> None:
    """Register C function for filling inner boundary points on the computational grid, as prescribed by bcstruct."""
    includes = ["BHaH_defines.h"]
    desc = r"""
Apply BCs to nonlocal inner boundary points only,
using data stored in bcstruct->inner_bc_array.
These structs are set in bcstruct_set_up().
Inner boundary points map to either the grid
interior ("pure inner") or to pure outer
boundary points ("inner maps to outer").
"""
    cfunc_type = "void"
    name = "apply_bcs_inner_only_nonlocal"
    params = "const commondata_struct *restrict commondata, const params_struct *restrict params, const bc_struct *restrict bcstruct, const nonlocalinnerbc_struct *restrict nonlocalinnerbcstruct, const int NUM_GFS, REAL *restrict gfs, const int *gfs_to_sync, const int8_t* gf_parity_types, REAL **restrict tmpBuffer_innerbc_receiv"
    body = r"""
  // Unpack bc_info from bcstruct
  const bc_info_struct *bc_info = &bcstruct->bc_info;

  // Unpack nonlocalinnerbcstruct
  const int tot_num_src_chares = nonlocalinnerbcstruct->tot_num_src_chares;
  const int *restrict num_srcpts_each_chare = nonlocalinnerbcstruct->num_srcpts_each_chare;
  int **restrict map_srcchare_and_srcpt_id_to_linear_id = nonlocalinnerbcstruct->map_srcchare_and_srcpt_id_to_linear_id;

  for (int which_chare = 0; which_chare < tot_num_src_chares; which_chare++) {
    const REAL *restrict tmpBuffer = tmpBuffer_innerbc_receiv[which_chare];
    for (int which_gf = 0; which_gf < NUM_GFS; which_gf++) {
      const int gf = gfs_to_sync[which_gf];
      const int parity_idx = gf_parity_types[gf];
      REAL *restrict gf_data = &gfs[IDX4pt(gf, 0)];
      for (int which_srcpt = 0; which_srcpt < num_srcpts_each_chare[which_chare]; which_srcpt++) {
        const int linear_id = map_srcchare_and_srcpt_id_to_linear_id[which_chare][which_srcpt];
        const innerpt_bc_struct *restrict bc = &bcstruct->inner_bc_array_nonlocal[linear_id];
        const int idx2 = IDX2NONLOCALINNERBC(which_gf, which_srcpt, num_srcpts_each_chare[which_chare]);
        const REAL v = tmpBuffer[idx2];
        const int8_t p = bc->parity[parity_idx];
        gf_data[bc->dstpt] = apply_parity_branchless(v, p);
      }
    }
  }
"""
    cfc.register_CFunction(
        prefunc=APPLY_PARITY_BRANCHLESS_PREFUNC,
        includes=includes,
        desc=desc,
        cfunc_type=cfunc_type,
        name=name,
        params=params,
        include_CodeParameters_h=True,
        body=body,
    )


def register_CFunction_bcstruct_chare_set_up(CoordSystem: str) -> None:
    """
    Register C function for setting up bc_struct for the local chare grid.

    :param CoordSystem: The coordinate system for which to set up boundary conditions.
    """
    includes = [
        "BHaH_defines.h",
        "BHaH_function_prototypes.h",
    ]
    desc = r"""Setup bcstruct_chare from bcstruct"""
    cfunc_type = "void"
    name = "bcstruct_chare_set_up"
    params = "const commondata_struct *restrict commondata, const params_struct *restrict params, const params_struct *restrict params_chare, REAL *restrict xx[3], const bc_struct *restrict bcstruct, bc_struct *restrict bcstruct_chare, nonlocalinnerbc_struct *restrict nonlocalinnerbcstruct, const int chare_index[3]"
    body = r"""
  const int Nchare0 = commondata->Nchare0;
  const int Nchare1 = commondata->Nchare1;
  const int Nchare2 = commondata->Nchare2;
  const int Nxx_plus_2NGHOSTS0 = params->Nxx_plus_2NGHOSTS0;
  const int Nxx_plus_2NGHOSTS1 = params->Nxx_plus_2NGHOSTS1;
  const int Nxx_plus_2NGHOSTS2 = params->Nxx_plus_2NGHOSTS2;
  const int Nxx0 = params->Nxx0;
  const int Nxx1 = params->Nxx1;
  const int Nxx2 = params->Nxx2;
  const int Nxx_plus_2NGHOSTS0chare = params_chare->Nxx_plus_2NGHOSTS0;
  const int Nxx_plus_2NGHOSTS1chare = params_chare->Nxx_plus_2NGHOSTS1;
  const int Nxx_plus_2NGHOSTS2chare = params_chare->Nxx_plus_2NGHOSTS2;
  const int Nxx0chare = params_chare->Nxx0;
  const int Nxx1chare = params_chare->Nxx1;
  const int Nxx2chare = params_chare->Nxx2;
  const int tot_num_chares = Nchare0*Nchare1*Nchare2;
  const int idx3_this_chare = IDX3_OF_CHARE(chare_index[0], chare_index[1], chare_index[2]);

  ////////////////////////////////////////
  // STEP 1: SET UP INNER BOUNDARY STRUCTS
  {
    // Count inner bc pts that are on this chare's grid with a local or nonlocal scrpt
    int num_inner_chare = 0;
    int num_inner_chare_nonlocal = 0;
    for (int pt = 0; pt < bcstruct->bc_info.num_inner_boundary_points; pt++) {
      const int64_t dstpt = bcstruct->inner_bc_array[pt].dstpt;
      const int64_t srcpt = bcstruct->inner_bc_array[pt].srcpt;
      const int dst_owner = globalidx3pt_to_chareidx3(dstpt, Nxx_plus_2NGHOSTS0, Nxx_plus_2NGHOSTS1, Nxx0chare, Nxx1chare, Nxx2chare, Nchare0,
                                                             Nchare1, Nchare2);
      const int src_owner = globalidx3pt_to_chareidx3(srcpt, Nxx_plus_2NGHOSTS0, Nxx_plus_2NGHOSTS1, Nxx0chare, Nxx1chare, Nxx2chare, Nchare0,
                                                             Nchare1, Nchare2);
      if (dst_owner == idx3_this_chare) {
        if (src_owner == idx3_this_chare) {
          num_inner_chare++;
        } else {
          num_inner_chare_nonlocal++;
        }
      }
    }
    // Store num_inner to bc_info:
    bcstruct_chare->bc_info.num_inner_boundary_points = num_inner_chare;
    bcstruct_chare->bc_info.num_inner_boundary_points_nonlocal = num_inner_chare_nonlocal;

    // Next allocate memory for inner_boundary_points:
    bcstruct_chare->inner_bc_array = (innerpt_bc_struct *restrict)malloc(sizeof(innerpt_bc_struct) * num_inner_chare);
    bcstruct_chare->inner_bc_array_nonlocal = (innerpt_bc_struct *restrict)malloc(sizeof(innerpt_bc_struct) * num_inner_chare_nonlocal);

  // Then set inner_bc_array and count nonlocal srcpts and dstpts
    int which_inner_chare = 0;
    int which_inner_chare_nonlocal = 0;
    int count_nonlocalinnerbc_srcpt_eachchare[tot_num_chares]= {0};
    int count_nonlocalinnerbc_dstpt_eachchare[tot_num_chares]= {0};
    for (int pt = 0; pt < bcstruct->bc_info.num_inner_boundary_points; pt++) {
      const int64_t dstpt = bcstruct->inner_bc_array[pt].dstpt;
      const int64_t srcpt = bcstruct->inner_bc_array[pt].srcpt;
      const int dst_owner = globalidx3pt_to_chareidx3(dstpt, Nxx_plus_2NGHOSTS0, Nxx_plus_2NGHOSTS1, Nxx0chare, Nxx1chare, Nxx2chare, Nchare0,
                                                             Nchare1, Nchare2);
      const int src_owner = globalidx3pt_to_chareidx3(srcpt, Nxx_plus_2NGHOSTS0, Nxx_plus_2NGHOSTS1, Nxx0chare, Nxx1chare, Nxx2chare, Nchare0,
                                                             Nchare1, Nchare2);
      // if dstpt is in local grid
      if (dst_owner == idx3_this_chare) {
        // if srcpt is in local grid
        if (src_owner == idx3_this_chare) {
          bcstruct_chare->inner_bc_array[which_inner_chare].dstpt =
              globalidx3pt_to_localidx3pt(dstpt, Nxx_plus_2NGHOSTS0, Nxx_plus_2NGHOSTS1, Nxx0chare, Nxx1chare, Nxx2chare,
                                                   Nxx_plus_2NGHOSTS0chare, Nxx_plus_2NGHOSTS1chare, Nchare0, Nchare1, Nchare2);
          bcstruct_chare->inner_bc_array[which_inner_chare].srcpt =
              globalidx3pt_to_localidx3pt(srcpt, Nxx_plus_2NGHOSTS0, Nxx_plus_2NGHOSTS1, Nxx0chare, Nxx1chare, Nxx2chare,
                                                   Nxx_plus_2NGHOSTS0chare, Nxx_plus_2NGHOSTS1chare, Nchare0, Nchare1, Nchare2);
          // Also copy parity
          for (int i = 0; i < 10; ++i) {
            bcstruct_chare->inner_bc_array[which_inner_chare].parity[i] = bcstruct->inner_bc_array[pt].parity[i];
          }
          which_inner_chare++;
        // if srcpt is not in local grid
        } else {
          count_nonlocalinnerbc_srcpt_eachchare[src_owner]++;
        }
      // if dstpt is not in local grid
      } else {
        // if srcpt is in local grid
        if (src_owner == idx3_this_chare) {
          count_nonlocalinnerbc_dstpt_eachchare[dst_owner]++;
        }
      }
    }

    // Next set up nonlocalinnerbcstruct

    // dstpt is in local grid, srcpt is not in local grid, count number of src chares
    int count_src_chares = 0;
    for (int chareidx3 = 0; chareidx3 < tot_num_chares; chareidx3++) {
      if (count_nonlocalinnerbc_srcpt_eachchare[chareidx3] > 0) {
        count_src_chares++;
      }
    }
    // Set value
    nonlocalinnerbcstruct->tot_num_src_chares = count_src_chares;
    // Allocate memory
    nonlocalinnerbcstruct->idx3_of_src_chares = (int *restrict)malloc(sizeof(int) * count_src_chares);
    nonlocalinnerbcstruct->num_srcpts_each_chare = (int *restrict)malloc(sizeof(int) * count_src_chares);
    nonlocalinnerbcstruct->idx3chare_to_src_chare_id = (int *restrict)malloc(sizeof(int) * tot_num_chares);
    // Initialize idx3chare_to_src_chare_id to default value of -1
    for (int i = 0; i < tot_num_chares; i++) {
      nonlocalinnerbcstruct->idx3chare_to_src_chare_id[i] = -1;
    }
    // Set arrays in nonlocalinnerbcstruct
    count_src_chares = 0;
    for (int chareidx3 = 0; chareidx3 < tot_num_chares; chareidx3++) {
      if (count_nonlocalinnerbc_srcpt_eachchare[chareidx3] > 0) {
        nonlocalinnerbcstruct->idx3_of_src_chares[count_src_chares] = chareidx3;
        nonlocalinnerbcstruct->num_srcpts_each_chare[count_src_chares] = count_nonlocalinnerbc_srcpt_eachchare[chareidx3];
        nonlocalinnerbcstruct->idx3chare_to_src_chare_id[chareidx3] = count_src_chares;
        count_src_chares++;
      }
    }
    // Map src chare id and src pt id to a single id
    nonlocalinnerbcstruct-> map_srcchare_and_srcpt_id_to_linear_id = (int **)malloc(nonlocalinnerbcstruct->tot_num_src_chares * sizeof(int *));
    int current_index = 0;
    for (int src_chare_id = 0; src_chare_id < nonlocalinnerbcstruct->tot_num_src_chares; src_chare_id++) {
        nonlocalinnerbcstruct-> map_srcchare_and_srcpt_id_to_linear_id[src_chare_id] = (int *restrict)malloc(sizeof(int) * nonlocalinnerbcstruct->num_srcpts_each_chare[src_chare_id]);
        for (int srcpt_id = 0; srcpt_id < nonlocalinnerbcstruct->num_srcpts_each_chare[src_chare_id]; srcpt_id++) {
            nonlocalinnerbcstruct-> map_srcchare_and_srcpt_id_to_linear_id[src_chare_id][srcpt_id] = current_index;
            current_index++;
        }
    }
    // Allocate memory for globalidx3_srcpts
    nonlocalinnerbcstruct->globalidx3_srcpts = (int64_t **)malloc(nonlocalinnerbcstruct->tot_num_src_chares * sizeof(int64_t *));
    for (int src_chare_id = 0; src_chare_id < nonlocalinnerbcstruct->tot_num_src_chares; src_chare_id++) {
      nonlocalinnerbcstruct->globalidx3_srcpts[src_chare_id] = (int64_t *restrict)malloc(sizeof(int64_t) * nonlocalinnerbcstruct->num_srcpts_each_chare[src_chare_id]);
    }
    // Set globalidx3_srcpts and bcstruct_chare->inner_bc_array_nonlocal
    int count_nonlocalinnerbc_srcpt_each_src_chare[nonlocalinnerbcstruct->tot_num_src_chares] = {0};
    for (int pt = 0; pt < bcstruct->bc_info.num_inner_boundary_points; pt++) {
      const int64_t dstpt = bcstruct->inner_bc_array[pt].dstpt;
      const int64_t srcpt = bcstruct->inner_bc_array[pt].srcpt;
      const int dst_owner = globalidx3pt_to_chareidx3(dstpt, Nxx_plus_2NGHOSTS0, Nxx_plus_2NGHOSTS1, Nxx0chare, Nxx1chare, Nxx2chare, Nchare0,
                                                             Nchare1, Nchare2);
      const int src_owner = globalidx3pt_to_chareidx3(srcpt, Nxx_plus_2NGHOSTS0, Nxx_plus_2NGHOSTS1, Nxx0chare, Nxx1chare, Nxx2chare, Nchare0,
                                                             Nchare1, Nchare2);
      // if dstpt is in local grid
      if (dst_owner == idx3_this_chare) {
        const int chareidx3 = src_owner;
        // if srcpt is not in local grid
        if ( chareidx3 != idx3_this_chare) {
          const int src_chare_id = nonlocalinnerbcstruct->idx3chare_to_src_chare_id[chareidx3];
          nonlocalinnerbcstruct->globalidx3_srcpts[src_chare_id][count_nonlocalinnerbc_srcpt_each_src_chare[src_chare_id]] =  srcpt;
          const int linear_id = nonlocalinnerbcstruct-> map_srcchare_and_srcpt_id_to_linear_id[src_chare_id][count_nonlocalinnerbc_srcpt_each_src_chare[src_chare_id]];
          bcstruct_chare->inner_bc_array_nonlocal[linear_id].dstpt =
              globalidx3pt_to_localidx3pt(dstpt, Nxx_plus_2NGHOSTS0, Nxx_plus_2NGHOSTS1, Nxx0chare, Nxx1chare, Nxx2chare,
                                                   Nxx_plus_2NGHOSTS0chare, Nxx_plus_2NGHOSTS1chare, Nchare0, Nchare1, Nchare2);
          // Also copy parity
          for (int i = 0; i < 10; ++i) {
            bcstruct_chare->inner_bc_array_nonlocal[linear_id].parity[i] = bcstruct->inner_bc_array[pt].parity[i];
          }
          count_nonlocalinnerbc_srcpt_each_src_chare[src_chare_id]++;
        }
      }
    }
    // Next: dstpt is not in local grid, srcpt is in local grid, count number of dst chares
    int count_dst_chares = 0;
    for (int chareidx3 = 0; chareidx3 < tot_num_chares; chareidx3++) {
      if (count_nonlocalinnerbc_dstpt_eachchare[chareidx3] > 0) {
        count_dst_chares++;
      }
    }
    // Set value
    nonlocalinnerbcstruct->tot_num_dst_chares = count_dst_chares;
    // Allocate memory
    nonlocalinnerbcstruct->idx3chare_to_dst_chare_id = (int *restrict)malloc(sizeof(int) * tot_num_chares);
    nonlocalinnerbcstruct->num_srcpts_tosend_each_chare = (int *restrict)malloc(sizeof(int) * count_dst_chares);
    nonlocalinnerbcstruct->idx3_of_dst_chares = (int *restrict)malloc(sizeof(int) * count_dst_chares);
    // Initialize idx3chare_to_dst_chare_id to default value of -1
    for (int i = 0; i < tot_num_chares; i++) {
      nonlocalinnerbcstruct->idx3chare_to_dst_chare_id[i] = -1;
    }
    // Set arrays in nonlocalinnerbcstruct
    count_dst_chares = 0;
    for (int chareidx3 = 0; chareidx3 < tot_num_chares; chareidx3++) {
      if (count_nonlocalinnerbc_dstpt_eachchare[chareidx3] > 0) {
        nonlocalinnerbcstruct->idx3_of_dst_chares[count_dst_chares] = chareidx3;
        nonlocalinnerbcstruct->num_srcpts_tosend_each_chare[count_dst_chares] = count_nonlocalinnerbc_dstpt_eachchare[chareidx3];
        nonlocalinnerbcstruct->idx3chare_to_dst_chare_id[chareidx3] = count_dst_chares;
        count_dst_chares++;
      }
    }
    // Allocate memory for globalidx3_srcpts_tosend
    nonlocalinnerbcstruct->globalidx3_srcpts_tosend = (int64_t **)malloc(nonlocalinnerbcstruct->tot_num_dst_chares * sizeof(int64_t *));
    for (int dst_chare_id = 0; dst_chare_id < nonlocalinnerbcstruct->tot_num_dst_chares; dst_chare_id++) {
      nonlocalinnerbcstruct->globalidx3_srcpts_tosend[dst_chare_id] = (int64_t *restrict)malloc(sizeof(int64_t) * nonlocalinnerbcstruct->num_srcpts_tosend_each_chare[dst_chare_id]);
    }
  }

  ////////////////////////////////////////
  // STEP 2: SET UP OUTER BOUNDARY STRUCTS
  for (int which_gz = 0; which_gz < NGHOSTS; which_gz++) {
    for (int dirn = 0; dirn < 3; dirn++) {
      int num_pure_outer_boundary_points_chare = 0;
      if (bcstruct->bc_info.num_pure_outer_boundary_points[which_gz][dirn] > 0) {
        for (int idx2d = 0; idx2d < bcstruct->bc_info.num_pure_outer_boundary_points[which_gz][dirn]; idx2d++) {
          const short i0 = bcstruct->pure_outer_bc_array[dirn + (3 * which_gz)][idx2d].i0;
          const short i1 = bcstruct->pure_outer_bc_array[dirn + (3 * which_gz)][idx2d].i1;
          const short i2 = bcstruct->pure_outer_bc_array[dirn + (3 * which_gz)][idx2d].i2;
          const int64_t globalidx3 = IDX3GENERAL_64(i0, i1, i2, Nxx_plus_2NGHOSTS0, Nxx_plus_2NGHOSTS1);
          if (globalidx3pt_to_chareidx3(globalidx3, Nxx_plus_2NGHOSTS0, Nxx_plus_2NGHOSTS1, Nxx0chare, Nxx1chare, Nxx2chare, Nchare0, Nchare1,
                                              Nchare2) == idx3_this_chare) {
            num_pure_outer_boundary_points_chare++;
          }
        }
      }
      bcstruct_chare->bc_info.num_pure_outer_boundary_points[which_gz][dirn] = num_pure_outer_boundary_points_chare;
      bcstruct_chare->pure_outer_bc_array[dirn + (3 * which_gz)] = (outerpt_bc_struct *restrict)malloc(num_pure_outer_boundary_points_chare * sizeof(outerpt_bc_struct));
    }
  }

  for (int which_gz = 0; which_gz < NGHOSTS; which_gz++) {
    for (int dirn = 0; dirn < 3; dirn++) {
      int which_idx2d_chare = 0;
      if (bcstruct->bc_info.num_pure_outer_boundary_points[which_gz][dirn] > 0) {
        for (int idx2d = 0; idx2d < bcstruct->bc_info.num_pure_outer_boundary_points[which_gz][dirn]; idx2d++) {
          const short i0 = bcstruct->pure_outer_bc_array[dirn + (3 * which_gz)][idx2d].i0;
          const short i1 = bcstruct->pure_outer_bc_array[dirn + (3 * which_gz)][idx2d].i1;
          const short i2 = bcstruct->pure_outer_bc_array[dirn + (3 * which_gz)][idx2d].i2;
          const int64_t globalidx3 = IDX3GENERAL_64(i0, i1, i2, Nxx_plus_2NGHOSTS0, Nxx_plus_2NGHOSTS1);
          if (globalidx3pt_to_chareidx3(globalidx3, Nxx_plus_2NGHOSTS0, Nxx_plus_2NGHOSTS1, Nxx0chare, Nxx1chare, Nxx2chare, Nchare0, Nchare1,
                                              Nchare2) == idx3_this_chare) {
            // Copy face signs and precomputed geometry, then remap only the grid indices.
            bcstruct_chare->pure_outer_bc_array[dirn + (3 * which_gz)][which_idx2d_chare] = bcstruct->pure_outer_bc_array[dirn + (3 * which_gz)][idx2d];
            bcstruct_chare->pure_outer_bc_array[dirn + (3 * which_gz)][which_idx2d_chare].i0 = MAP_GLOBAL_TO_LOCAL_IDX0(chare_index[0], i0, Nxx0chare);
            bcstruct_chare->pure_outer_bc_array[dirn + (3 * which_gz)][which_idx2d_chare].i1 = MAP_GLOBAL_TO_LOCAL_IDX1(chare_index[1], i1, Nxx1chare);
            bcstruct_chare->pure_outer_bc_array[dirn + (3 * which_gz)][which_idx2d_chare].i2 = MAP_GLOBAL_TO_LOCAL_IDX2(chare_index[2], i2, Nxx2chare);
            which_idx2d_chare++;
          }
        }
      }
    }
  }
"""
    prefunc = ""
    if CoordSystem.startswith("GeneralRFM_inverse_fisheyeN"):
        includes.append("limits.h")
        desc = """Initialize chare boundary data by intersecting global outer faces with the chare grid.

Construct outer boundary points and their radial derivatives directly from
global and chare grid dimensions. This coordinate map has no inner boundaries.
Initialize the nonlocal lookup arrays to -1 for serialization.

@param[in] commondata Numbers of chares along each coordinate axis.
@param[in] params Global grid dimensions, coordinate minima, and grid spacings.
@param[in] params_chare Chare grid dimensions and inverse-fisheye parameters for radial derivatives.
@param[in] xx Coordinate arrays; unused by this specialization.
@param[in] bcstruct Global boundary data; unused and its contents need not be initialized.
@param[out] bcstruct_chare Chare boundary structure receiving allocated outer-point arrays and radial derivatives.
@param[out] nonlocalinnerbcstruct Empty inner-boundary structure with allocated chare lookup arrays.
@param[in] chare_index Three-dimensional chare index in the global decomposition.

@pre Output structures must not hold live allocations, since initialization overwrites them.
"""
        body = r"""
  // This Cartesian-topology map has no inner coordinate boundaries.
  // Intersect each global face with this chare's ownership box; never build
  // or scan the global boundary list. Preserve ghost-layer and face ordering.
  *bcstruct_chare = bc_struct{};
  *nonlocalinnerbcstruct = nonlocalinnerbc_struct{};
  const int nc[3] = {commondata->Nchare0, commondata->Nchare1, commondata->Nchare2};
  const int n[3] = {params_chare->Nxx0, params_chare->Nxx1, params_chare->Nxx2};
  if (MAX3(n[0], n[1], n[2]) > SHRT_MAX + 1 - 2 * NGHOSTS) {
    fprintf(stderr, "Local grid exceeds the range of short outer boundary indices\n");
    exit(EXIT_FAILURE);
  }
  const int nt[3] = {params->Nxx_plus_2NGHOSTS0, params->Nxx_plus_2NGHOSTS1, params->Nxx_plus_2NGHOSTS2};
  const int num_chares = nc[0]*nc[1]*nc[2];
  // PUP serializes these lookup arrays even when there are no inner boundaries.
  nonlocalinnerbcstruct->idx3chare_to_src_chare_id = (int *)malloc(sizeof(int)*num_chares);
  nonlocalinnerbcstruct->idx3chare_to_dst_chare_id = (int *)malloc(sizeof(int)*num_chares);
  for (int c=0; c<num_chares; c++) {
    nonlocalinnerbcstruct->idx3chare_to_src_chare_id[c] = -1;
    nonlocalinnerbcstruct->idx3chare_to_dst_chare_id[c] = -1;
  }
  for (int gz=0; gz<NGHOSTS; gz++) for (int dir=0; dir<3; dir++) {
    int bounds[2][3][2], count=0;
    for (int side=0; side<2; side++) {
      int size=1;
      for (int d=0; d<3; d++) {
        int lo=NGHOSTS-gz-(d<dir), hi=nt[d]-NGHOSTS+gz+(d<dir);
        if (d==dir) {
          lo = side ? nt[d]-NGHOSTS+gz : NGHOSTS-1-gz;
          hi = lo+1;
        }
        const int offset=chare_index[d]*n[d];
        const int owned_lo = chare_index[d]==0 ? 0 : offset+NGHOSTS;
        const int owned_hi = chare_index[d]==nc[d]-1 ? nt[d] : offset+n[d]+NGHOSTS;
        lo=NRPYMAX(lo,owned_lo); hi=NRPYMIN(hi,owned_hi);
        bounds[side][d][0]=lo-offset;
        bounds[side][d][1]=hi-offset;
        size *= NRPYMAX(0,hi-lo);
      } // END LOOP: for d over axes
      count += size;
    } // END LOOP: for side over faces
    bcstruct_chare->bc_info.num_pure_outer_boundary_points[gz][dir]=count;
    outerpt_bc_struct *points = count ? (outerpt_bc_struct *)malloc(sizeof(outerpt_bc_struct)*count) : NULL;
    bcstruct_chare->pure_outer_bc_array[3*gz+dir]=points;
    int pt=0;
    for (int side=0; side<2; side++)
      for (int i2=bounds[side][2][0]; i2<bounds[side][2][1]; i2++)
        for (int i1=bounds[side][1][0]; i1<bounds[side][1][1]; i1++)
          for (int i0=bounds[side][0][0]; i0<bounds[side][0][1]; i0++) {
            points[pt].i0=i0; points[pt].i1=i1; points[pt].i2=i2;
            points[pt].FACEX0=(dir==0)*(1-2*side);
            points[pt].FACEX1=(dir==1)*(1-2*side);
            points[pt].FACEX2=(dir==2)*(1-2*side);
            r_and_partial_xi_partial_r_derivs(params_chare, params->xxmin0 + (i0 + chare_index[0]*n[0] - NGHOSTS + 0.5)*params->dxx0, params->xxmin1 + (i1 + chare_index[1]*n[1] - NGHOSTS + 0.5)*params->dxx1, params->xxmin2 + (i2 + chare_index[2]*n[2] - NGHOSTS + 0.5)*params->dxx2, &points[pt].r, &points[pt].partial_x0_partial_r, &points[pt].partial_x1_partial_r, &points[pt].partial_x2_partial_r);
            r_and_partial_xi_partial_r_derivs(params_chare, params->xxmin0 + (i0 + chare_index[0]*n[0] - NGHOSTS + 0.5 + points[pt].FACEX0)*params->dxx0, params->xxmin1 + (i1 + chare_index[1]*n[1] - NGHOSTS + 0.5 + points[pt].FACEX1)*params->dxx1, params->xxmin2 + (i2 + chare_index[2]*n[2] - NGHOSTS + 0.5 + points[pt].FACEX2)*params->dxx2, &points[pt].r_int, &points[pt].partial_x0_partial_r_int, &points[pt].partial_x1_partial_r_int, &points[pt].partial_x2_partial_r_int);
            pt++;
          } // END LOOP: for i0 over face points
  } // END LOOP: for gz,dir over outer faces
"""
        prefunc = BHaH.CurviBoundaryConditions.apply_bcs_outerradiation_and_inner.setup_Cfunction_r_and_partial_xi_partial_r_derivs(
            CoordSystem
        )
    cfc.register_CFunction(
        prefunc=prefunc,
        includes=includes,
        desc=desc,
        cfunc_type=cfunc_type,
        CoordSystem_for_wrapper_func=CoordSystem,
        name=name,
        params=params,
        include_CodeParameters_h=False,
        body=body,
    )


def CurviBoundaryConditions_register_C_functions(
    set_of_CoordSystems: Set[str],
    radiation_BC_fd_order: int = 2,
    set_parity_on_aux: bool = False,
    enable_RK3_accumulation: bool = False,
) -> None:
    """
    Register various C functions responsible for handling boundary conditions.

    :param set_of_CoordSystems: Set of coordinate systems to use.
    :param radiation_BC_fd_order: Finite differencing order for the radiation boundary conditions. Default is 2.
    :param set_parity_on_aux: If True, set parity on auxiliary grid functions.
    :param enable_RK3_accumulation: Register radiation BCs for the fused second RK3 stage.
    """
    for CoordSystem in set_of_CoordSystems:
        # Register C function to set up the boundary condition struct.
        BHaH.CurviBoundaryConditions.bcstruct_set_up.register_CFunction_bcstruct_set_up(
            CoordSystem=CoordSystem
        )

        # Register C function to apply boundary conditions to both pure outer and inner boundary points.
        BHaH.CurviBoundaryConditions.apply_bcs_outerradiation_and_inner.register_CFunction_apply_bcs_outerradiation_and_inner(
            CoordSystem=CoordSystem,
            radiation_BC_fd_order=radiation_BC_fd_order,
        )
        if enable_RK3_accumulation:
            BHaH.CurviBoundaryConditions.apply_bcs_outerradiation_and_inner.register_CFunction_apply_bcs_outerradiation_and_inner_accumulate(
                CoordSystem=CoordSystem,
                radiation_BC_fd_order=radiation_BC_fd_order,
            )

    # Register C function to apply boundary conditions to inner-only boundary points.
    BHaH.CurviBoundaryConditions.apply_bcs_inner_only.register_CFunction_apply_bcs_inner_only()

    # Register C function to apply boundary conditions to inner-only boundary points for specific gfs.
    BHaH.CurviBoundaryConditions.apply_bcs_inner_only_specific_gfs.register_CFunction_apply_bcs_inner_only_specific_gfs()

    # Register C function to apply boundary conditions to nonlocal inner-only boundary points.
    register_CFunction_apply_bcs_inner_only_nonlocal()

    # Register C function to apply boundary conditions to outer-extrapolated and inner boundary points.
    BHaH.CurviBoundaryConditions.apply_bcs_outerextrap_and_inner.register_CFunction_apply_bcs_outerextrap_and_inner()

    # Register C function to apply boundary conditions to outer-extrapolated and inner boundary points for specific gfs.
    # Was once needed for psi4, now unused.
    # CurviBoundaryConditions.apply_bcs_outerextrap_and_inner.register_CFunction_apply_bcs_outerextrap_and_inner_specific_gfs()

    # Register bcstruct's contribution to griddata_struct:
    BHaH.griddata_commondata.register_griddata_commondata(
        __name__,
        "bc_struct bcstruct",
        "all data needed to perform boundary conditions in curvilinear coordinates",
    )

    # Register bcstruct's contribution to BHaH_defines.h:
    CBC_BHd_str = r"""
// NRPy Curvilinear Boundary Conditions: Core data structures
// Documented in: Tutorial-Start_to_Finish-Curvilinear_BCs.ipynb

typedef struct __innerpt_bc_struct__ {
  int64_t dstpt;  // dstpt is the 3D grid index IDX3S(i0,i1,i2) of the inner boundary point (i0,i1,i2)
  int64_t srcpt;  // srcpt is the 3D grid index (a la IDX3S) to which the inner boundary point maps
  int8_t parity[10];  // parity[10] is a calculation of dot products for the 10 independent parity types
} innerpt_bc_struct;

typedef struct __outerpt_bc_struct__ {
  short i0,i1,i2;  // the outer boundary point grid index (i0,i1,i2), on the 3D grid
  int8_t FACEX0,FACEX1,FACEX2;  // 1-byte integers that store
  //                               FACEX0,FACEX1,FACEX2 = +1, 0, 0 if on the i0=i0min face,
  //                               FACEX0,FACEX1,FACEX2 = -1, 0, 0 if on the i0=i0max face,
  //                               FACEX0,FACEX1,FACEX2 =  0,+1, 0 if on the i1=i2min face,
  //                               FACEX0,FACEX1,FACEX2 =  0,-1, 0 if on the i1=i1max face,
  //                               FACEX0,FACEX1,FACEX2 =  0, 0,+1 if on the i2=i2min face, or
  //                               FACEX0,FACEX1,FACEX2 =  0, 0,-1 if on the i2=i2max face,
  REAL r, partial_x0_partial_r, partial_x1_partial_r, partial_x2_partial_r;  // Geometry at the outer boundary point.
  REAL r_int, partial_x0_partial_r_int, partial_x1_partial_r_int, partial_x2_partial_r_int;  // Geometry at its nearest interior neighbour.
} outerpt_bc_struct;

typedef struct __bc_info_struct__ {
  int num_inner_boundary_points;  // stores total number of inner boundary points
  int num_inner_boundary_points_nonlocal;  // stores total number of inner boundary points that lie on another's grid
  int num_pure_outer_boundary_points[NGHOSTS][3];  // stores number of outer boundary points on each
  //                                                  ghostzone level and direction (update min and
  //                                                  max faces simultaneously on multiple cores)
  int bc_loop_bounds[NGHOSTS][6][6];  // stores outer boundary loop bounds. Unused after bcstruct_set_up()
} bc_info_struct;

typedef struct __bc_struct__ {
  innerpt_bc_struct *inner_bc_array;  // information needed for updating each inner boundary point
  innerpt_bc_struct *inner_bc_array_nonlocal;  // information needed for updating each nonlocal inner boundary point
  outerpt_bc_struct *pure_outer_bc_array[NGHOSTS*3]; // information needed for updating each outer
  //                                                             boundary point
  bc_info_struct bc_info;  // stores number of inner and outer boundary points, needed for setting loop
  //                          bounds and parallelizing over as many boundary points as possible.
} bc_struct;
"""
    # inter-chare communication assumes auxevol parity types are set
    CBC_BHd_str += BHaH.CurviBoundaryConditions.BHaH_defines.BHaH_defines_set_gridfunction_defines_with_parity_types(
        set_parity_on_aux=set_parity_on_aux,
        set_parity_on_auxevol=True,
        verbose=True,
    )
    # ~ BHaH_defines_h.register_BHaH_defines(__name__, CBC_BHd_str)
    BHaH.BHaH_defines_h.register_BHaH_defines(
        "nrpy.infrastructures.BHaH.CurviBoundaryConditions.BHaH_defines",
        CBC_BHd_str,
    )

    for CoordSystem in set_of_CoordSystems:
        # Register C function to set up the boundary condition struct for local chare grid.
        register_CFunction_bcstruct_chare_set_up(CoordSystem=CoordSystem)

    # Register temporary buffers for face data communication to griddata_struct:
    BHaH.griddata_commondata.register_griddata_commondata(
        __name__,
        "nonlocalinnerbc_struct nonlocalinnerbcstruct",
        "for communication of non-local inner boundary data across chares",
    )


if __name__ == "__main__":
    import doctest
    import sys

    results = doctest.testmod()

    if results.failed > 0:
        print(f"Doctest failed: {results.failed} of {results.attempted} test(s)")
        sys.exit(1)
    else:
        print(f"Doctest passed: All {results.attempted} test(s) passed")
