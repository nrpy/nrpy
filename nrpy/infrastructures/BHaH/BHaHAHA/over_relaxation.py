"""
Register function for over-relaxation.

Over-relaxation accelerates convergence toward the steady-state solution where the expansion function Theta = 0.

Author: Zachariah B. Etienne
        zachetie **at** gmail **dot* com
"""

import nrpy.c_function as cfc
from nrpy.infrastructures import BHaH


def register_CFunction_over_relaxation() -> None:
    """Register a C function to perform over relaxation."""
    includes = ["BHaH_defines.h", "BHaH_function_prototypes.h"]
    BHaH.griddata_commondata.register_griddata_commondata(
        __name__,
        "REAL *restrict h_p",
        "Previously stored horizon guess, used for linear extrapolated over-relaxation.",
        is_commondata=True,
    )
    BHaH.griddata_commondata.register_griddata_commondata(
        __name__,
        "REAL time_of_h_p",
        "Time at which previously stored horizon guess was stored.",
        is_commondata=True,
    )
    desc = """
Manages the over-relaxation process for the horizon function h(theta, phi) (denoted by HHGF) in the apparent horizon algorithm.
The function uses linear extrapolation based on the current horizon guess h and a previously computed guess h_p.
Over-relaxation accelerates convergence toward the steady-state solution where the expansion function Theta = 0,
which defines the apparent horizon.

After over-relaxation, the time derivative v(theta, phi) (denoted by VVGF) is reset to stabilize the dynamics
by enforcing partial_t h = 0.

@param[in,out] commondata Pointer to the common data structure containing global and diagnostic information.
@param[in,out] griddata Pointer to the grid data structure containing grid-level parameters and functions.
@note This function uses OpenMP for parallelization and incorporates grid-level diagnostics for monitoring and adjustments.
"""
    cfunc_type = "void"
    name = "over_relaxation"
    params = (
        "commondata_struct *restrict commondata, griddata_struct *restrict griddata"
    )
    cfunc_decorators = r"""
#ifdef __CUDACC__
__device__
#endif
"""
    body = r"""
#ifdef __CUDACC__
  // Set up cooperative group
  namespace cg = cooperative_groups;
  cg::grid_group gpu_grid = cg::this_grid();
  
  // Set up shared memory
  extern __shared__ REAL s;
#endif
  const int grid = 0;
  const params_struct *restrict params = &griddata[grid].params;
  REAL *restrict in_gfs = griddata[grid].gridfuncs.y_n_gfs;
  bhahaha_diagnostics_struct *restrict bhahaha_diags = commondata->bhahaha_diagnostics;

  // Dimensions of the computational grid including ghost zones.
  const int Nxx_plus_2NGHOSTS0 = params->Nxx_plus_2NGHOSTS0;
  const int Nxx_plus_2NGHOSTS1 = params->Nxx_plus_2NGHOSTS1;
  const int Nxx_plus_2NGHOSTS2 = params->Nxx_plus_2NGHOSTS2;


  const int iterations_per_M_scale = commondata->bhahaha_params_and_data->M_scale / commondata->dt;
  const int relax_every_nn = fmax(1.0, 0.25 * M_PI * iterations_per_M_scale);
  // Attempt over-relaxation every relax_every_nn iterations, provided t_p is valid.
  if (commondata->nn >= 3 * relax_every_nn && commondata->nn % relax_every_nn == 0 && commondata->time_of_h_p != 0) {
    // Interpolate data on the source grid using radial spokes for extrapolation.
#ifdef __CUDACC__
    gpu_grid.sync();
#endif
    bah_interpolation_1d_radial_spokes_on_3d_src_grid(&griddata[0].params, commondata, &griddata[0].gridfuncs.y_n_gfs[IDX4pt(HHGF, 0)], griddata[0].gridfuncs.auxevol_gfs);
#ifdef __CUDACC__
    gpu_grid.sync();
#endif 
    // Compute horizon diagnostics (area, centroid, and Theta norms).
    bah_diagnostics_area_centroid_and_Theta_norms(commondata, griddata);
#ifdef __CUDACC__
    gpu_grid.sync();
#endif
 
    REAL M_irr_orig = bhahaha_diags->Theta_Linf_times_M; // Original irreducible mass diagnostic value.
    REAL min_Theta_Linf_times_M = M_irr_orig;            // Track the minimum irreducible mass diagnostic value.
    REAL best_overstep = 0.0;                            // Track the optimal overstep value.

#ifdef __CUDACC__
    gpu_grid.sync();
#endif
    // Explore potential overstep values to accelerate convergence.
    for (REAL overstep = 2.0; overstep <= 1e4; overstep *= 1.2) {
#ifdef __CUDACC__
      gpu_grid.sync();
#endif
      LOOP("omp parallel for", i0, NGHOSTS, NGHOSTS+1, i1, 0, Nxx_plus_2NGHOSTS1, i2, 0, Nxx_plus_2NGHOSTS2) {
        const int idx3 = IDX3(i0, i1, i2);
        in_gfs[IDX4(HHGF, i0 + 1, i1, i2)] = in_gfs[IDX4(HHGF, i0, i1, i2)]; // Backup the current horizon value.

        // Perform linear extrapolation to compute an overstep for h(theta, phi).
        const REAL y_prev = commondata->h_p[IDX3(i0, i1, i2)], y_curr = in_gfs[IDX4(HHGF, i0, i1, i2)];
        const REAL t_prev = commondata->time_of_h_p, t_curr = commondata->time;
        const REAL dst_time = t_prev + overstep * (t_curr - t_prev);
        in_gfs[IDX4pt(HHGF, idx3)] = y_curr + (y_prev - y_curr) * (dst_time - t_curr) / (t_prev - t_curr);
      } // END LOOP: for i0/i1/i2 over overstep gridpoints.
      END_LOOP;  

#ifdef __CUDACC__
      gpu_grid.sync();
#endif
      // Recompute diagnostics after applying the overstep.
      bah_interpolation_1d_radial_spokes_on_3d_src_grid(&griddata[0].params, commondata, &griddata[0].gridfuncs.y_n_gfs[IDX4pt(HHGF, 0)], griddata[0].gridfuncs.auxevol_gfs);
#ifdef __CUDACC__
      gpu_grid.sync(); 
#endif
      int tmp_error_flag = commondata->error_flag;
#ifdef __CUDACC__
      gpu_grid.sync(); 
#endif
      if (tmp_error_flag == 0) {
        bah_diagnostics_area_centroid_and_Theta_norms(commondata, griddata); // Update diagnostics.
      } else {
        // Reset any errors that are raised.
#ifdef __CUDACC__
        CUDA_ONE_THREAD(gpu_grid) {
#endif         
          commondata->error_flag = BHAHAHA_SUCCESS;
#ifdef __CUDACC__
        } //End global variable modification
        END_CUDA_ONE_THREAD; 
#endif
      }
#ifdef __CUDACC__
      gpu_grid.sync();
#endif

      LOOP("omp parallel for", i0, NGHOSTS, NGHOSTS+1, i1, 0, Nxx_plus_2NGHOSTS1, i2, 0, Nxx_plus_2NGHOSTS2) {
        in_gfs[IDX4(HHGF, i0, i1, i2)] = in_gfs[IDX4(HHGF, i0 + 1, i1, i2)]; // Revert horizon values to their original state.
      } // END LOOP: for i0/i1/i2 over reverted horizon values
      END_LOOP;  
#ifdef __CUDACC__
      gpu_grid.sync();
#endif
    
      // Update the best overstep if diagnostics improve significantly.
      //printf("theta_Linf_times_M for %f: %f, %f\n", overstep, bhahaha_diags->Theta_Linf_times_M, min_Theta_Linf_times_M);
      if (bhahaha_diags->Theta_Linf_times_M < min_Theta_Linf_times_M ) {
        best_overstep = overstep;
        min_Theta_Linf_times_M = bhahaha_diags->Theta_Linf_times_M;
#ifdef __CUDACC__
        CUDA_ONE_THREAD(gpu_grid) {
#endif
          if (commondata->bhahaha_params_and_data->verbosity_level == 2)
            printf("# Iteration %d: Best overstep factor = %e, Improvement ratio = %.15e\n", commondata->nn, best_overstep,
                 fabs(M_irr_orig - min_Theta_Linf_times_M) / M_irr_orig);
#ifdef __CUDACC__
        } //End global variable modification
        END_CUDA_ONE_THREAD; 
#endif
      } else {
        break; // Exit loop early if no further improvement is found.
      } // END IF: overstep resulted in a reduced error.
    } // END LOOP: for overstep_idx over canidate oversteps

    // Apply the best overstep if it significantly improves convergence.
    
    //printf("radii: %f, %f\n", commondata->min_radius_wrt_grid_center, commondata->max_radius_wrt_grid_center);
    //printf("\nBESTOVERSTEP: %f\n", best_overstep); 
    if (best_overstep != 0.0 && fabs(M_irr_orig - min_Theta_Linf_times_M) / M_irr_orig > 5e-5) {
      LOOP("omp parallel for", i0, NGHOSTS, NGHOSTS+1, i1, 0, Nxx_plus_2NGHOSTS1, i2, 0, Nxx_plus_2NGHOSTS2) {
        const int idx3 = IDX3(i0, i1, i2);
        // Perform linear extrapolation to compute an overstep for h(theta, phi).
        const REAL y_prev = commondata->h_p[IDX3(i0, i1, i2)], y_curr = in_gfs[IDX4(HHGF, i0, i1, i2)];
        const REAL t_prev = commondata->time_of_h_p, t_curr = commondata->time;
        const REAL dst_time = t_prev + best_overstep * (t_curr - t_prev);
        in_gfs[IDX4pt(HHGF, idx3)] = y_curr + (y_prev - y_curr) * (dst_time - t_curr) / (t_prev - t_curr);
  
        // Update v(theta, phi) to reset time dynamics.
        in_gfs[IDX4(VVGF, i0, i1, i2)] = commondata->eta_damping * in_gfs[IDX4(HHGF, i0, i1, i2)];
      } // END LOOP: for i0/i1/i2 over grid interior
      END_LOOP; 
#ifdef __CUDACC__
      gpu_grid.sync();
#endif
    } // END IF: Apply the optimal overstep 

    // Since over-relaxation was successful, we need to update the surface on which the metric
    //    is interpolated, and the CFL-limited timestep.
    // Interpolate metric to over-relaxed surface.
#ifdef __CUDACC__
    gpu_grid.sync();
#endif
    bah_interpolation_1d_radial_spokes_on_3d_src_grid(&griddata[0].params, commondata, &griddata[grid].gridfuncs.y_n_gfs[IDX4pt(HHGF, 0)], griddata[0].gridfuncs.auxevol_gfs);
#ifdef __CUDACC__
    gpu_grid.sync();
#endif
    // Update the timestep based on the CFL condition on the current surface.
    bah_cfl_limited_timestep_based_on_h_equals_r(commondata, griddata);
#ifdef __CUDACC__
    gpu_grid.sync();
#endif

    // Reset the stored horizon guess h_p and its time t_p.
    LOOP("omp parallel for", i0, NGHOSTS, NGHOSTS+1, i1, 0, Nxx_plus_2NGHOSTS1, i2, 0, Nxx_plus_2NGHOSTS2) {
      commondata->h_p[IDX3(i0, i1, i2)] = 0.0; //
    } //END LOOP: i0/i1/i2 over all gridpoints 
    END_LOOP; 
#ifdef __CUDACC__
    gpu_grid.sync();
    CUDA_ONE_THREAD(gpu_grid) {
#endif
      commondata->time_of_h_p = 0.0; // Reset time for h_p.
#ifdef __CUDACC__
    } //End global variable modification
    END_CUDA_ONE_THREAD; 
    gpu_grid.sync();
#endif
    return;
  } // END IF: Overstep logic.

  // Update the stored horizon guess h_p every relax_every_nn iterations.

#ifdef __CUDACC__
  gpu_grid.sync();
#endif
  if (commondata->nn % relax_every_nn == 0) {
    LOOP("omp parallel for", i0, NGHOSTS, NGHOSTS+1, i1, 0, Nxx_plus_2NGHOSTS1, i2, 0, Nxx_plus_2NGHOSTS2) {
      commondata->h_p[IDX3(i0, i1, i2)] = in_gfs[IDX4pt(HHGF, IDX3(i0, i1, i2))];
    } // END LOOP: i0/i1/i2 over all gridpoints
    END_LOOP; 
#ifdef __CUDACC__
    gpu_grid.sync();
    CUDA_ONE_THREAD(gpu_grid) {
#endif
      commondata->time_of_h_p = commondata->time; // Update time for h_p.
#ifdef __CUDACC__
    } //End global variable modification
    END_CUDA_ONE_THREAD; 
#endif
  } // END IF: nn % relax_every_nn == 0
#ifdef __CUDACC__
  gpu_grid.sync();
#endif
"""
    cfc.register_CFunction(
        subdirectory="",
        includes=includes,
        desc=desc,
        cfunc_type=cfunc_type,
        name=name,
        params=params,
        include_CodeParameters_h=False,
        cfunc_decorators=cfunc_decorators,
        body=body,
    )
