#include "BHaH_defines.h"

/**
 * Given Cartesian point (x,y,z), this function unshifts the grid back to the origin to output the corresponding
 *             (xx0,xx1,xx2) and the "closest" (i0,i1,i2) for the given grid. The index output may be NULL when only logical coordinates are needed.
 */
__host__ __device__ void Cart_to_xx_and_nearest_i0i1i2_assume_valid__rfm__SinhCylindricalv2n2(const params_struct *restrict params,
                                                                                              const REAL xCart[3], REAL xx[3],
                                                                                              int Cart_to_i0i1i2[3]) {
  // Set (Cartx, Carty, Cartz) relative to the global (as opposed to local) grid.
  //   This local grid may be offset from the origin by adjusting
  //   (Cart_originx, Cart_originy, Cart_originz) to nonzero values.
  REAL Cartx = xCart[0];
  REAL Carty = xCart[1];
  REAL Cartz = xCart[2];

  // Set the origin, (Cartx, Carty, Cartz) = (0, 0, 0), to the center of the local grid patch.
  Cartx -= params->Cart_originx;
  Carty -= params->Cart_originy;
  Cartz -= params->Cart_originz;
  {
    // First compute analytical coordinate inversions:
    /*
     *  Original SymPy expression:
     *  "xx[1] = atan2(Carty, Cartx)"
     */
    xx[1] = atan2(Carty, Cartx);

    // Next perform safeguarded Newton-Raphson iterations as needed:
    const int ITER_MAX = 128;

    {
      int tolerance_has_been_met = 0;
      REAL xx0_lo = params->xxmin0;
      REAL xx0_hi = params->xxmax0;
      REAL xx0 = xx0_lo;
      REAL f_of_xx0_lo = 0.0, f_of_xx0_hi = 0.0;
      // Evaluate both bracket endpoints before the Newton iterations.
      for (int iter = -2; iter < ITER_MAX; ++iter) {
        REAL f_of_xx0, fprime_of_xx0;

        {
          const REAL tmp0 = (1.0 / (params->SINHWRHO));
          const REAL tmp6 = params->AMPLRHO - params->rho_slope;
          const REAL tmp5 = (1.0 / (exp(tmp0) - exp(-tmp0)));
          const REAL tmp2 = exp(-tmp0 * xx0);
          const REAL tmp3 = exp(tmp0 * xx0);
          const REAL tmp7 = tmp5 * tmp6 * ((xx0) * (xx0));
          const REAL tmp4 = tmp3 - tmp2;
          f_of_xx0 = params->rho_slope * xx0 + tmp4 * tmp7 - sqrt(((Cartx) * (Cartx)) + ((Carty) * (Carty)));
          fprime_of_xx0 = params->rho_slope + 2 * tmp4 * tmp5 * tmp6 * xx0 + tmp7 * (tmp0 * tmp2 + tmp0 * tmp3);

        } // END BLOCK: coordinate map residual and derivative
        if (!isfinite(f_of_xx0))
          break;
        if (f_of_xx0 == (REAL)0.0) {
          tolerance_has_been_met = 1;
          break;
        } // END IF: exact root
        if (iter == -2) {
          f_of_xx0_lo = f_of_xx0;
          xx0 = xx0_hi;
          continue;
        } // END IF: lower endpoint evaluated
        if (iter == -1) {
          f_of_xx0_hi = f_of_xx0;
          if ((f_of_xx0_lo < 0.0) == (f_of_xx0_hi < 0.0))
            break;
        } // END IF: upper endpoint evaluated
        else if ((f_of_xx0_lo < 0.0) == (f_of_xx0 < 0.0)) {
          xx0_lo = xx0;
          f_of_xx0_lo = f_of_xx0;
        } // END ELSE IF: replace lower endpoint
        else {
          xx0_hi = xx0;
          f_of_xx0_hi = f_of_xx0;
        } // END ELSE: replace upper endpoint

        const REAL midpoint = xx0_lo + (REAL)0.5 * (xx0_hi - xx0_lo);
        if (midpoint == xx0_lo || midpoint == xx0_hi) {
          // The sign change lies between adjacent logical coordinates.
          xx0 = fabs(f_of_xx0_lo) <= fabs(f_of_xx0_hi) ? xx0_lo : xx0_hi;
          tolerance_has_been_met = 1;
          break;
        } // END IF: bracket resolved to the precision of REAL
        if (iter >= 0 && isfinite(fprime_of_xx0) && fprime_of_xx0 != (REAL)0.0) {
          const REAL newton = xx0 - f_of_xx0 / fprime_of_xx0;
          if (newton == xx0) {
            // The Newton correction is below the precision of the logical coordinate.
            tolerance_has_been_met = 1;
            break;
          } // END IF: converged in logical coordinates
          if (newton > xx0_lo && newton < xx0_hi) {
            xx0 = newton;
            continue;
          } // END IF: Newton step stays inside the bracket
        } // END IF: attempt a Newton step
        xx0 = midpoint;
      } // END LOOP: safeguarded Newton iterations for xx0
      if (!tolerance_has_been_met) {
#ifdef __CUDA_ARCH__
        printf("ERROR: safeguarded Newton-Raphson failed for SinhCylindricalv2n2: xx0=%.15e, x,y,z = %.15e %.15e %.15e\n", (double)xx0, (double)Cartx,
               (double)Carty, (double)Cartz);
        asm("trap;");
#else
        fprintf(stderr, "ERROR: safeguarded Newton-Raphson failed for SinhCylindricalv2n2: xx0=%.15e, x,y,z = %.15e %.15e %.15e\n", (double)xx0,
                (double)Cartx, (double)Carty, (double)Cartz);
        exit(1);
#endif
      } // END IF: safeguarded Newton-Raphson failed
      xx[0] = xx0;
    } // END BLOCK: inverse coordinate xx0

    {
      int tolerance_has_been_met = 0;
      REAL xx2_lo = params->xxmin2;
      REAL xx2_hi = params->xxmax2;
      REAL xx2 = xx2_lo;
      REAL f_of_xx2_lo = 0.0, f_of_xx2_hi = 0.0;
      // Evaluate both bracket endpoints before the Newton iterations.
      for (int iter = -2; iter < ITER_MAX; ++iter) {
        REAL f_of_xx2, fprime_of_xx2;

        {
          const REAL tmp0 = (1.0 / (params->SINHWZ));
          const REAL tmp6 = params->AMPLZ - params->z_slope;
          const REAL tmp5 = (1.0 / (exp(tmp0) - exp(-tmp0)));
          const REAL tmp2 = exp(-tmp0 * xx2);
          const REAL tmp3 = exp(tmp0 * xx2);
          const REAL tmp7 = tmp5 * tmp6 * ((xx2) * (xx2));
          const REAL tmp4 = tmp3 - tmp2;
          f_of_xx2 = -Cartz + params->z_slope * xx2 + tmp4 * tmp7;
          fprime_of_xx2 = params->z_slope + 2 * tmp4 * tmp5 * tmp6 * xx2 + tmp7 * (tmp0 * tmp2 + tmp0 * tmp3);

        } // END BLOCK: coordinate map residual and derivative
        if (!isfinite(f_of_xx2))
          break;
        if (f_of_xx2 == (REAL)0.0) {
          tolerance_has_been_met = 1;
          break;
        } // END IF: exact root
        if (iter == -2) {
          f_of_xx2_lo = f_of_xx2;
          xx2 = xx2_hi;
          continue;
        } // END IF: lower endpoint evaluated
        if (iter == -1) {
          f_of_xx2_hi = f_of_xx2;
          if ((f_of_xx2_lo < 0.0) == (f_of_xx2_hi < 0.0))
            break;
        } // END IF: upper endpoint evaluated
        else if ((f_of_xx2_lo < 0.0) == (f_of_xx2 < 0.0)) {
          xx2_lo = xx2;
          f_of_xx2_lo = f_of_xx2;
        } // END ELSE IF: replace lower endpoint
        else {
          xx2_hi = xx2;
          f_of_xx2_hi = f_of_xx2;
        } // END ELSE: replace upper endpoint

        const REAL midpoint = xx2_lo + (REAL)0.5 * (xx2_hi - xx2_lo);
        if (midpoint == xx2_lo || midpoint == xx2_hi) {
          // The sign change lies between adjacent logical coordinates.
          xx2 = fabs(f_of_xx2_lo) <= fabs(f_of_xx2_hi) ? xx2_lo : xx2_hi;
          tolerance_has_been_met = 1;
          break;
        } // END IF: bracket resolved to the precision of REAL
        if (iter >= 0 && isfinite(fprime_of_xx2) && fprime_of_xx2 != (REAL)0.0) {
          const REAL newton = xx2 - f_of_xx2 / fprime_of_xx2;
          if (newton == xx2) {
            // The Newton correction is below the precision of the logical coordinate.
            tolerance_has_been_met = 1;
            break;
          } // END IF: converged in logical coordinates
          if (newton > xx2_lo && newton < xx2_hi) {
            xx2 = newton;
            continue;
          } // END IF: Newton step stays inside the bracket
        } // END IF: attempt a Newton step
        xx2 = midpoint;
      } // END LOOP: safeguarded Newton iterations for xx2
      if (!tolerance_has_been_met) {
#ifdef __CUDA_ARCH__
        printf("ERROR: safeguarded Newton-Raphson failed for SinhCylindricalv2n2: xx2=%.15e, x,y,z = %.15e %.15e %.15e\n", (double)xx2, (double)Cartx,
               (double)Carty, (double)Cartz);
        asm("trap;");
#else
        fprintf(stderr, "ERROR: safeguarded Newton-Raphson failed for SinhCylindricalv2n2: xx2=%.15e, x,y,z = %.15e %.15e %.15e\n", (double)xx2,
                (double)Cartx, (double)Carty, (double)Cartz);
        exit(1);
#endif
      } // END IF: safeguarded Newton-Raphson failed
      xx[2] = xx2;
    } // END BLOCK: inverse coordinate xx2

    // A NULL index output requests logical coordinates only. In particular,
    // recoverable callers use this path to validate logical coordinates before
    // performing any floating-to-integer conversion.
    if (Cart_to_i0i1i2 == NULL)
      return;

    // Find the nearest grid indices (i0, i1, i2) for the given Cartesian coordinates (x, y, z).
    // Assuming a cell-centered grid, which follows the pattern:
    //   xx0[i0] = params->xxmin0 + ((REAL)(i0 - NGHOSTS) + 0.5) * params->dxx0
    // The index i0 can be derived as:
    //   i0 = (xx0[i0] - params->xxmin0) / params->dxx0 - 0.5 + NGHOSTS
    // Now, including typecasts:
    //   i0 = (int)((xx[0] - params->xxmin0) / params->dxx0 - 0.5 + (REAL)NGHOSTS)
    // C integer conversion truncates toward zero. For valid in-domain cell-centered
    // coordinates, adding 0.5 converts the center-based quantity to the nearest index:
    //   i0 = (int)((xx[0] - params->xxmin0) / params->dxx0 - 0.5 + (REAL)NGHOSTS + 0.5)
    // The 0.5 values cancel out:
    //   i0 =           (int)( ( xx[0] - params->xxmin0 ) / params->dxx0 + (REAL)NGHOSTS )
    Cart_to_i0i1i2[0] = (int)((xx[0] - params->xxmin0) / params->dxx0 + (REAL)NGHOSTS);
    Cart_to_i0i1i2[1] = (int)((xx[1] - params->xxmin1) / params->dxx1 + (REAL)NGHOSTS);
    Cart_to_i0i1i2[2] = (int)((xx[2] - params->xxmin2) / params->dxx2 + (REAL)NGHOSTS);
  } // END BLOCK: Cartesian-to-grid conversion
} // END FUNCTION: Cart_to_xx_and_nearest_i0i1i2_assume_valid__rfm__SinhCylindricalv2n2
