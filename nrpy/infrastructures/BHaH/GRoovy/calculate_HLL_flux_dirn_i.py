"""
C function to generate HLL fluxes along a chosen coordinate direction.

Author: Terrence Pierre Jacques
        terrencepierrej **at** gmail **dot* com
"""

from inspect import currentframe as cfr
from types import FrameType as FT
from typing import Union, cast

import sympy as sp

import nrpy.c_codegen as ccg
import nrpy.c_function as cfc
import nrpy.grid as gri
import nrpy.helpers.parallel_codegen as pcg
import nrpy.indexedexp as ixp
from nrpy.equations.grhd.characteristic_speeds import find_cmax_cmin
from nrpy.equations.grhd.HLL_fluxes import calculate_HLL_fluxes
from nrpy.infrastructures.BHaH.GRoovy import fluid
from nrpy.infrastructures.BHaH.GRoovy.interpolate_metric_gfs_to_cell_faces import (
    read_face_metric,
    rescaled_metric_prefunc,
)


def register_CFunction_calculate_HLL_flux_dirn_i(
    flux_dirn: int,
    enable_intrinsics: bool,
    enable_GoldenKernels: bool = False,
    evolving_temperature: bool = False,
    evolving_entropy: bool = False,
) -> Union[None, pcg.NRPyEnv_type]:
    """
    Register the HLL flux routine for one flux direction.

    :param flux_dirn: Flux direction.
    :param enable_intrinsics: Whether to enable SIMD.
    :param enable_GoldenKernels: Boolean to enable Golden Kernels.
    :param evolving_temperature: Whether temperature and electron fraction are
        evolved.
    :param evolving_entropy: Whether entropy is evolved.
    :return: None if in registration phase, else the updated NRPy environment.

    Note: We do not take the coordinate system as input.
    This is because in the reference metric formulation of
    the GRHD equations, the symbolic expressions of
    rescaled quantities in some non-Cartesian basis are
    equivalent to the expressions in the Cartesian basis.
    Therefore, we opt to avoid possible issues with scale-factor
    cancellations by constructing all the expressions in the
    Cartesian basis. Note also that we also ensure that the
    coordinates xx0, xx1, xx2 are not defined in the resulting
    C functions, since we don't need to compute scale factors.
    """
    # Step 1: Register the function with NRPy's parallel codegen infrastructure.
    fluid.check_config(simd=enable_intrinsics)
    if pcg.pcg_registration_phase():
        pcg.register_func_call(f"{__name__}.{cast(FT, cfr()).f_code.co_name}", locals())
        return None

    # Step 2: Set up C function headers, description, and parameters.
    includes = ["BHaH_defines.h", "BHaH_function_prototypes.h", "<float.h>"]
    desc = (
        "Compute HLL fluxes on the "
        + str(flux_dirn)
        + "-face for the GRHD evolution variables."
    )
    cfunc_type = "void"
    name = "calculate_HLL_fluxes_direction_" + str(flux_dirn)
    params = (
        "const commondata_struct *restrict commondata, "
        "const params_struct *restrict params, "
        "const ghl_eos_parameters *restrict eos, "
        "REAL *restrict auxevol_gfs"
    )

    # Step 3: Use the EOS-corrected local state throughout the Riemann solve.
    pre_body = "const int index = IDX3(i0,i1,i2);\n" + read_face_metric()
    for side in ("R", "L"):
        suffix = side.lower()
        state = f"prims_{suffix}"
        pre_body += f"""
        ghl_primitive_quantities {state} = {{0}};
        {state}.rho = auxevol_gfs[IDX4pt(RHOB_{side}GF, index)];
        {state}.press = auxevol_gfs[IDX4pt(P_{side}GF, index)];
        {state}.u0 = auxevol_gfs[IDX4pt(U4{side}UTGF, index)];
"""
        for i in range(3):
            pre_body += f"{state}.vU[{i}] = auxevol_gfs[IDX4pt(RESCALEDV{side}U{i}GF, index)];\n"
        if evolving_entropy:
            pre_body += rf"""
        {state}.entropy = auxevol_gfs[IDX4pt(S_{side}GF, index)];
        if (!isfinite({state}.entropy))
          ghl_error("Nonfinite {side} entropy at (%d,%d,%d)\n", i0,i1,i2);
"""
        if evolving_temperature:
            pre_body += rf"""
        {state}.Y_e = auxevol_gfs[IDX4pt(YE_{side}GF, index)];
        {state}.temperature = auxevol_gfs[IDX4pt(TEMPERATURE_{side}GF, index)];
        if (!isfinite({state}.Y_e) || !isfinite({state}.temperature) || {state}.temperature <= 0.0)
          ghl_error("Invalid {side} table inputs at (%d,%d,%d)\n", i0,i1,i2);
"""
        pre_body += rf"""
        double h_{suffix} = NAN, cs2_{suffix} = NAN;
        if (!isfinite({state}.rho) || {state}.rho <= 0.0 ||
            !isfinite({state}.u0) || {state}.u0 <= 0.0 ||
            !isfinite({state}.vU[0]) || !isfinite({state}.vU[1]) || !isfinite({state}.vU[2]) ||
            ghl_compute_h_and_cs2(eos, &{state}, &h_{suffix}, &cs2_{suffix}) != ghl_success ||
            !isfinite({state}.rho) || {state}.rho <= 0.0 ||
            !isfinite({state}.press) || {state}.press < 0.0 ||
            !isfinite(h_{suffix}) || h_{suffix} <= 0.0 ||
            !isfinite(cs2_{suffix}) || cs2_{suffix} < -8.0*DBL_EPSILON || cs2_{suffix} > 1.0 + 8.0*DBL_EPSILON)
          ghl_error("Invalid {side} HLL state at (%d,%d,%d), direction {flux_dirn}\n", i0,i1,i2);
        // Allow roundoff at the endpoints of the causal sound-speed range.
        cs2_{suffix} = fmin(1.0, fmax(0.0, cs2_{suffix}));
"""

    # Step 4: The determinant of the interpolated conformal metric may differ
    # from unity. Use the physical rescaled face volume for all currents.
    alpha_face = sp.Symbol("metric.lapse", real=True)
    e6phi_face = sp.Symbol("metric.sqrt_detgamma", real=True)
    gamma_faceDD = ixp.zerorank2()
    beta_faceU = ixp.zerorank1()
    u4rU = ixp.zerorank1(dimension=4)
    u4lU = ixp.zerorank1(dimension=4)
    u4rU[0], u4lU[0] = sp.symbols("prims_r.u0 prims_l.u0", real=True)
    for i in range(3):
        beta_faceU[i] = sp.Symbol(f"metric.betaU[{i}]", real=True)
        for j in range(i, 3):
            gamma_faceDD[i][j] = gamma_faceDD[j][i] = sp.Symbol(
                f"metric.gammaDD[{i}][{j}]", real=True
            )
        u4rU[i + 1] = u4rU[0] * sp.Symbol(f"prims_r.vU[{i}]", real=True)
        u4lU[i + 1] = u4lU[0] * sp.Symbol(f"prims_l.vU[{i}]", real=True)

    rho_b_r, rho_b_l = sp.symbols("prims_r.rho prims_l.rho", real=True)
    Ye_r, Ye_l = sp.symbols("prims_r.Y_e prims_l.Y_e", real=True)
    S_r, S_l = sp.symbols("prims_r.entropy prims_l.entropy", real=True)
    P_r, P_l = sp.symbols("prims_r.press prims_l.press", real=True)
    h_r, h_l, cs2_r, cs2_l = sp.symbols("h_r h_l cs2_r cs2_l", real=True)
    speeds = find_cmax_cmin(
        flux_dirn, gamma_faceDD, beta_faceU, alpha_face, u4rU, u4lU, cs2_r, cs2_l
    )
    pre_body += "double cmin, cmax;\n" + ccg.c_codegen(
        list(speeds),
        ["cmin", "cmax"],
        verbose=False,
        enable_GoldenKernels=enable_GoldenKernels,
    )
    pre_body += r"""
    const double scale = fmax(1.0, fmax(fabs(cmin), fabs(cmax)));
    if (!isfinite(cmin) || !isfinite(cmax) ||
        cmin < -DBL_EPSILON*scale || cmax < -DBL_EPSILON*scale)
      ghl_error("Invalid HLL speeds at (%d,%d,%d) (%g,%g)\n", i0,i1,i2,cmin,cmax);
    cmin = fmax(cmin, 0.0);
    cmax = fmax(cmax, 0.0);
    if (cmin > DBL_MAX - cmax)
      ghl_error("HLL speed sum overflow at (%d,%d,%d)\n", i0,i1,i2);
    // Use GRHayL's tiny symmetric speeds, preserving purely one-sided transport.
    const bool one_sided = (cmin == 0.0) != (cmax == 0.0);
    if (!one_sided && cmin + cmax < 1e-100)
      cmin = cmax = 1e-100;
    const double sum = cmin + cmax;
    if (!isfinite(sum) || sum <= 0.0)
      ghl_error("Invalid HLL speed sum at (%d,%d,%d)\n", i0,i1,i2);
    const double wmin = cmin / sum, wmax = cmax / sum;
    // Multiply the larger weight by the smaller speed to avoid product overflow.
    const double dissipation = cmin < cmax ? cmin*wmax : cmax*wmin;
    if (!isfinite(wmin) || !isfinite(wmax) || !isfinite(dissipation))
      ghl_error("Invalid HLL weights at (%d,%d,%d)\n", i0,i1,i2);
"""
    # Step 5: Build the symbolic HLL flux expressions.
    (
        rho_star_HLL_flux,
        Ye_star_HLL_flux,
        S_star_HLL_flux,
        tau_tilde_HLL_flux,
        rescaledStilde_flux_HLLD,
    ) = calculate_HLL_fluxes(
        flux_dirn,
        alpha_face,
        gamma_faceDD,
        beta_faceU,
        e6phi_face,
        u4rU,
        u4lU,
        rho_b_r,
        rho_b_l,
        Ye_r,
        Ye_l,
        S_r,
        S_l,
        P_r,
        P_l,
        h_r,
        h_l,
        cs2_r,
        cs2_l,
        evolving_temperature=evolving_temperature,
        wave_weights=sp.symbols("wmin wmax dissipation", real=True),
    )

    output_vars = [
        rho_star_HLL_flux,
        tau_tilde_HLL_flux,
        rescaledStilde_flux_HLLD[0],
        rescaledStilde_flux_HLLD[1],
        rescaledStilde_flux_HLLD[2],
    ]
    vars_grid_access = [
        gri.BHaHGridFunction.access_gf(
            "rho_star_HLL_flux", gf_array_name="auxevol_gfs"
        ),
        gri.BHaHGridFunction.access_gf(
            "tau_tilde_HLL_flux", gf_array_name="auxevol_gfs"
        ),
        gri.BHaHGridFunction.access_gf(
            "rescaledstilde_flux_HLLD0", gf_array_name="auxevol_gfs"
        ),
        gri.BHaHGridFunction.access_gf(
            "rescaledstilde_flux_HLLD1", gf_array_name="auxevol_gfs"
        ),
        gri.BHaHGridFunction.access_gf(
            "rescaledstilde_flux_HLLD2", gf_array_name="auxevol_gfs"
        ),
    ]

    if evolving_temperature:
        output_vars.append(Ye_star_HLL_flux)
        vars_grid_access.append(
            gri.BHaHGridFunction.access_gf(
                "Ye_star_HLL_flux", gf_array_name="auxevol_gfs"
            )
        )

    if evolving_entropy:
        output_vars.append(S_star_HLL_flux)
        vars_grid_access.append(
            gri.BHaHGridFunction.access_gf(
                "S_star_HLL_flux", gf_array_name="auxevol_gfs"
            )
        )

    # Check all active components before flux divergence reads the face.
    invalid_flux = " || ".join(f"!isfinite({output})" for output in vars_grid_access)

    # Step 6: Wrap the pointwise HLL solve in the BH@H loop.
    body = f"""
   #pragma omp parallel for
   LOOP_REGION(NGHOSTS, (Nxx_plus_2NGHOSTS0-NGHOSTS) + ({flux_dirn} == 0),
               NGHOSTS, (Nxx_plus_2NGHOSTS1-NGHOSTS) + ({flux_dirn} == 1),
               NGHOSTS, (Nxx_plus_2NGHOSTS2-NGHOSTS) + ({flux_dirn} == 2)) {{
   {pre_body}{ccg.c_codegen(
       output_vars,
       vars_grid_access,
       enable_fd_codegen=False,
       verbose=False,
       enable_simd=enable_intrinsics,
       enable_GoldenKernels=enable_GoldenKernels,
   )}
   if ({invalid_flux})
     ghl_error("Nonfinite HLL flux at (%d,%d,%d), direction {flux_dirn}\\n", i0,i1,i2);
   }}
   """

    # Step 7: Register the final C function.
    cfc.register_CFunction(
        include_CodeParameters_h=True,
        includes=includes,
        desc=desc,
        cfunc_type=cfunc_type,
        name=name,
        params=params,
        prefunc=rescaled_metric_prefunc(),
        body=body,
        enable_simd=enable_intrinsics,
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
