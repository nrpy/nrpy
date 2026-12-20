# nrpy/equations/general_relativity/CCE/metric_quantities.py
"""
Construct Cartesian 3+1 ADM metric quantities and time derivatives for SpECTRE Cauchy-characteristic extraction (CCE) worldtube output.

Given BHaH's native rescaled curvilinear BSSN/fCCZ4 evolved fields
(``hDD``, ``cf``, ``vetU``, ``alpha``) and their same-slice right-hand sides
(``h_rhsDD``, ``cf_rhs``, ``vet_rhsU``, ``alpha_rhs``), this module computes
the 10 Cartesian spatial-metric, contravariant-shift, and lapse values
(``gammaDD_Cart``, ``betaU_Cart``, ``alpha_Cart``) together with their 10
coordinate time derivatives (``dt_gammaDD_Cart``, ``dt_betaU_Cart``,
``dt_alpha_Cart``), obtained by the chain rule from the right-hand sides.
BHaH writes them, with radial derivatives, as SpECTRE ``MetricNodal``
worldtube data (CCE method background: Moxon, Scheel, & Teukolsky, Phys. Rev.
D 102, 044052 (2020), arXiv:2007.01339; Moxon et al., Phys. Rev. D 107, 064013
(2023), arXiv:2110.08635).

Because the reference metric ``ghatDD`` is the flat Euclidean metric pulled
back to reference-metric coordinates, the inverse-Jacobian identity
``J^a_i J^b_j ghat_{ab} == delta_{ij}`` holds identically across all orthogonal
BHaH coordinate systems and flat-pullback ``GeneralRFM`` providers
(``fisheye`` and ``spheroidal_fisheye``). Using this identity eliminates
``rfm.ghatDD`` placeholder symbols and ensures machine-exact flat space. For
``GeneralRFM`` providers, the metric and time-derivative expressions are
parameterized in symbolic forward- and inverse-Jacobian entries ``F_fwdUD`` and
``J_invUD``, so the C kernel evaluates the compact forward Jacobian
``Jac_dUCart_dDrfmUD`` once and inverts it numerically in 3x3 without expanding
a large symbolic inverse Jacobian.

Author: Zachariah B. Etienne
        zachetie **at** gmail **dot* com
"""

from typing import Dict, List

import sympy as sp

# Importing BSSN_quantities registers the EvolvedConformalFactor_cf parameter.
import nrpy.equations.general_relativity.BSSN_quantities  # pylint: disable=unused-import
import nrpy.indexedexp as ixp
import nrpy.params as par
import nrpy.reference_metric as refmetric

_ALLOWED_GENERAL_RFM_PROVIDERS = ("fisheye", "spheroidal_fisheye")


class CCEMetricQuantities:
    """
    Symbolic Cartesian 3+1 ADM metric values and time derivatives for SpECTRE CCE.

    Computes ``gammaDD_Cart``, ``betaU_Cart``, ``alpha_Cart``,
    ``dt_gammaDD_Cart``, ``dt_betaU_Cart``, ``dt_alpha_Cart``, and the
    forward/inverse reference-metric Jacobians needed by pointwise worldtube
    kernels. Accessing ``refmetric.reference_metric[CoordSystem]`` retains
    NRPy's standard coordinate-parameter and ``GeneralRFM`` ``ghatDD*``
    registrations while avoiding BSSN ``EVOL`` gridfunction registration.
    For ``GeneralRFM`` coordinate systems, ``Jac_dUrfm_dDCartUD`` holds the
    placeholder symbols ``J_invUD00..22`` rather than the inverse Jacobian, and
    ``betaU_Cart``/``dt_betaU_Cart`` use the placeholder symbols ``F_fwdUD00..22``
    for the entries of ``Jac_dUCart_dDrfmUD``; the C kernel evaluates
    ``Jac_dUCart_dDrfmUD`` into ``F_fwdUD`` and fills ``J_invUD`` by inverting it
    numerically.

    Doctests:
    >>> import contextlib
    >>> import io
    >>> with contextlib.redirect_stdout(io.StringIO()):
    ...     cmq = CCEMetricQuantities(CoordSystem="Cartesian")
    >>> cmq.use_numeric_jacobian_inverse
    False
    >>> cmq.alpha_Cart
    alpha
    >>> cmq.dt_alpha_Cart
    alpha_rhs
    >>> with contextlib.redirect_stdout(io.StringIO()):
    ...     CCEMetricQuantities(CoordSystem="GeneralRFM")
    Traceback (most recent call last):
      ...
    ValueError: GeneralRFM provider 'identity_placeholder' is not supported for CCE; expected one of ('fisheye', 'spheroidal_fisheye').
    """

    def __init__(self, CoordSystem: str = "Cartesian") -> None:
        """
        Construct symbolic Cartesian 3+1 ADM metric quantities and time derivatives.

        :param CoordSystem: Reference-metric coordinate system name.
        :raises ValueError: If ``CoordSystem`` uses an unsupported ``GeneralRFM``
            provider, or if ``EvolvedConformalFactor_cf`` has an unsupported value.
        """
        # Step 1: Read EvolvedConformalFactor_cf (registered by importing BSSN_quantities,
        #         without instantiating BSSNQuantities or registering BSSN EVOL GFs).
        cf_type = str(par.parval_from_str("EvolvedConformalFactor_cf"))

        # Step 2: Fetch reference metric and guard GeneralRFM flat-pullback providers.
        rfm = refmetric.reference_metric[CoordSystem]
        if CoordSystem.startswith("GeneralRFM"):
            provider_name = str(rfm.general_rfm_provider_name)
            if provider_name not in _ALLOWED_GENERAL_RFM_PROVIDERS:
                raise ValueError(
                    f"GeneralRFM provider '{provider_name}' is not supported for CCE; "
                    f"expected one of {_ALLOWED_GENERAL_RFM_PROVIDERS}."
                )

        self.CoordSystem: str = CoordSystem
        self.EvolvedConformalFactor_cf: str = cf_type
        self.use_numeric_jacobian_inverse: bool = CoordSystem.startswith("GeneralRFM")

        # Step 3: Declare local symbolic BSSN fields and same-slice RHSs.
        hDD = ixp.declarerank2("hDD", symmetry="sym01")
        vetU = ixp.declarerank1("vetU")
        cf, alpha = sp.symbols("cf alpha", real=True)
        h_rhsDD = ixp.declarerank2("h_rhsDD", symmetry="sym01")
        vet_rhsU = ixp.declarerank1("vet_rhsU")
        cf_rhs, alpha_rhs = sp.symbols("cf_rhs alpha_rhs", real=True)

        # Step 4: Compute conformal factor e^(4 phi) and its exact time derivative.
        exp4phi: sp.Expr
        dt_exp4phi: sp.Expr
        if cf_type == "W":
            exp4phi = sp.Integer(1) / (cf * cf)
            dt_exp4phi = sp.Integer(-2) * cf_rhs / (cf * cf * cf)
        elif cf_type == "chi":
            exp4phi = sp.Integer(1) / cf
            dt_exp4phi = -cf_rhs / (cf * cf)
        elif cf_type == "phi":
            exp4phi = sp.exp(sp.Integer(4) * cf)
            dt_exp4phi = sp.Integer(4) * exp4phi * cf_rhs
        else:
            raise ValueError(
                f"Unknown EvolvedConformalFactor_cf = '{cf_type}'; "
                "expected 'W', 'chi', or 'phi'."
            )

        # Step 5: Select forward Jacobian F^i_a and inverse Jacobian J^a_i.
        #         For GeneralRFM flat-pullback providers, parameterize in symbolic
        #         F_fwdUD and J_invUD so C code evaluates compact F^i_a once and
        #         performs 3x3 numeric inversion of it.
        self.Jac_dUCart_dDrfmUD: List[List[sp.Expr]] = rfm.Jac_dUCart_dDrfmUD
        if self.use_numeric_jacobian_inverse:
            F_fwdUD: List[List[sp.Expr]] = ixp.declarerank2("F_fwdUD", symmetry="nosym")
            J_invUD: List[List[sp.Expr]] = ixp.declarerank2("J_invUD", symmetry="nosym")
        else:
            F_fwdUD = rfm.Jac_dUCart_dDrfmUD
            J_invUD = rfm.Jac_dUrfm_dDCartUD
        self.Jac_dUrfm_dDCartUD: List[List[sp.Expr]] = J_invUD

        # Step 6: Transform spatial 3-metric and its time derivative to Cartesian basis
        #         using J^a_i J^b_j ghat_{ab} == delta_{ij}.
        epsDD_Cart = ixp.zerorank2()
        eps_rhsDD_Cart = ixp.zerorank2()
        for i in range(3):
            for j in range(i, 3):
                eps_ij: sp.Expr = sp.sympify(0)
                eps_rhs_ij: sp.Expr = sp.sympify(0)
                for a in range(3):
                    for b in range(3):
                        jac_re = J_invUD[a][i] * J_invUD[b][j] * rfm.ReDD[a][b]
                        eps_ij += jac_re * hDD[a][b]
                        eps_rhs_ij += jac_re * h_rhsDD[a][b]
                epsDD_Cart[i][j] = eps_ij
                epsDD_Cart[j][i] = eps_ij
                eps_rhsDD_Cart[i][j] = eps_rhs_ij
                eps_rhsDD_Cart[j][i] = eps_rhs_ij

        self.gammaDD_Cart: List[List[sp.Expr]] = ixp.zerorank2()
        self.dt_gammaDD_Cart: List[List[sp.Expr]] = ixp.zerorank2()
        for i in range(3):
            for j in range(i, 3):
                delta_ij = sp.Integer(1) if i == j else sp.Integer(0)
                gammabar_Cart_ij = delta_ij + epsDD_Cart[i][j]
                gamma_ij = exp4phi * gammabar_Cart_ij
                dt_gamma_ij = (
                    dt_exp4phi * gammabar_Cart_ij + exp4phi * eps_rhsDD_Cart[i][j]
                )
                self.gammaDD_Cart[i][j] = gamma_ij
                self.gammaDD_Cart[j][i] = gamma_ij
                self.dt_gammaDD_Cart[i][j] = dt_gamma_ij
                self.dt_gammaDD_Cart[j][i] = dt_gamma_ij

        # Step 7: Transform contravariant shift vector and its time derivative, plus lapse.
        self.betaU_Cart: List[sp.Expr] = ixp.zerorank1()
        self.dt_betaU_Cart: List[sp.Expr] = ixp.zerorank1()
        for i in range(3):
            beta_i: sp.Expr = sp.sympify(0)
            dt_beta_i: sp.Expr = sp.sympify(0)
            for a in range(3):
                f_re = F_fwdUD[i][a] * rfm.ReU[a]
                beta_i += f_re * vetU[a]
                dt_beta_i += f_re * vet_rhsU[a]
            self.betaU_Cart[i] = beta_i
            self.dt_betaU_Cart[i] = dt_beta_i

        self.alpha_Cart: sp.Expr = alpha
        self.dt_alpha_Cart: sp.Expr = alpha_rhs


if __name__ == "__main__":
    import doctest
    import os
    import sys

    import nrpy.equations.basis_transforms.jacobians as bt
    import nrpy.grid as gri
    import nrpy.validate_expressions.validate_expressions as ve
    from nrpy.equations.general_relativity import BSSN_RHSs, BSSN_to_ADM
    from nrpy.equations.general_relativity import BSSN_to_g4Christoffel as BSSN_to_g4C
    from nrpy.equations.general_relativity import g4munu_conversions as g4conv

    # Save global state before the doctests, which register GeneralRFM ghatDD*
    # gridfunctions; every check below starts from or restores this state.
    saved_cf = str(par.parval_from_str("EvolvedConformalFactor_cf"))
    saved_gfs = dict(gri.glb_gridfcs_dict)
    saved_code_params = dict(par.glb_code_params_dict)
    try:
        results = doctest.testmod()
        if results.failed > 0:
            print(f"Doctest failed: {results.failed} of {results.attempted} test(s)")
            sys.exit(1)
        else:
            print(f"Doctest passed: All {results.attempted} test(s) passed")

        # Verify exact symbolic identities against BSSN_to_ADM, g4munu_conversions,
        # BSSN_to_g4Christoffel, and GeneralRFM flat pullbacks.
        for cf_choice in ("W", "chi", "phi"):
            par.set_parval_from_str("EvolvedConformalFactor_cf", cf_choice)
            nrpy.equations.general_relativity.BSSN_quantities.BSSN_quantities.clear()
            BSSN_RHSs.BSSN_RHSs.clear()
            coord = "Spherical"
            cmq = CCEMetricQuantities(CoordSystem=coord)
            b2a = BSSN_to_ADM.BSSN_to_ADM(
                CoordSystem=coord, enable_rfm_precompute=False
            )
            btrans = bt.basis_transforms[coord]
            gammaDD_Cart_ref = (
                btrans.basis_transform_tensorDD_from_rfmbasis_to_Cartesian(b2a.gammaDD)
            )
            betaU_Cart_ref = btrans.basis_transform_vectorU_from_rfmbasis_to_Cartesian(
                b2a.betaU
            )

            # Check 1: Metric and shift match BSSN_to_ADM and ADM_to_g4DD.
            for ii in range(3):
                assert ve.check_zero(
                    cmq.betaU_Cart[ii] - betaU_Cart_ref[ii],
                    fixed_mpfs_for_free_symbols=True,
                ), f"betaU_Cart[{ii}] mismatch for cf={cf_choice}"
                for jj in range(ii, 3):
                    assert ve.check_zero(
                        cmq.gammaDD_Cart[ii][jj] - gammaDD_Cart_ref[ii][jj],
                        fixed_mpfs_for_free_symbols=True,
                    ), f"gammaDD_Cart[{ii}][{jj}] mismatch for cf={cf_choice}"

            g4DD_from_cce = g4conv.ADM_to_g4DD(
                cmq.gammaDD_Cart, cmq.betaU_Cart, cmq.alpha_Cart
            )
            g4DD_rfm = g4conv.BSSN_to_g4DD(
                CoordSystem=coord, enable_rfm_precompute=False
            )
            J_chk = refmetric.reference_metric[coord].Jac_dUrfm_dDCartUD
            assert ve.check_zero(
                g4DD_from_cce[0][0] - g4DD_rfm[0][0],
                fixed_mpfs_for_free_symbols=True,
            ), f"g4DD[0][0] mismatch for cf={cf_choice}"
            for ii in range(3):
                g4_0i_ref = sum(J_chk[aa][ii] * g4DD_rfm[0][aa + 1] for aa in range(3))
                assert ve.check_zero(
                    g4DD_from_cce[0][ii + 1] - g4_0i_ref,
                    fixed_mpfs_for_free_symbols=True,
                ), f"g4DD[0][{ii + 1}] mismatch for cf={cf_choice}"

            # Check 2: dt_gammaDD_Cart, with h_rhsDD and cf_rhs replaced by the BSSN_RHSs
            #          expressions, equals BSSN_to_g4Christoffel.gammaDDd0 transformed to
            #          the Cartesian basis, accounting for the trace-free projection.
            brhs = BSSN_RHSs.BSSN_RHSs[coord]
            b2g4c = BSSN_to_g4C.BSSN_to_g4Christoffel(
                CoordSystem=coord, enable_rfm_precompute=False
            )
            h_rhsDD_sym = ixp.declarerank2("h_rhsDD", symmetry="sym01")
            rhs_map: Dict[sp.Expr, sp.Expr] = {
                sp.Symbol("cf_rhs", real=True): brhs.cf_rhs
            }
            for aa in range(3):
                for bb in range(aa, 3):
                    rhs_map[h_rhsDD_sym[aa][bb]] = brhs.h_rhsDD[aa][bb]
            # BSSN_RHSs writes advection terms with upwinded derivatives (_dupD), while
            # gammaDDd0 uses centered derivatives (_dD) of the same fields; both stand for
            # the same continuum derivative, so rename before comparing.
            upwind_map = {}
            for expr_src in rhs_map.values():
                for sym in expr_src.free_symbols:
                    if "_dupD" in str(sym):
                        upwind_map[sym] = sp.Symbol(str(sym).replace("_dupD", "_dD"))
            gammaDDd0_Cart = btrans.basis_transform_tensorDD_from_rfmbasis_to_Cartesian(
                b2g4c.gammaDDd0
            )
            # The ADM reconstruction projects AbarDD to zero trace before forming KDD.
            # Independent samples of aDD carry a trace, so account for that projection.
            trace_correction = sp.Rational(2, 3) * b2g4c.alpha * b2g4c.trAbar
            for ii in range(3):
                for jj in range(ii, 3):
                    dt_gamma_chk = (
                        cmq.dt_gammaDD_Cart[ii][jj]
                        .xreplace(rhs_map)
                        .xreplace(upwind_map)
                    )
                    assert ve.check_zero(
                        dt_gamma_chk
                        + trace_correction * gammaDD_Cart_ref[ii][jj]
                        - gammaDDd0_Cart[ii][jj],
                        fixed_mpfs_for_free_symbols=True,
                    ), f"dt_gammaDD_Cart[{ii}][{jj}] mismatch for cf={cf_choice}"

        # Check 3: GeneralRFM flat-pullback providers have zero ghatDD symbols and, at one
        #          point given by exact rationals, the numeric inverse J = F^{-1} satisfies
        #          F J == I; with F_fwdUD = F and J_invUD = J, gammaDD_Cart equals
        #          e^{4 phi} J^T (F^T F + hDD) J, dt_gammaDD_Cart equals its time derivative,
        #          and betaU_Cart / dt_betaU_Cart equal F vetU / F vet_rhsU.
        par.set_parval_from_str("EvolvedConformalFactor_cf", "W")
        hDD_num_vals = [
            [sp.Rational("0.07"), sp.Rational("-0.03"), sp.Rational("0.02")],
            [sp.Rational("-0.03"), sp.Rational("0.05"), sp.Rational("-0.04")],
            [sp.Rational("0.02"), sp.Rational("-0.04"), sp.Rational("-0.06")],
        ]
        hrhs_num_vals = [
            [sp.Rational("0.011"), sp.Rational("-0.007"), sp.Rational("0.005")],
            [sp.Rational("-0.007"), sp.Rational("-0.009"), sp.Rational("0.006")],
            [sp.Rational("0.005"), sp.Rational("0.006"), sp.Rational("0.013")],
        ]
        cf_num = sp.Rational("0.85")
        cfrhs_num = sp.Rational("-0.017")
        base_pt_map = {
            "xx0": sp.Rational("0.37"),
            "xx1": sp.Rational("-0.53"),
            "xx2": sp.Rational("0.29"),
            "fisheye_a0": sp.Rational("1.0"),
            "fisheye_a1": sp.Rational("2.0"),
            "fisheye_c": sp.Rational("1.0"),
            "fisheye_R1": sp.Rational("1.2"),
            "fisheye_s1": sp.Rational("0.4"),
            "fisheye_xy_c": sp.Rational("1.0"),
            "fisheye_xy_R1": sp.Rational("1.2"),
            "fisheye_xy_s1": sp.Rational("0.4"),
            "fisheye_z_c": sp.Rational("1.3"),
            "fisheye_z_R1": sp.Rational("1.6"),
            "fisheye_z_s1": sp.Rational("0.5"),
            "cf": cf_num,
            "cf_rhs": cfrhs_num,
        }
        vet_num_vals = [
            sp.Rational("0.021"),
            sp.Rational("-0.034"),
            sp.Rational("0.017"),
        ]
        vetrhs_num_vals = [
            sp.Rational("-0.008"),
            sp.Rational("0.012"),
            sp.Rational("0.004"),
        ]
        for aa in range(3):
            base_pt_map[f"vetU{aa}"] = vet_num_vals[aa]
            base_pt_map[f"vet_rhsU{aa}"] = vetrhs_num_vals[aa]
            for bb in range(aa, 3):
                base_pt_map[f"hDD{aa}{bb}"] = hDD_num_vals[aa][bb]
                base_pt_map[f"h_rhsDD{aa}{bb}"] = hrhs_num_vals[aa][bb]
        F_fwdUD_sym = ixp.declarerank2("F_fwdUD", symmetry="nosym")
        J_invUD_sym = ixp.declarerank2("J_invUD", symmetry="nosym")

        for grfm_coord in ("GeneralRFM_fisheyeN1", "GeneralRFM_spheroidal_fisheyeN1"):
            # Each GeneralRFM reference metric registers the same ghatDD* gridfunction
            # names; start each from the saved registry so they are registered once.
            gri.glb_gridfcs_dict.clear()
            gri.glb_gridfcs_dict.update(saved_gfs)
            cmq_g = CCEMetricQuantities(CoordSystem=grfm_coord)
            assert cmq_g.use_numeric_jacobian_inverse
            all_exprs: List[sp.Expr] = [cmq_g.alpha_Cart, cmq_g.dt_alpha_Cart]
            for ii in range(3):
                all_exprs.extend(
                    [
                        cmq_g.betaU_Cart[ii],
                        cmq_g.dt_betaU_Cart[ii],
                        cmq_g.Jac_dUCart_dDrfmUD[ii][0],
                        cmq_g.Jac_dUCart_dDrfmUD[ii][1],
                        cmq_g.Jac_dUCart_dDrfmUD[ii][2],
                    ]
                )
                for jj in range(ii, 3):
                    all_exprs.extend(
                        [cmq_g.gammaDD_Cart[ii][jj], cmq_g.dt_gammaDD_Cart[ii][jj]]
                    )
            for expr in all_exprs:
                for sym in expr.free_symbols:
                    assert not str(sym).startswith(
                        "ghatDD"
                    ), f"Unresolved {sym} in {grfm_coord}"

            eval_syms = set()
            for expr in all_exprs:
                eval_syms |= expr.free_symbols
            pt_subs = {
                sym: base_pt_map[str(sym)]
                for sym in eval_syms
                if str(sym) in base_pt_map
            }
            F_list = [
                [cmq_g.Jac_dUCart_dDrfmUD[ii][aa].xreplace(pt_subs) for aa in range(3)]
                for ii in range(3)
            ]
            F_mat = sp.Matrix(F_list)
            J_num_list, _ = ixp.generic_matrix_inverter3x3(F_list)
            J_num = sp.Matrix(J_num_list)
            F_J_minus_I = F_mat * J_num - sp.eye(3)
            for ii in range(3):
                for jj in range(3):
                    assert ve.check_zero(
                        F_J_minus_I[ii, jj]
                    ), f"{grfm_coord}: F J != I at [{ii}][{jj}]"

            jac_subs: Dict[sp.Basic, sp.Expr] = dict(pt_subs)
            for ii in range(3):
                for aa in range(3):
                    jac_subs[F_fwdUD_sym[ii][aa]] = F_mat[ii, aa]
                    jac_subs[J_invUD_sym[aa][ii]] = J_num[aa, ii]
            H_mat = sp.Matrix(hDD_num_vals)
            Hrhs_mat = sp.Matrix(hrhs_num_vals)
            exp4_num = sp.Integer(1) / (cf_num * cf_num)
            dtexp4_num = sp.Integer(-2) * cfrhs_num / (cf_num * cf_num * cf_num)
            gammabar_ref_mat = J_num.T * (F_mat.T * F_mat + H_mat) * J_num
            gamma_ref_mat = exp4_num * gammabar_ref_mat
            dt_gamma_ref_mat = dtexp4_num * gammabar_ref_mat + exp4_num * (
                J_num.T * Hrhs_mat * J_num
            )
            beta_ref = F_mat * sp.Matrix(vet_num_vals)
            dt_beta_ref = F_mat * sp.Matrix(vetrhs_num_vals)
            for ii in range(3):
                assert ve.check_zero(
                    cmq_g.betaU_Cart[ii].xreplace(jac_subs) - beta_ref[ii]
                ), f"{grfm_coord}: betaU_Cart[{ii}] mismatch"
                assert ve.check_zero(
                    cmq_g.dt_betaU_Cart[ii].xreplace(jac_subs) - dt_beta_ref[ii]
                ), f"{grfm_coord}: dt_betaU_Cart[{ii}] mismatch"
                for jj in range(ii, 3):
                    assert ve.check_zero(
                        cmq_g.gammaDD_Cart[ii][jj].xreplace(jac_subs)
                        - gamma_ref_mat[ii, jj]
                    ), f"{grfm_coord}: gammaDD_Cart[{ii}][{jj}] mismatch"
                    assert ve.check_zero(
                        cmq_g.dt_gammaDD_Cart[ii][jj].xreplace(jac_subs)
                        - dt_gamma_ref_mat[ii, jj]
                    ), f"{grfm_coord}: dt_gammaDD_Cart[{ii}][{jj}] mismatch"

        # Trusted-value comparison for every supported CoordSystem and conformal factor.
        for cf_opt in ("W", "chi", "phi"):
            par.set_parval_from_str("EvolvedConformalFactor_cf", cf_opt)
            for Coord in (
                "Cartesian",
                "Spherical",
                "SinhSpherical",
                "SinhCylindrical",
                "SinhSymTP",
                "GeneralRFM_fisheyeN1",
                "GeneralRFM_spheroidal_fisheyeN1",
            ):
                cce_mq = CCEMetricQuantities(CoordSystem=Coord)
                results_dict = ve.process_dictionary_of_expressions(
                    cce_mq.__dict__, fixed_mpfs_for_free_symbols=True
                )
                ve.compare_or_generate_trusted_results(
                    os.path.abspath(__file__),
                    os.getcwd(),
                    f"{os.path.splitext(os.path.basename(__file__))[0]}_{Coord}_{cf_opt}",
                    results_dict,
                )
    finally:
        par.set_parval_from_str("EvolvedConformalFactor_cf", saved_cf)
        gri.glb_gridfcs_dict.clear()
        gri.glb_gridfcs_dict.update(saved_gfs)
        par.glb_code_params_dict.clear()
        par.glb_code_params_dict.update(saved_code_params)
