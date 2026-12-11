# nrpy/equations/general_relativity/InitialData_Spherical.py
"""
Set up initial data for solving Einstein's equations of general relativity, for data most naturally specified in Spherical coordinates.

Outputs ADM quantities.

Author: Zachariah B. Etienne
        zachetie **at** gmail **dot* com
"""

from typing import List, Optional, Tuple, cast

import sympy as sp
from typing_extensions import Literal

# NRPy: This module depends on the parameter EvolvedConformalFactor_cf,
#        which is defined in BSSN.BSSN_quantities
import nrpy.indexedexp as ixp
import nrpy.params as par
from nrpy.equations.general_relativity.ADM_to_BSSN import ADM_to_BSSN


class InitialData_Spherical:
    """Construct and store Spherical initial data for Einstein's equations of general relativity, as ADM quantities."""

    def __init__(self, IDtype: str, override_gauge_with_standard: bool = False) -> None:
        self.IDtype = IDtype

        self.gammaDD = ixp.zerorank2()
        self.KDD = ixp.zerorank2()
        self.alpha = cast(sp.Expr, sp.sympify(0))
        self.betaU = ixp.zerorank1()
        self.BU = ixp.zerorank1()

        self.r, self.th, self.ph = sp.symbols("r th ph", real=True)

        if IDtype == "UIUCBlackHole":
            ID_defines_gauge_quantities = False
            self.gammaDD, self.KDD = self.UIUCBlackHole()
        elif IDtype == "StaticTrumpet":
            ID_defines_gauge_quantities = True
            (
                self.gammaDD,
                self.KDD,
                self.alpha,
                self.betaU,
                self.BU,
            ) = self.StaticTrumpet()
        elif IDtype == "OffsetKerrSchild":
            ID_defines_gauge_quantities = True
            (
                self.gammaDD,
                self.KDD,
                self.alpha,
                self.betaU,
                self.BU,
            ) = self.OffsetKerrSchild()
        elif IDtype in ("TeukolskyWave", "TeukolskyWave21", "TeukolskyWave22"):
            # Teukolsky waves are defined in the alpha=1, beta^i=0 gauge; overriding it is an error.
            if override_gauge_with_standard:
                raise ValueError(f"{IDtype} requires alpha=1 and betaU=0")
            ID_defines_gauge_quantities = True
            mode = 20 if IDtype == "TeukolskyWave" else int(IDtype[-2:])
            (
                self.gammaDD,
                self.KDD,
                self.alpha,
                self.betaU,
                self.BU,
            ) = self.TeukolskyWave(mode=mode)
        else:
            raise ValueError(f"IDtype = {IDtype} is not supported.")

        if not ID_defines_gauge_quantities or override_gauge_with_standard:
            # Set shift betaU and time derivative of shift BU to zero -- the standard choice.
            self.betaU = ixp.zerorank1()
            self.BU = ixp.zerorank1()
            # Next compute alpha. Standard choice is alpha = 1/psi**2 (psi = BSSN conformal factor),
            #   where psi = exp(phi); chi = 1/psi**4; W = 1/psi**2
            adm2bssn = ADM_to_BSSN(
                self.gammaDD,
                self.KDD,
                self.betaU,
                self.BU,
                "Spherical",
                compute_cf_only=True,
            )
            EvolvedConformalFactor_cf = par.parval_from_str("EvolvedConformalFactor_cf")
            cf = adm2bssn.cf
            if EvolvedConformalFactor_cf == "phi":
                self.alpha = sp.exp(-2 * cf)
            elif EvolvedConformalFactor_cf == "chi":
                self.alpha = sp.sqrt(cf)
            elif EvolvedConformalFactor_cf == "W":
                self.alpha = cf
            else:
                raise ValueError(
                    f"Error EvolvedConformalFactor_cf type = {EvolvedConformalFactor_cf} unknown."
                )

    # fmt: off
    def UIUCBlackHole(self) -> Tuple[List[List[sp.Expr]], List[List[sp.Expr]]]:
        """
        Set ADM quantities for a spinning black hole in the UIUC initial data slicing, Liu, Etienne, & Shapiro (2009) https://arxiv.org/pdf/1001.4077.pdf.

        :return: A tuple containing the 3-metric gammaDD and the extrinsic curvature KDD.
        """
        M = par.register_CodeParameter("REAL", __name__, "M", 1.0, commondata=True)
        chi = par.register_CodeParameter(
            "REAL", __name__, "chi", 0.99, commondata=True, add_to_parfile=False
        )
        r = self.r
        th = self.th

        # Step 1: Set psi, the conformal factor:
        # Spin per unit mass
        a = M*chi

        # Defined under equation 1 in Liu, Etienne, & Shapiro (2009) https://arxiv.org/pdf/1001.4077.pdf
        # Boyer - Lindquist outer horizon
        rp = M + sp.sqrt(M**2 - a**2)
        # Boyer - Lindquist inner horizon
        rm = M - sp.sqrt(M**2 - a**2)

        # Boyer - Lindquist radius in terms of UIUC radius
        # Eq. 11
        # r_{BL} = r * ( 1 + r_+ / 4r )^2
        rBL = r*(1 + rp / (4*r))**2

        # Expressions found below Eq. 2
        # Sigma = r_{BL}^2 + a^2 cos^2 theta
        SIG = rBL**2 + a**2*sp.cos(th)**2

        # Delta = r_{BL}^2 - 2Mr_{BL} + a^2
        DEL = rBL**2 - 2*M*rBL + a**2

        # A = (r_{BL}^2 + a^2)^2 - Delta a^2 sin^2 theta
        AA = (rBL**2 + a**2)**2 - DEL*a**2*sp.sin(th)**2

        # *** The ADM 3-metric in spherical basis ***
        gammaDD = ixp.zerorank2()
        # Declare the nonzero components of the 3-metric
        # (Eq. 13 of Liu, Etienne, & Shapiro, https://arxiv.org/pdf/1001.4077.pdf):

        # ds^2 = Sigma (r + r_+/4)^2 / ( r^3 (r_{BL} - r_- ) * dr^2 +
        # Sigma d theta^2  +  (A sin^2 theta) / Sigma  *  d\phi^2

        gammaDD[0][0] = ((SIG*(r + rp/4)**2)/(r**3*(rBL - rm)))
        gammaDD[1][1] = SIG
        gammaDD[2][2] = AA/SIG*sp.sin(th)**2

        # *** The physical trace-free extrinsic curvature in spherical basis ***
        # Nonzero components of the extrinsic curvature K, given by
        # Eq. 14 of Liu, Etienne, & Shapiro, https://arxiv.org/pdf/1001.4077.pdf:
        KDD = ixp.zerorank2()


        # K_{r phi} = K_{phi r} = (Ma sin^2 theta) / (Sigma sqrt{A Sigma}) *
        #     [3r^4_{BL} + 2a^2 r^2_{BL} - a^4 - a^2 (r^2_{BL} - a^2) sin^2 theta] *
        #     (1 + r_+ / 4r) (1 / sqrt{r(r_{BL} - r_-)})

        KDD[0][2] = KDD[2][0] = (M*a*sp.sin(th)**2)/(SIG*sp.sqrt(AA*SIG))* \
                                (3*rBL**4 + 2*a**2*rBL**2 - a**4- a**2*(rBL**2 - a**2)*
                                 sp.sin(th)**2)*(1 + rp/(4*r))*1/sp.sqrt(r*(rBL - rm))

        # Components of the extrinsic curvature K, given by
        # Eq. 15 of Liu, Etienne, & Shapiro, https://arxiv.org/pdf/1001.4077.pdf:

        # K_{theta phi} = K_{phi theta} = -(2a^3 Mr_{BL} cos theta sin^3 theta) /
        #         (Sigma sqrt{A Sigma}) x (r - r_+ / 4) sqrt{(r_{BL} - r_-) / r }

        KDD[1][2] = KDD[2][1] = -((2*a**3*M*rBL*sp.cos(th)*sp.sin(th)**3)/
                                  (SIG*sp.sqrt(AA*SIG)))*(r - rp/4)*sp.sqrt((rBL - rm)/r)

        return gammaDD, KDD

    def StaticTrumpet(self) -> Tuple[List[List[sp.Expr]],List[List[sp.Expr]], sp.Expr, List[sp.Expr], List[sp.Expr]]:
        """
        Set ADM quantities for trumpet black hole initial data, Dennison and Baumgarte (2014) https://arxiv.org/pdf/1403.5484.pdf.

        :return: A tuple containing the 3-metric (gammaDD), the extrinsic curvature (KDD), the lapse function (alpha), the shift vector (betaU), and its time derivative (BU).
        """
        M = par.register_CodeParameter("REAL", __name__, "M", 1.0, commondata=True)
        r = self.r
        th = self.th

        # Step 1: Set psi, the StaticTrumpet conformal factor
        # Dennison and Baumgarte (2014) Eq. 13
        # https://arxiv.org/pdf/1403.5484.pdf

        # psi = sqrt{1 + M/r }
        psi0 = sp.sqrt(1 + M/r)

        # *** The physical spatial metric in spherical basis ***
        # Set the upper-triangle of the matrix...
        # Eq. 15
        # gamma_{ij} = psi^4 * eta_{ij}
        # eta_00 = 1, eta_11 = r^2, eta_22 = r^2 * sin^2 (theta)
        gammaDD = ixp.zerorank2()
        gammaDD[0][0] = psi0**4
        gammaDD[1][1] = psi0**4 * r**2
        gammaDD[2][2] = psi0**4 * r**2*sp.sin(th)**2
        # ... then apply symmetries to get the other components

        # *** The physical trace-free extrinsic curvature in spherical basis ***
        # Set the upper-triangle of the matrix...

        # Eq.19 and 20
        KDD = ixp.zerorank2()

        # K_{rr} = M / r^2
        KDD[0][0] = -M / r**2

        # K_{theta theta} = K_{phi phi} / sin^2 theta = M
        KDD[1][1] = M

        KDD[2][2] = M * sp.sin(th)**2
        # ... then apply symmetries to get the other components

        # Lapse function and shift vector
        # Eq. 15
        # alpha = r / (r+M)
        alpha = r / (r + M)

        betaU = ixp.zerorank1()
        # beta^r = Mr / (r + M)^2
        betaU[0] = M*r / (r + M)**2

        BU = ixp.zerorank1()

        return gammaDD, KDD, alpha, betaU, BU

    def OffsetKerrSchild(self) -> Tuple[List[List[sp.Expr]],List[List[sp.Expr]], sp.Expr, List[sp.Expr], List[sp.Expr]]:
        """
        Set ADM quantities for a spinning black hole in Kerr-Schild coordinates, with a radial offset r0 removing r<r0 region.
        See e.g., Etienne et al (2017) https://arxiv.org/pdf/1704.00599.pdf

        :return: A tuple containing the 3-metric (gammaDD), the extrinsic curvature (KDD), the lapse function (alpha), the shift vector (betaU), and its time derivative (BU).
        """
        M, a, r0 = par.register_CodeParameters("REAL", __name__, ["M", "a", "r0"], [1.0, 0.9, 1.0], commondata=True)
        r = self.r
        th = self.th

        # Step 1: Define rho^2, alpha, beta^(r_{KS}), beta^(theta), beta^(phi), gamma_{r_{KS}theta}, gamma_{theta\phi}

        # r_{KS} = r + r0
        rKS = r+r0

        # rho^2 = rKS^2 + a^2*cos^2(theta)
        rho2 = rKS*rKS + a*a*sp.cos(th)**2

        # alpha = 1/sqrt{1 + M*rKS/rho^2}
        alpha = 1/(sp.sqrt(1 + 2*M*rKS/rho2))

        # Initialize the shift vector, \beta^i, to zero.
        betaU = ixp.zerorank1()
        # beta^r = alpha^2*2Mr/rho^2
        betaU[0] = alpha*alpha*2*M*rKS/rho2

        # Time derivative of shift vector beta^i, B^i, is zero.
        BU = ixp.zerorank1()

        # Step 2: Define and construct nonzero components gamma_{r_{KS}r_{KS}}$, gamma_{r_{KS}phi},
        #         gamma_{thetatheta}, gamma_{phiphi}

        # Initialize \gamma_{ij} to zero.
        gammaDD = ixp.zerorank2()

        # gammaDD{rKS rKS} = 1 +2M*rKS/rho^2
        gammaDD[0][0] = 1 + 2*M*rKS/rho2

        # gammaDD{rKS phi} = -a*gammaDD{r r}*sin^2(theta)
        gammaDD[0][2] = gammaDD[2][0] = -a*gammaDD[0][0]*sp.sin(th)**2

        # gammaDD{theta theta} = rho^2
        gammaDD[1][1] = rho2

        # gammaDD{phi phi} = (rKS^2 + a^2 + 2Mr/rho^2*a^2*sin^2(theta))*sin^2(theta)
        gammaDD[2][2] = (rKS*rKS + a*a + 2*M*rKS*a*a*sp.sin(th)**2/rho2)*sp.sin(th)**2

        # Step 3: Define useful quantities A, B, C
        # A = (a^2*cos^2(2theta) + a^2 + 2r^2)
        A = a*a*sp.cos(2*th) + a*a + 2*rKS*rKS

        # B = A + 4M*rKS
        B = A + 4*M*rKS

        # D = \sqrt(2M*rKS/(a^2cos^2(theta) + rKS^2) + 1)
        D = sp.sqrt(2*M*rKS/(a*a*sp.cos(th)**2 + rKS*rKS) + 1)


        # Step 4: Define the extrinsic curvature in spherical polar coordinates

        # Establish the 3x3 zero-matrix
        KDD = ixp.zerorank2()

        # *** Fill in the nonzero components ***
        # *** This will create an upper-triangular matrix ***
        # K_{r r} = D(A+2Mr)/(A^2*B)[4M(a^2*cos(2theta) + a^2 - 2r^2)]
        KDD[0][0] = D*(A+2*M*rKS)/(A*A*B)*(4*M*(a*a*sp.cos(2*th)+a*a-2*rKS*rKS))

        # K_{r theta} = D/(AB)[8a^2*Mr*sin(theta)cos(theta)]
        KDD[0][1] = KDD[1][0] = D/(A*B)*(8*a*a*M*rKS*sp.sin(th)*sp.cos(th))

        # K_{r phi} = D/A^2[-2aMsin^2(theta)(a^2cos(2theta)+a^2-2r^2)]
        KDD[0][2] = KDD[2][0] =  D/(A*A)*(-2*a*M*sp.sin(th)**2*(a*a*sp.cos(2*th)+a*a-2*rKS*rKS))

        # K_{theta theta} = D/B[4Mr^2]
        KDD[1][1] = D/B*(4*M*rKS*rKS)

        # K_{theta phi} = D/(AB)*(-8*a^3*Mr*sin^3(theta)cos(theta))
        KDD[1][2] = KDD[2][1] = D/(A*B)*(-8*a**3*M*rKS*sp.sin(th)**3*sp.cos(th))

        # K_{phi phi} = D/(A^2*B)[2Mr*sin^2(theta)(a^4(M+3r)
        #   +4a^2r^2(2r-M)+4a^2r*cos(2theta)(a^2+r(M+2r))+8r^5)]
        KDD[2][2] = D/(A*A*B)*(2*M*rKS*sp.sin(th)**2*(a**4*(rKS-M)*sp.cos(4*th)
                                + a**4*(M+3*rKS)+4*a*a*rKS*rKS*(2*rKS-M)
                                + 4*a*a*rKS*sp.cos(2*th)*(a*a + rKS*(M + 2*rKS)) + 8*rKS**5))

        return gammaDD, KDD, alpha, betaU, BU

    # fmt: on

    def TeukolskyWave(
        self,
        branch: Literal["outgoing", "ingoing", "regular"] = "regular",
        mode: int = 20,
    ) -> Tuple[
        List[List[sp.Expr]], List[List[sp.Expr]], sp.Expr, List[sp.Expr], List[sp.Expr]
    ]:
        """
        Set ADM quantities for a linearized (l=2) Teukolsky wave in flat space, Teukolsky (1982) https://doi.org/10.1103/PhysRevD.26.745.
        Explicit formulas follow Rinne (2009) https://arxiv.org/pdf/0809.1761.pdf, with pulse F(q) = q exp(-lambda q^2).

        Conventions: gamma_{ij} = eta_{ij} + h_{ij}, where eta_{ij} = diag(1, r^2, r^2 sin^2 theta) is the flat
        spherical metric, with both indices down in (r, theta, phi) order. K_{ij} = -1/2 partial_t gamma_{ij} in the
        gauge alpha = 1, beta^i = 0, B^i = 0. Angular functions are Rinne's unnormalized real functions (cosine
        branch for m > 0). The outgoing wave depends on u = t - r, the ingoing wave on v = t + r.

        Note: near r = 0 the regular branch stays finite only through cancellation between large terms, so
        evaluating these expressions at very small r loses floating-point precision. A grid kernel that samples
        r -> 0 needs a series expansion there.

        :param branch: Wave branch: "outgoing", "ingoing", or "regular" (outgoing + ingoing; regular at the origin).
        :param mode: Teukolsky-wave mode: 20 for even-parity (2,0), 21 for odd-parity (2,1), or 22 for even-parity (2,2).
        :return: A tuple containing the 3-metric (gammaDD), the extrinsic curvature (KDD), the lapse function (alpha), the shift vector (betaU), and its time derivative (BU).
        :raises ValueError: If the requested mode or branch is unsupported.
        """
        if mode not in (20, 21, 22):
            raise ValueError("TeukolskyWave mode must be 20, 21 or 22")
        if branch not in ("outgoing", "ingoing", "regular"):
            raise ValueError("branch must be 'outgoing', 'ingoing', or 'regular'")

        Amp, lam, t0 = par.register_CodeParameters(
            "REAL",
            __name__,
            ["TW_Amp", "TW_lambda", "TW_t0"],
            [1.0e-6, 1.0, 0.0],
            commondata=True,
        )
        r = self.r
        th = self.th
        ph = self.ph

        # Step 1: Set the pulse derivatives F^(n)(q) = P_n(q) exp(-lambda q^2) for the pulse
        #         F(q) = q exp(-lambda q^2), with P_0 = q and P_{n+1} = dP_n/dq - 2 lambda q P_n.
        #         Build the polynomials once (lowest power first) in a dummy variable, then
        #         evaluate them at any argument q. The outgoing wave uses q = u = t - rr and the
        #         ingoing wave q = v = t + rr; t stays symbolic until Step 4.
        t = sp.symbols("t", real=True)
        q_dummy = sp.Symbol("q_dummy", real=True)
        P_coeffs = [[sp.sympify(0), sp.sympify(1)]]
        for _ in range(5):
            P_n = sum(coeff * q_dummy**k for k, coeff in enumerate(P_coeffs[-1]))
            P_next = sp.expand(sp.diff(P_n, q_dummy) - 2 * lam * q_dummy * P_n)
            P_coeffs.append(sp.Poly(P_next, q_dummy).all_coeffs()[::-1])

        def pulse_deriv(q: sp.Expr, n: int) -> sp.Expr:
            P_n_at_q = sum(coeff * q**k for k, coeff in enumerate(P_coeffs[n]))
            return P_n_at_q * sp.exp(-lam * q**2)

        # Step 2: Set the radial coefficients: A, B, C (even parity; modes 20, 22) and
        #         K_rad, L_rad (odd parity; mode 21; not the extrinsic curvature K_{ij}),
        #         as functions of the radius rr at which they are evaluated. The ingoing
        #         coefficients equal the outgoing ones with rr -> -rr (F evaluated at t + rr),
        #         times -1 for the odd K_rad and L_rad.
        def radial(F: List[sp.Expr], rr: sp.Expr) -> List[sp.Expr]:
            return [
                24 * Amp * (F[2] / rr**3 + 3 * F[1] / rr**4 + 3 * F[0] / rr**5),
                -4
                * Amp
                * (
                    F[3] / rr**2
                    + 3 * F[2] / rr**3
                    + 6 * F[1] / rr**4
                    + 6 * F[0] / rr**5
                ),
                2
                * Amp
                * (
                    F[4] / rr
                    + 2 * F[3] / rr**2
                    + 3 * F[2] / rr**3
                    + 3 * F[1] / rr**4
                    + 3 * F[0] / rr**5
                ),
                -4 * Amp * (F[2] / rr**2 + 3 * F[1] / rr**3 + 3 * F[0] / rr**4),
                2
                * Amp
                * (F[3] / rr + 2 * F[2] / rr**2 + 3 * F[1] / rr**3 + 3 * F[0] / rr**4),
            ]

        in_sign = [1, 1, 1, -1, -1]

        def outgoing(rr: sp.Expr) -> List[sp.Expr]:
            return radial([pulse_deriv(t - rr, n) for n in range(5)], rr)

        def ingoing(rr: sp.Expr) -> List[sp.Expr]:
            F_in = [pulse_deriv(t + rr, n) for n in range(5)]
            return [sign * coeff for sign, coeff in zip(in_sign, radial(F_in, -rr))]

        # Step 2.a: The regular wave is outgoing + ingoing. In this closed form its
        #           1/rr^5 ... 1/rr terms cancel, so it loses all floating-point precision
        #           as rr -> 0 (and is 0/0 at rr = 0).
        def closed_regular(rr: sp.Expr) -> List[sp.Expr]:
            return [o + i for o, i in zip(outgoing(rr), ingoing(rr))]

        # Step 2.b: Near the origin use the equivalent integral form, which has no
        #           cancellation and no large powers (it follows from Taylor-expanding F):
        #             A = -3 Amp int_{-1}^{1} (1 - z^2)^2 F^(5)(t + rr z) dz,
        #             B = -Amp int (1 - z^2)(1 + z^2) F^(5)(t + rr z) dz,
        #             C = -Amp/4 int (1 + 6 z^2 + z^4) F^(5)(t + rr z) dz,
        #             K_rad = 2 Amp int z (1 - z^2) F^(4)(t + rr z) dz,
        #             L_rad = Amp int z (1 + z^2) F^(4)(t + rr z) dz.
        #           Evaluate it with n_GL-point Gauss-Legendre quadrature, whose error for
        #           sqrt(lambda) rr <= 1/2 is below 1e-24 relative. Only the parity sector
        #           this mode uses is computed: A, B, C for modes 20 and 22; K_rad, L_rad for 21.
        n_GL = 16
        z = sp.Symbol("z", real=True)
        z_pos = [
            root for root in sp.Poly(sp.legendre(n_GL, z), z).nroots(n=50) if root > 0
        ]
        nodes = [-root for root in z_pos] + z_pos
        weights = [
            2 * (1 - zi**2) / (n_GL * sp.legendre(n_GL - 1, zi)) ** 2 for zi in nodes
        ]
        kernels = [
            (lambda x: -3 * (1 - x**2) ** 2, 5),
            (lambda x: -(1 - x**2) * (1 + x**2), 5),
            (lambda x: -(1 + 6 * x**2 + x**4) / 4, 5),
            (lambda x: 2 * x * (1 - x**2), 4),
            (lambda x: x * (1 + x**2), 4),
        ]
        needed = [3, 4] if mode == 21 else [0, 1, 2]

        def near_origin(rr: sp.Expr, rr_ref: Optional[sp.Expr] = None) -> List[sp.Expr]:
            # Quadrature sum of the integrand at rr or, if rr_ref is given, of
            # [integrand at rr] - [integrand at rr_ref], paired node by node, so that the
            # difference is exactly zero in floating point wherever rr equals rr_ref.
            def integrand(zi: sp.Expr, order: int) -> sp.Expr:
                at_rr = pulse_deriv(t + rr * zi, order)
                if rr_ref is None:
                    return at_rr
                return at_rr - pulse_deriv(t + rr_ref * zi, order)

            return [
                (
                    sum(
                        Amp * wi * kernel(zi) * integrand(zi, order)
                        for wi, zi in zip(weights, nodes)
                    )
                    if k in needed
                    else sp.sympify(0)
                )
                for k, (kernel, order) in enumerate(kernels)
            ]

        # Step 2.c: Select the branch. The regular branch uses near_origin (S) for
        #           r < r_s = 1/(2 sqrt(lambda)) and closed_regular (C) elsewhere, combined
        #           without branches or division, with r_lo = min(r, r_s), r_hi = max(r, r_s)
        #           and x = r_lo/r_s:
        #             C(r_hi) + [S(r_lo) - S(r_s)] + [S(r_s) - C(r_s)] (1 - x^2).
        #           For r < r_s this is S(r) + [C(r_s) - S(r_s)] x^2: the near-origin form plus
        #           a matching term at the quadrature-error level that vanishes as r -> 0.
        #           For r >= r_s, sp.Min/sp.Max (C fmin/fmax) clamp exactly, so x = 1 and the
        #           paired S(r_lo) - S(r_s) is exactly zero in floating point, and the result
        #           is exactly C(r): nothing from the near-origin form leaks outward.
        if branch == "outgoing":
            coeffs = outgoing(r)
        elif branch == "ingoing":
            coeffs = ingoing(r)
        else:
            # Clamp in the dimensionless radius sqrt(lambda) r, where the clamp value 1/2
            # is exact in binary, so x_lo is exactly 1/2 wherever r >= r_s.
            r_s = 1 / (2 * sp.sqrt(lam))
            x_lo = sp.Min(sp.sqrt(lam) * r, sp.Rational(1, 2))
            # x_ref = max(x_lo, 1/2) equals 1/2 everywhere, but is built from x_lo (with sp.Abs,
            # so SymPy does not simplify it to 1/2) so that wherever r >= r_s it is bit-for-bit
            # the same value as x_lo; then S(r_lo) - S(r_ref) cancels exactly.
            x_ref = (x_lo + sp.Rational(1, 2) + sp.Abs(x_lo - sp.Rational(1, 2))) / 2
            coeffs = [
                C_hi + S_diff + (S_s - C_s) * (1 - 4 * x_lo**2)
                for C_hi, S_diff, S_s, C_s in zip(
                    closed_regular(sp.Max(r, r_s)),
                    near_origin(x_lo / sp.sqrt(lam), x_ref / sp.sqrt(lam)),
                    near_origin(r_s),
                    closed_regular(r_s),
                )
            ]
        coeffs = [c if k in needed else sp.sympify(0) for k, c in enumerate(coeffs)]
        A, B, C, K_rad, L_rad = coeffs

        # Step 3: Set the metric perturbation h_{ij} for this mode from the radial
        #         coefficients, then the 3-metric gamma_{ij} = eta_{ij} + h_{ij},
        #         where eta_{ij} = diag(1, r^2, r^2 sin^2 theta).
        s = sp.sin(th)
        c = sp.cos(th)

        def perturbation(
            A: sp.Expr, B: sp.Expr, C: sp.Expr, K_rad: sp.Expr, L_rad: sp.Expr
        ) -> List[List[sp.Expr]]:
            hDD = ixp.zerorank2()
            if mode == 20:
                # Step 3.a: Mode 20, even parity, axisymmetric: Y = 3 cos^2 theta - 1
                Y = 3 * c**2 - 1
                hDD[0][0] = A * Y
                hDD[0][1] = hDD[1][0] = -6 * r * B * s * c
                hDD[1][1] = r**2 * (-A * Y / 2 + 3 * C * s**2)
                hDD[2][2] = r**2 * s**2 * (-A * Y / 2 - 3 * C * s**2)
            elif mode == 22:
                # Step 3.b: Mode 22, even parity: P = cos(2 phi), Q = sin(2 phi)
                P = sp.cos(2 * ph)
                Q = sp.sin(2 * ph)
                hDD[0][0] = A * s**2 * P
                hDD[0][1] = hDD[1][0] = 2 * r * B * s * c * P
                hDD[0][2] = hDD[2][0] = -2 * r * B * s**2 * Q
                hDD[1][1] = r**2 * (-A * s**2 * P / 2 + C * (1 + c**2) * P)
                hDD[1][2] = hDD[2][1] = -2 * r**2 * C * s * c * Q
                hDD[2][2] = r**2 * s**2 * (-A * s**2 * P / 2 - C * (1 + c**2) * P)
            else:
                # Step 3.c: Mode 21, odd parity
                hDD[0][1] = hDD[1][0] = r * K_rad * c * sp.sin(ph)
                hDD[0][2] = hDD[2][0] = r * s * K_rad * (c**2 - s**2) * sp.cos(ph)
                hDD[1][1] = -(r**2) * L_rad * s * sp.sin(ph)
                hDD[1][2] = hDD[2][1] = -(r**2) * L_rad * s**2 * c * sp.cos(ph)
                hDD[2][2] = r**2 * s**2 * L_rad * s * sp.sin(ph)
            return hDD

        flatDD = ixp.zerorank2()
        flatDD[0][0] = sp.sympify(1)
        flatDD[1][1] = r**2
        flatDD[2][2] = r**2 * s**2
        coeffs = [A, B, C, K_rad, L_rad]
        hDD = perturbation(*coeffs)

        # Step 4: Set the extrinsic curvature K_{ij} = -1/2 partial_t gamma_{ij}
        #         (alpha = 1, beta^i = 0). Only the radial coefficients depend on t, so
        #         K_{ij} = -1/2 h_{ij}(d coeffs/dt). Then evaluate both on the slice t = t0.
        hDD_dot = perturbation(*[sp.diff(coeff, t) for coeff in coeffs])
        gammaDD = [
            [(flatDD[i][j] + hDD[i][j]).subs(t, t0) for j in range(3)] for i in range(3)
        ]
        KDD = [[(-hDD_dot[i][j] / 2).subs(t, t0) for j in range(3)] for i in range(3)]

        # Step 5: Set the gauge: unit lapse, zero shift, zero shift time derivative.
        alpha = sp.sympify(1)
        betaU = ixp.zerorank1()
        BU = ixp.zerorank1()

        return gammaDD, KDD, alpha, betaU, BU


if __name__ == "__main__":
    import doctest
    import os
    import sys

    import nrpy.reference_metric as refmetric
    import nrpy.validate_expressions.validate_expressions as ve

    results = doctest.testmod()
    if results.failed > 0:
        print(f"Doctest failed: {results.failed} of {results.attempted} test(s)")
        sys.exit(1)
    else:
        print(f"Doctest passed: All {results.attempted} test(s) passed")

    for ID_type in [
        "UIUCBlackHole",
        "StaticTrumpet",
        "OffsetKerrSchild",
        "TeukolskyWave",
        "TeukolskyWave21",
        "TeukolskyWave22",
    ]:
        ID = InitialData_Spherical(ID_type)
        results_dict = ve.process_dictionary_of_expressions(
            ID.__dict__, fixed_mpfs_for_free_symbols=True
        )
        ve.compare_or_generate_trusted_results(
            os.path.abspath(__file__),
            os.getcwd(),
            # File basename. If this is set to "trusted_module_test1", then
            #   trusted results_dict will be stored in tests/trusted_module_test1.py
            f"{os.path.splitext(os.path.basename(__file__))[0]}_{ID_type}",
            results_dict,
        )

    # Step 1: Validate the Teukolsky-wave data with a closed-form spot check and analytic identities.
    TW = InitialData_Spherical("TeukolskyWave")
    xx = [TW.r, TW.th, TW.ph]
    TW_Amp, TW_lambda, TW_t0 = sp.symbols("TW_Amp TW_lambda TW_t0", real=True)
    etaDD = ixp.zerorank2()
    etaDD[0][0] = sp.sympify(1)
    etaDD[1][1] = xx[0] ** 2
    etaDD[2][2] = xx[0] ** 2 * sp.sin(xx[1]) ** 2

    # Step 1.a: Closed-form spot check of the outgoing mode-20 formulas at u = t0 - r = 0
    #           (t0 = r = 1, theta = pi/4, phi = pi/6, lambda = 1, Amp = 10^-6), compared
    #           exactly. At u = 0 the pulse derivatives are F = F'' = F'''' = 0, F' = 1,
    #           F''' = -6 lambda, F''''' = 60 lambda^2, so A = 72 Amp, B = 0, C = -18 Amp,
    #           dA/dt = -72 Amp, dB/dt = 48 Amp, dC/dt = 90 Amp. This is a hand
    #           evaluation of the same formulas, not an independent benchmark.
    point = {
        xx[0]: 1,
        xx[1]: sp.pi / 4,
        xx[2]: sp.pi / 6,
        TW_lambda: 1,
        TW_t0: 1,
        TW_Amp: sp.Rational(1, 10**6),
    }
    gammaDD_bench = ixp.zerorank2()
    gammaDD_bench[0][0] = sp.Rational(250009, 250000)
    gammaDD_bench[1][1] = sp.Rational(199991, 200000)
    gammaDD_bench[2][2] = sp.Rational(1000009, 2000000)
    KDD_bench = ixp.zerorank2()
    KDD_bench[0][0] = sp.Rational(18, 10**6)
    KDD_bench[0][1] = KDD_bench[1][0] = sp.Rational(72, 10**6)
    KDD_bench[1][1] = sp.Rational(-765, 10**7)
    KDD_bench[2][2] = sp.Rational(2925, 10**8)
    gammaDD_out, KDD_out = TW.TeukolskyWave(branch="outgoing", mode=20)[:2]
    for i in range(3):
        for j in range(3):
            assert sp.simplify(gammaDD_out[i][j].subs(point) - gammaDD_bench[i][j]) == 0
            assert sp.simplify(KDD_out[i][j].subs(point) - KDD_bench[i][j]) == 0

    # Step 1.b: Structural checks for each mode, evaluated with the same fixed numerical
    #           inputs as the trusted results (randomly sampled inputs can lose too much
    #           precision to the closed form's 1/r^5 terms). These inputs fall in the
    #           near-origin series region, so the checks run on both the returned regular
    #           branch and its closed form, outgoing + ingoing. With
    #           h_{ij} = gamma_{ij} - eta_{ij} and the parity matrix P = diag(1, -1, 1):
    #           symmetry, zero amplitude and amplitude linearity,
    #           K_{ij}(t0 = 0) = 0 (time-symmetric slice), trace-free eta^{ij} h_{ij} = 0,
    #           and the mode's angular symmetry: mode 20 independent of phi; mode 22
    #           unchanged under phi -> phi + pi and odd under phi -> phi + pi/2; tensor parity
    #           P h(r, pi - theta, phi + pi) P = +h (modes 20, 22) or -h (mode 21).
    rfm = refmetric.reference_metric["Spherical"]
    rfm_xx_to_xx = dict(zip(rfm.xx, xx))
    GammaUDD = [
        [
            [rfm.GammahatUDD[i][j][k].subs(rfm_xx_to_xx) for k in range(3)]
            for j in range(3)
        ]
        for i in range(3)
    ]

    parity = [1, -1, 1]
    flip = {xx[1]: sp.pi - xx[1], xx[2]: xx[2] + sp.pi}
    for mode_TW in (20, 21, 22):
        gammaDD_reg, KDD_reg, alpha_TW, betaU_TW, BU_TW = TW.TeukolskyWave(mode=mode_TW)
        assert alpha_TW == 1 and betaU_TW == [0, 0, 0] and BU_TW == [0, 0, 0]
        gammaDD_out, KDD_out = TW.TeukolskyWave(branch="outgoing", mode=mode_TW)[:2]
        gammaDD_in, KDD_in = TW.TeukolskyWave(branch="ingoing", mode=mode_TW)[:2]
        hDD_reg = [
            [gammaDD_reg[i][j] - etaDD[i][j] for j in range(3)] for i in range(3)
        ]
        hDD_closed = [
            [gammaDD_out[i][j] + gammaDD_in[i][j] - 2 * etaDD[i][j] for j in range(3)]
            for i in range(3)
        ]
        KDD_closed = [
            [KDD_out[i][j] + KDD_in[i][j] for j in range(3)] for i in range(3)
        ]
        parity_sign = -1 if mode_TW == 21 else 1
        for hDD_chk, KDD_chk in ((hDD_reg, KDD_reg), (hDD_closed, KDD_closed)):
            trace_h: sp.Expr = sp.sympify(0)
            for i in range(3):
                trace_h += hDD_chk[i][i] / etaDD[i][i]
                for j in range(i, 3):
                    assert ve.check_zero(
                        hDD_chk[i][j] - hDD_chk[j][i], fixed_mpfs_for_free_symbols=True
                    )
                    assert ve.check_zero(
                        KDD_chk[i][j] - KDD_chk[j][i], fixed_mpfs_for_free_symbols=True
                    )
                    assert ve.check_zero(
                        KDD_chk[i][j].subs(TW_t0, 0), fixed_mpfs_for_free_symbols=True
                    )
                    for expr in (hDD_chk[i][j], KDD_chk[i][j]):
                        assert ve.check_zero(
                            expr.subs(TW_Amp, 0), fixed_mpfs_for_free_symbols=True
                        )
                        assert ve.check_zero(
                            expr.subs(TW_Amp, 2 * TW_Amp) - 2 * expr,
                            fixed_mpfs_for_free_symbols=True,
                        )
                        assert ve.check_zero(
                            parity[i] * parity[j] * expr.subs(flip, simultaneous=True)
                            - parity_sign * expr,
                            fixed_mpfs_for_free_symbols=True,
                        )
                        if mode_TW == 20:
                            assert ve.check_zero(
                                sp.diff(expr, xx[2]), fixed_mpfs_for_free_symbols=True
                            )
                        if mode_TW == 22:
                            assert ve.check_zero(
                                expr.subs(xx[2], xx[2] + sp.pi) - expr,
                                fixed_mpfs_for_free_symbols=True,
                            )
                            assert ve.check_zero(
                                expr.subs(xx[2], xx[2] + sp.pi / 2) + expr,
                                fixed_mpfs_for_free_symbols=True,
                            )
            assert ve.check_zero(trace_h, fixed_mpfs_for_free_symbols=True)
        # Step 1.c: Check that the outgoing and ingoing h_{ij} (whose sum is the closed
        #           form of the regular branch) are each divergence-free,
        #           eta^{jj} D_j h_{ij} = 0, where
        #           D_j h_{ij} = h_{ij,j} - Gamma^l_{ji} h_{lj} - Gamma^l_{jj} h_{il}.
        for gammaDD_branch in (gammaDD_out, gammaDD_in):
            for i in range(3):
                div_hD: sp.Expr = sp.sympify(0)
                for j in range(3):
                    hDD_covdD = sp.diff(gammaDD_branch[i][j] - etaDD[i][j], xx[j])
                    for l in range(3):
                        hDD_covdD -= GammaUDD[l][j][i] * (
                            gammaDD_branch[l][j] - etaDD[l][j]
                        ) + GammaUDD[l][j][j] * (gammaDD_branch[i][l] - etaDD[i][l])
                    div_hD += hDD_covdD / etaDD[j][j]
                assert ve.check_zero(div_hD, fixed_mpfs_for_free_symbols=True)
        # Step 1.d: Check the regular branch against its closed form. Outside the switch
        #           radius r_s = 1/(2 sqrt(lambda)) (here r = 2) they agree exactly. At r = 0
        #           every component is finite. Just inside the switch (r = 0.49,
        #           lambda = 1, t0 = 0.3), where the series truncation error is largest, they
        #           agree to 1e-13 (components are O(1) to O(100) for Amp = lambda = 1),
        #           evaluated with 50 digits.
        angles_amp_lambda_t0 = {
            xx[1]: sp.Rational(7, 10),
            xx[2]: sp.Rational(11, 10),
            TW_Amp: 1,
            TW_lambda: 1,
            TW_t0: sp.Rational(3, 10),
        }
        for i in range(3):
            for j in range(i, 3):
                for reg_ij, closed_ij in (
                    (hDD_reg[i][j], hDD_closed[i][j]),
                    (KDD_reg[i][j], KDD_closed[i][j]),
                ):
                    assert ve.check_zero(
                        (reg_ij - closed_ij).subs(xx[0], 2),
                        fixed_mpfs_for_free_symbols=True,
                    )
                    origin_value = sp.N(
                        reg_ij.subs(angles_amp_lambda_t0).subs(xx[0], 0), 50
                    )
                    assert origin_value.is_finite
                    near_switch_diff = sp.N(
                        (reg_ij - closed_ij)
                        .subs(angles_amp_lambda_t0)
                        .subs(xx[0], sp.Rational(49, 100)),
                        50,
                    )
                    assert abs(near_switch_diff) < 1e-13

    # Step 2: Check that the standard-gauge override is rejected for every mode.
    for ID_type in ["TeukolskyWave", "TeukolskyWave21", "TeukolskyWave22"]:
        try:
            InitialData_Spherical(ID_type, override_gauge_with_standard=True)
        except ValueError as exc:
            assert f"{ID_type} requires alpha=1 and betaU=0" in str(exc)
        else:
            raise AssertionError(f"{ID_type} must reject the standard-gauge override.")

    print(
        "*** PASS *** TeukolskyWave spot check, analytic identities, and origin series validated."
    )
