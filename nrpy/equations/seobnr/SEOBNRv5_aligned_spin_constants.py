"""
Construct the SEOBNRv5 NR-derived constants.

Authors: Siddharth Mahesh
sm0193 at mix dot wvu dot edu
Zachariah B. Etienne
zachetie at gmail *dot com

The SEOBNRv5 model relies on NR-calibrated or inferred constants
for improving the accuracy of the EOB Hamiltonian and merger-ringdown waveform.
The Backwards-One Body (BOB) formalism relies on the properties of the remnant black hole
for the merger-ringdown waveform and NQC corrections.
The NR constants are expressed in terms of the binary masses (m1, m2), and spins (chi1, chi2).

"""

# Step P1: Import needed modules:
from typing import Any, Dict, cast

import sympy as sp

from nrpy.equations.grhd.Min_Max_and_Piecewise_Expressions import (
    coord_greater_bound,
    coord_less_bound,
)
from nrpy.helpers.float_to_rational import f2r

# The name of this module is given by __name__:
thismodule = __name__


class SEOBNR_aligned_spin_constants:
    """
    Compute SEOBNR aligned-spin constants and optional precessing-remnant stages.

    The (2,2) peak-amplitude fit nu * hNR["(2 , 2)"] and the (2,2) peak-frequency
    fit omegaNR["(2 , 2)"] are also written out in the merger-ringdown modules.
    BOB uses the opposite sign convention for the peak frequency.

    Doctests:
    >>> import sympy as sp
    >>> from nrpy.equations.seobnr.BOB_aligned_spin_waveform_quantities import (
    ...     BOB_aligned_spin_waveform_quantities,
    ... )
    >>> from nrpy.equations.seobnr.SEOBNRv5_aligned_spin_merger_quantities import (
    ...     SEOBNRv5_aligned_spin_merger_quantities,
    ... )
    >>> const = SEOBNR_aligned_spin_constants()
    >>> bob = BOB_aligned_spin_waveform_quantities()
    >>> merger = SEOBNRv5_aligned_spin_merger_quantities()
    >>> values = {
    ...     sp.Symbol("m1", real=True): sp.Rational(3, 5),
    ...     sp.Symbol("m2", real=True): sp.Rational(2, 5),
    ...     sp.Symbol("chi1", real=True): sp.Rational(3, 10),
    ...     sp.Symbol("chi2", real=True): -sp.Rational(1, 5),
    ... }
    >>> h22 = (const.nu * const.hNR["(2 , 2)"]).subs(values)
    >>> w22 = const.omegaNR["(2 , 2)"].subs(values)
    >>> abs(sp.N(h22 - bob.h_t_attach.subs(values), 30)) < sp.Float("1e-25")
    True
    >>> abs(sp.N(h22 - merger.h_t_attach.subs(values), 30)) < sp.Float("1e-25")
    True
    >>> abs(sp.N(w22 + bob.w_t_attach.subs(values), 30)) < sp.Float("1e-25")
    True
    >>> abs(sp.N(w22 - merger.w_t_attach.subs(values), 30)) < sp.Float("1e-25")
    True
    """

    a_f_nonprecessing_reference: sp.Expr
    a_f_precessing: sp.Expr
    chi1_mag_precessing: sp.Expr
    chi2_mag_precessing: sp.Expr
    cos_alpha_nonzero: sp.Expr
    cos_alpha_precessing: sp.Expr
    cos_beta_nonzero: sp.Expr
    cos_beta_precessing: sp.Expr
    cos_betas_precessing: sp.Expr
    cos_gamma_nonzero: sp.Expr
    cos_gamma_precessing: sp.Expr
    cos_gammas_precessing: sp.Expr
    ell_precessing: sp.Expr
    sign_final_spin_precessing: sp.Expr
    sin_beta_precessing: sp.Expr
    sin_gamma_precessing: sp.Expr
    sqrt_arg_precessing: sp.Expr

    def __init__(
        self,
        calibration_no_spin: bool = False,
        calibration_spin: bool = False,
        nrpy_calibrated: bool = False,
    ) -> None:
        """
        Compute the SEOBNR aligned-spin constants.

        This constructor sets up the necessary symbolic variables and expressions
        used in the computation of the SEOBNR aligned-spin constants. It
        initializes class variables like mass parameters, spin parameters, and
        computes the NR calibration as well as the remnant properties of the black hole.
        The key outputs of the SEOBNRv5_aligned_spin_constants class are:
            - 'a_6' : the pseudo-5PN non-spinning Hamiltonian
                            calibration parameter for the SEOBNRv5 model.
                            Equation 78 of https://arxiv.org/pdf/2303.18039.
                            This is only computed in production mode (both
                            calibration_no_spin and calibration_spin are False);
                            it is an external calibration input in both
                            calibration_no_spin and calibration_spin modes.
            - 'Delta_t' : the time delay between the peak of the (l=2,m=2) mode
                            and the time when the EOB perturber crosses
                            the innermost stable circular orbit (ISCO) of the remnant.
                            Always defined as Delta_t_NS + Delta_t_S.
                            In production mode (calibration_no_spin and calibration_spin are False),
                            it is evaluated from either Equations 79 & 80 of
                            https://arxiv.org/pdf/2303.18039 (if nrpy_calibrated is
                            False), or the NRPy-calibrated fit (if nrpy_calibrated is
                            True; currently this option only applies to the
                            non-spinning coefficients).
                            Delta_t_NS is an external calibration input in both
                            calibration_no_spin and calibration_spin modes. Delta_t_S
                            is an external calibration input only in calibration_spin
                            mode; it is zero in calibration_no_spin mode.
            - 'd_SO' : the spin-orbit calibration parameter for the SEOBNRv5 model.
                            Equation 81 of https://arxiv.org/pdf/2303.18039.
                            This is only computed if calibration_spin is False.
            - 'a_f' : the final spin of the remnant black hole
                            using https://arxiv.org/pdf/1605.01938 and implemented in
                            https://lscsoft.docs.ligo.org/lalsuite/lalinference/nrutils_8py_source.html#l01020
                            with inputs "M3J4" for M=3 and J=4.
            - 'M_f' : the final mass of the remnant black hole
                            using https://arxiv.org/abs/1611.00332 and implemented in
                            bbh_final_mass_non_precessing_UIB2016() in
                            https://arxiv.org/src/1611.00332v2/anc/FinalStateUIB2016.py
                            with version="v2" as input.
            - 'rISCO' : the ISCO radius of the remnant black hole.
                            using Equation 2.21 of Bardeen, Press, and Teukolsky,
                            https://ui.adsabs.harvard.edu/abs/1972ApJ...178..347B/abstract
            - 'rstop' : the radius of the remnant black hole at the time of ISCO crossing.

        :param calibration_no_spin: Flag to enable/disable calibration of the non-spinning parameters
        :param calibration_spin: Flag to enable/disable calibration of the spinning parameters
        :param nrpy_calibrated: Flag to use the nrpy calibrated versions
        :raises ValueError: If both calibration_no_spin and calibration_spin are True, or if nrpy_calibrated is True together with either calibration mode
        """
        # The calibration process for the SEOBNRv5 is done in two steps:
        # 1. Calibration of the non-spinning coefficients
        # 2. Calibration of the spin-dependent coefficients
        # Therefore, the C code can only be generated for one of the above calibration options.
        if calibration_no_spin and calibration_spin:
            raise ValueError(
                "calibration_no_spin and calibration_spin cannot both be True."
            )
        # Add an error flag if nrpy_calibrated and either of the calibration flags are true
        # as we can either generate a "calibration" code or a "calibrated" code.
        if (calibration_no_spin or calibration_spin) and nrpy_calibrated:
            raise ValueError(
                "cannot use nrpy_calibrated=True values in calibration mode."
            )
        self.m1, self.m2, self.chi1, self.chi2 = sp.symbols(
            "m1 m2 chi1 chi2", real=True
        )
        m1 = self.m1
        m2 = self.m2
        chi1 = self.chi1
        chi2 = self.chi2
        M = m1 + m2
        nu = m1 * m2 / M**2
        self.nu = nu
        delta = (m1 - m2) / (m1 + m2)
        chiS = (chi1 + chi2) / 2
        chiA = (chi1 - chi2) / 2
        chi21A = (chiS / (1 - 1.3 * nu)) * delta + chiA
        chi33 = chiS * delta + chiA
        chi44A = (1 - 5 * nu) * chiS + chiA * delta
        chi = chiS + chiA * (delta / (1 - 2 * nu))

        self.nrpy_calibrated = nrpy_calibrated
        # compute calibration parameters
        if calibration_no_spin:
            # This is the first (non-spinning) calibration stage so we have no precalculated values
            self.a6, self.Delta_t_NS = sp.symbols("a6 Delta_t_NS", real=True)
            # In non-spinning calibration, spin-dependent calibration terms are disabled:
            # we set dSO and Delta_t_S to 0. The calibration workflow should supply chi1=chi2=0.
            self.dSO: sp.Expr = sp.sympify(0)
            self.Delta_t_S: sp.Expr = sp.sympify(0)
        elif calibration_spin:
            # In the second (spin-aligned) calibration stage,
            # the calibration algorithm injects values of a_6 and Delta_t
            # and then optimizes for Delta_t_S and dSO.
            # Therefore, declare all calibration parameters as symbols
            self.a6, self.Delta_t_NS = sp.symbols("a6 Delta_t_NS", real=True)
            self.dSO, self.Delta_t_S = sp.symbols("dSO Delta_t_S", real=True)

        else:
            # This is the post-calibration stage and all values are precalculated
            self.compute_calibration_params()
        # For all stages Delta_t is defined as the sum of non-spinning and spinning parameters
        self.Delta_t = self.Delta_t_NS + self.Delta_t_S
        # Final mass and spin computation
        self.final_spin_non_precessing_HBR2016()
        self.final_mass_non_precessing_UIB2016()
        self.rISCO = self.Kerr_ISCO_radius(self.a_f)
        nrpyAbs_to_Abs: Dict[Any, Any] = {sp.Function("nrpyAbs"): sp.Abs}
        self.rstop = -1 * coord_less_bound(self.Delta_t, sp.sympify(0)).subs(
            nrpyAbs_to_Abs
        ) + f2r(0.98) * self.rISCO * coord_greater_bound(
            self.Delta_t, sp.sympify(0)
        ).subs(
            nrpyAbs_to_Abs
        )
        # strain NR fits at t_match
        self.hNR: Dict[str, sp.Expr] = {}
        self.omegaNR: Dict[str, sp.Expr] = {}
        modes = [(2, 2), (3, 3), (2, 1), (4, 4), (4, 3), (5, 5), (3, 2)]
        for mode in modes:
            l, m = mode
            self.hNR.update({f"({l} , {m})": sp.sympify(0)})
            self.omegaNR.update({f"({l} , {m})": sp.sympify(0)})

        self.hNR["(2 , 2)"] = sp.Abs(
            f2r(0.43014673069078152023) * nu * chi**3
            - f2r(0.08493901280736430859) * chi**3
            + f2r(0.61988944517825661507) * nu**2 * chi**2
            - f2r(0.02082621429567295401) * chi**2
            - f2r(13.35761402231352157344) * nu**3 * chi
            + f2r(7.19426416189229733789) * nu**2 * chi
            - f2r(1.74313546783413597652) * nu * chi
            + f2r(0.18693991146784910695) * chi
            + f2r(71.97969776036882194603) * nu**4
            - f2r(46.87585958426210908101) * nu**3
            + f2r(12.44040490932310127903) * nu**2
            - f2r(0.86828935763242798274) * nu
            + f2r(1.46709663479911811557)
        )

        self.omegaNR["(2 , 2)"] = (
            f2r(5.89352329617707670906) * nu**4
            + f2r(3.75145580491965446868) * nu**3 * chi
            - f2r(3.34930536209472551334) * nu**3
            - f2r(0.97140932625194231775) * nu**2 * chi**2
            - f2r(1.69734302394369973577) * nu**2 * chi
            + f2r(0.28539204856044564362) * nu**2
            + f2r(0.2419483723662931296) * nu * chi**3
            + f2r(0.51801427018052081941) * nu * chi**2
            + f2r(0.25096450064948544467) * nu * chi
            - f2r(0.31709602351033533418) * nu
            - f2r(0.01525897668158244028) * chi**4
            - f2r(0.06692658483513916345) * chi**3
            - f2r(0.08715176045684569495) * chi**2
            - f2r(0.09133931944098934441) * chi
            - f2r(0.2685414392185025978)
        )

        self.hNR["(3 , 3)"] = sp.Abs(
            f2r(-0.088371) * chi33**2 * delta * nu
            + f2r(0.036258) * chi33**2 * delta
            + f2r(1.057731) * chi33 * nu**2
            - f2r(0.466709) * chi33 * nu
            + f2r(0.099546) * chi33
            + f2r(1.96267) * delta * nu**2
            + f2r(0.027833) * delta * nu
            + f2r(0.558808) * delta
        )

        self.omegaNR["(3 , 3)"] = (
            f2r(8.88716288087403682994) * nu**3
            - f2r(0.74592378229749944918) * nu**2 * chi
            - f2r(4.22683134159469808822) * nu**2
            + f2r(0.34667482329409210484) * nu * chi**2
            + f2r(0.4789145868044565324) * nu * chi
            - f2r(0.04514088822512542926) * chi**3
            - f2r(0.11941861972305316264) * chi**2
            - f2r(0.17467027880037502841) * chi
            - f2r(0.42716659841853366064)
        )

        self.hNR["(2 , 1)"] = sp.Abs(
            -0.033175 * chi21A**3 * delta
            + 0.086356 * chi21A**2 * delta * nu
            - 0.049897 * chi21A**2 * delta
            + 0.012706 * chi21A * delta
            + 0.168668 * chi21A * nu
            - 0.285597 * chi21A
            + 1.067921 * delta * nu**2
            - 0.189346 * delta * nu
            + 0.431426 * delta
        )

        self.omegaNR["(2 , 1)"] = (
            -f2r(1.96515745599907942776) * nu**3
            - f2r(0.16885361554827885144) * nu**2 * chi
            + f2r(0.53085041746959926723) * nu**2
            + f2r(0.07734281111269736275) * nu * chi**2
            + f2r(0.15938183067714695174) * nu * chi
            - f2r(0.2379037879767669228) * nu
            - f2r(0.01009016749505482584) * chi**3
            - f2r(0.02410957086017969861) * chi**2
            - f2r(0.04763491663090872047) * chi
            - f2r(0.17652608750683201899)
        )

        self.hNR["(4 , 4)"] = sp.Abs(
            0.031483 * chi44A**2
            - 0.180165 * chi44A * nu
            + 0.063931 * chi44A
            + 6.239418 * nu**3
            - 1.947473 * nu**2
            - 0.615307 * nu
            + 0.262533
        )

        self.omegaNR["(4 , 4)"] = (
            f2r(13.65133489176671410803) * nu**3
            - f2r(0.76871184038256423765) * nu**2 * chi
            - f2r(5.49032933904132924852) * nu**2
            + f2r(0.4158639192986712807) * nu * chi**2
            + f2r(0.5925675710398274898) * nu * chi
            - f2r(0.04252924146785119763) * chi**3
            - f2r(0.1552216774031633939) * chi**2
            - f2r(0.24450814728556427569) * chi
            - f2r(0.57404100593064200098)
        )

        self.hNR["(4 , 3)"] = sp.Abs(
            -0.071554 * chi33**2 * delta * nu
            + 0.021932 * chi33**2 * delta
            - 1.738079 * chi33 * nu**2
            + 0.436576 * chi33 * nu
            - 0.020081 * chi33
            + 0.809615 * delta * nu**2
            - 0.273364 * delta * nu
            + 0.07442 * delta
        )

        self.omegaNR["(4 , 3)"] = (
            -f2r(55.53410548228862353426) * nu**3
            - f2r(0.90591912935891649727) * nu**2 * chi
            + f2r(23.91327719774037419143) * nu**2
            + f2r(0.22690304977596567615) * nu * chi**2
            + f2r(0.29109174621004529904) * nu * chi
            - f2r(3.48798589848595197438) * nu
            - f2r(0.0379192517897683698) * chi**3
            - f2r(0.0872880306983466886) * chi**2
            - f2r(0.11979971300165934145) * chi
            - f2r(0.3430602590276149999)
        )

        self.hNR["(3 , 2)"] = sp.Abs(
            0.02259 * chi**2
            + 0.307803 * chi * nu
            - 0.020771 * chi
            + 8.917771 * nu**3
            - 2.194506 * nu**2
            - 0.387911 * nu
            + 0.155446
        )

        self.omegaNR["(3 , 2)"] = (
            -f2r(2.34602394381327350459) * nu**3
            - f2r(2.75863454206899216814) * nu**2 * chi
            + f2r(1.57985993022275095221) * nu**2
            + f2r(0.81135314747739029073) * nu * chi
            - f2r(0.31775591479035469877) * nu
            - f2r(0.04564745621234577583) * chi**2
            - f2r(0.11247674297883318573) * chi
            - f2r(0.33114128825887062524)
        )

        self.hNR["(5 , 5)"] = sp.Abs(
            -7.402839 * chi33 * nu**3
            + 3.965852 * chi33 * nu**2
            - 0.762776 * chi33 * nu
            + 0.062757 * chi33
            + 1.093812 * delta * nu**2
            - 0.462142 * delta * nu
            + 0.125468 * delta
        )

        self.omegaNR["(5 , 5)"] = (
            f2r(13.81386002062406426205) * nu**3
            - f2r(3.0457597325553762424) * nu**2 * chi
            - f2r(6.61611019771898423159) * nu**2
            + f2r(0.80275927256688528466) * nu * chi**2
            + f2r(1.43470995594104122617) * nu * chi
            + f2r(0.47247403131411785937) * nu
            - f2r(0.09162925213075370778) * chi**3
            - f2r(0.24664558041625297968) * chi**2
            - f2r(0.32959068465244367729) * chi
            - f2r(0.58934113264394660803)
        )

    def Kerr_ISCO_radius(self, a: sp.Expr) -> sp.Expr:
        """
        Compute the radius of the innermost stable circular orbit (ISCO) of a Kerr black hole.

        :param a: dimensionless spin parameter of the Kerr black hole.
        :return: radius of the ISCO in Boyer-Lindquist coordinates.
        """
        # restrict a to 1.
        a_ceil_one = (a + 1 - sp.Abs(a - 1)) / 2
        z1 = 1 + (1 - a_ceil_one**2) ** (sp.Rational(1, 3)) * (
            (1 + a_ceil_one) ** (sp.Rational(1, 3))
            + (1 - a_ceil_one) ** (sp.Rational(1, 3))
        )
        z2 = sp.sqrt(3 * a_ceil_one**2 + z1**2)
        a_sign = sp.sign(a_ceil_one)
        return cast(sp.Expr, 3 + z2 - sp.sqrt((3 - z1) * (3 + z1 + 2 * z2)) * a_sign)

    def compute_calibration_params(
        self,
    ) -> None:
        """Compute the calibration parameters for the SEOBNRv5 aligned-spin model."""
        m1 = self.m1
        m2 = self.m2
        chi1 = self.chi1
        chi2 = self.chi2
        M = m1 + m2
        nu = m1 * m2 / M**2
        ap = (m1 * chi1 + m2 * chi2) / M**2
        am = (m1 * chi1 - m2 * chi2) / M**2
        self.pySEOBNR_par_a6 = [
            f2r(4.17877875e01),
            f2r(-3.02193382e03),
            f2r(3.34144394e04),
            f2r(-1.69019140e05),
            f2r(3.29523262e05),
        ]

        self.pyseobnr_dSO = (
            -f2r(7.71251231383957) * am**3
            - f2r(17.2294679794015) * am**2 * ap
            - f2r(238.430383378296) * am**2 * nu
            + f2r(69.5461667822545) * am**2
            - f2r(10.5225438990315) * am * ap**2
            + f2r(362.767393298729) * am * ap * nu
            - f2r(85.8036338010274) * am * ap
            - f2r(1254.66845939312) * am * nu**2
            + f2r(472.431937787377) * am * nu
            - f2r(39.742317057316) * am
            - f2r(7.58458103577458) * ap**3
            - f2r(42.7601129678844) * ap**2 * nu
            + f2r(18.1783435552183) * ap**2
            - f2r(201.905934468847) * ap * nu**2
            - f2r(90.5790079104259) * ap * nu
            + f2r(49.6299175121658) * ap
            + f2r(478.546231305475) * nu**3
            + f2r(679.521769948995) * nu**2
            - f2r(177.334831768076) * nu
            - f2r(37.6897780220529)
        )
        self.Delta_t_S = nu ** (sp.Rational(-1, 5) + 0 * nu) * (
            f2r(8.39238879807543) * am**2 * ap
            - f2r(16.9056858928167) * am**2 * nu
            + f2r(7.23410583477034) * am**2
            + f2r(6.38975598319936) * am * ap**2
            + f2r(179.569824846781) * am * ap * nu
            - f2r(40.6063653476775) * am * ap
            + f2r(144.253395844761) * am * nu**2
            - f2r(90.1929138487509) * am * nu
            + f2r(14.2203101910927) * am
            - f2r(6.78913884987037) * ap**4
            + f2r(5.39962303470497) * ap**3
            - f2r(132.224950777226) * ap**2 * nu
            + f2r(49.8016443361381) * ap**2
            + f2r(384.201018794943) * ap * nu**2
            - f2r(141.253181790353) * ap * nu
            + f2r(17.5710132409988) * ap
        )
        self.pySEOBNR_par_dtns = [
            f2r(1.00513217e01),
            -f2r(5.96231800e01),
            -f2r(1.05687385e03),
            -f2r(9.79317619e03),
            f2r(5.55652392e04),
        ]

        # nrpy calibrated fits. Will be found in upcoming waveform systematics paper and companion repo.
        # Sid: will update this once the companion repo goes public.
        self.nrpy_par_a6 = [
            f2r(38.42740427568258),
            f2r(-3045.776059673495),
            f2r(32619.794221356777),
            f2r(-163398.03196801365),
            f2r(322345.94354854507),
        ]
        self.nrpy_par_dtns = [
            f2r(11.070193154716089),
            f2r(-59.63184230184489),
            f2r(-1230.330177076144),
            f2r(-17121.431433093665),
            f2r(86096.77583093019),
        ]

        par_dt = self.nrpy_par_dtns if self.nrpy_calibrated else self.pySEOBNR_par_dtns
        self.Delta_t_NS = self.nu ** (-sp.Rational(1, 5) + par_dt[0] * self.nu) * (
            par_dt[1]
            + par_dt[2] * self.nu
            + par_dt[3] * self.nu**2
            + par_dt[4] * self.nu**3
        )

        par_a6 = self.nrpy_par_a6 if self.nrpy_calibrated else self.pySEOBNR_par_a6
        self.a6 = (
            par_a6[0]
            + par_a6[1] * self.nu
            + par_a6[2] * self.nu**2
            + par_a6[3] * self.nu**3
            + par_a6[4] * self.nu**4
        )

    def hbr2016_ell_m3j4(self, chi1z: sp.Expr, chi2z: sp.Expr) -> sp.Expr:
        """
        Compute the HBR2016 M3J4 orbital-angular-momentum fit.

        :param chi1z: Spin of body 1 projected along the orbital angular momentum.
        :param chi2z: Spin of body 2 projected along the orbital angular momentum.
        :return: HBR2016 M3J4 fitted orbital angular momentum.
        """
        m1 = self.m1
        m2 = self.m2
        nM = 3
        nJ = 4
        k = sp.zeros(4, 5)
        k[0, 0] = -f2r(5.97723)
        k[0, 1] = f2r(3.39221)
        k[0, 2] = f2r(4.48865)
        k[0, 3] = -f2r(5.77101)
        k[0, 4] = -f2r(13.0459)
        k[1, 0] = f2r(35.1278)
        k[1, 1] = -f2r(72.9336)
        k[1, 2] = -f2r(86.0036)
        k[1, 3] = f2r(93.7371)
        k[1, 4] = f2r(200.975)
        k[2, 0] = -f2r(146.822)
        k[2, 1] = f2r(387.184)
        k[2, 2] = f2r(447.009)
        k[2, 3] = -f2r(467.383)
        k[2, 4] = -f2r(884.339)
        k[3, 0] = f2r(223.911)
        k[3, 1] = -f2r(648.502)
        k[3, 2] = -f2r(697.177)
        k[3, 3] = f2r(753.738)
        k[3, 4] = f2r(1166.89)
        xi = f2r(0.474046)
        q = m2 / m1
        nu = m1 * m2 / (m1 + m2) ** 2
        atot = (chi1z + chi2z * q * q) / ((1 + q) * (1 + q))
        aeff = atot + xi * nu * (chi1z + chi2z)
        rISCOeff = self.Kerr_ISCO_radius(aeff)
        LISCOeff = (sp.Rational(2, 3) / sp.sqrt(3)) * (
            1 + 2 * sp.sqrt(3 * rISCOeff - 2)
        )
        EISCOeff = sp.sqrt(1 - 2 / (3 * rISCOeff))
        aeff_j = [1, aeff, aeff**2, aeff**3, aeff**4]
        nu_i = [1, nu, nu**2, nu**3]
        ksum: sp.Expr = sp.sympify(0)
        for i in range(nM + 1):
            for j in range(nJ + 1):
                ksum += k[i, j] * nu_i[i] * aeff_j[j]

        return sp.Abs(LISCOeff - 2 * atot * (EISCOeff - 1) + nu * ksum)

    def final_spin_non_precessing_HBR2016(
        self,
    ) -> None:
        """
        Compute the final spin for the SEOBNRv5 aligned-spin model.
        The spin is calculated using the non-precessing HBR2016 fits with version "M3J4"
        as outlined in https://lscsoft.docs.ligo.org/lalsuite/lalinference/nrutils_8py_source.html
        """
        q = self.m2 / self.m1
        atot = (self.chi1 + self.chi2 * q * q) / ((1 + q) * (1 + q))
        ell = self.hbr2016_ell_m3j4(self.chi1, self.chi2)
        self.a_f = atot + ell / (1 / q + 2 + q)

    def final_spin_precessing_HBR2016(self) -> None:
        """
        Construct the staged symbolic HBR2016 M3J4 precessing final-spin fit.

        The staged expressions permit generated C to guard zero spin magnitudes before
        evaluating normalized dot products, without duplicating the calibrated fit.
        Calling this method populates the ``*_precessing`` and ``*_nonzero``
        attributes declared on the class; the constructor intentionally does not
        build these comparatively expensive optional expressions.
        """
        chi1_x, chi1_y, chi1_z, chi2_x, chi2_y, chi2_z = sp.symbols(
            "chi1_x chi1_y chi1_z chi2_x chi2_y chi2_z", real=True
        )
        (
            chi1_mag,
            chi2_mag,
            cos_beta,
            cos_gamma,
            sin_beta,
            sin_gamma,
            cos_betas,
            cos_gammas,
            cos_alpha,
            ell,
            sqrt_arg,
            sign_final_spin,
        ) = sp.symbols(
            "chi1_mag chi2_mag cos_beta cos_gamma sin_beta sin_gamma "
            "cos_betas cos_gammas cos_alpha ell sqrt_arg "
            "sign_final_spin",
            real=True,
        )

        self.chi1_mag_precessing = sp.sqrt(chi1_x**2 + chi1_y**2 + chi1_z**2)
        self.chi2_mag_precessing = sp.sqrt(chi2_x**2 + chi2_y**2 + chi2_z**2)
        self.cos_beta_nonzero = sp.Max(
            sp.sympify(-1), sp.Min(sp.sympify(1), self.chi1 / chi1_mag)
        )
        self.cos_gamma_nonzero = sp.Max(
            sp.sympify(-1), sp.Min(sp.sympify(1), self.chi2 / chi2_mag)
        )
        self.cos_beta_precessing = sp.Piecewise(
            (self.cos_beta_nonzero, chi1_mag > 0), (sp.sympify(1), True)
        )
        self.cos_gamma_precessing = sp.Piecewise(
            (self.cos_gamma_nonzero, chi2_mag > 0), (sp.sympify(1), True)
        )
        self.sin_beta_precessing = sp.sqrt(sp.Max(sp.sympify(0), 1 - cos_beta**2))
        self.sin_gamma_precessing = sp.sqrt(sp.Max(sp.sympify(0), 1 - cos_gamma**2))
        eps = f2r(0.024)
        self.cos_betas_precessing = cos_beta * sp.cos(
            eps * sin_beta
        ) - sin_beta * sp.sin(eps * sin_beta)
        self.cos_gammas_precessing = cos_gamma * sp.cos(
            eps * sin_gamma
        ) - sin_gamma * sp.sin(eps * sin_gamma)

        spin_dot = chi1_x * chi2_x + chi1_y * chi2_y + chi1_z * chi2_z
        self.cos_alpha_nonzero = sp.Max(
            sp.sympify(-1),
            sp.Min(sp.sympify(1), spin_dot / (chi1_mag * chi2_mag)),
        )
        self.cos_alpha_precessing = sp.Piecewise(
            (
                self.cos_alpha_nonzero,
                sp.And(chi1_mag > 0, chi2_mag > 0),
            ),
            (sp.sympify(1), True),
        )

        self.ell_precessing = self.hbr2016_ell_m3j4(
            chi1_mag * cos_betas, chi2_mag * cos_gammas
        )
        q = self.m2 / self.m1
        q2 = q * q
        self.sqrt_arg_precessing = (
            chi1_mag**2
            + chi2_mag**2 * q2**2
            + 2 * chi1_mag * chi2_mag * q2 * cos_alpha
            + 2 * (chi1_mag * cos_betas + chi2_mag * q2 * cos_gammas) * ell * q
            + ell**2 * q2
        )
        self.a_f_nonprecessing_reference = self.a_f
        a_f_nonprecessing_symbol = sp.Symbol("a_f_nonprecessing", real=True)
        sign_nonprecessing = sp.sign(a_f_nonprecessing_symbol)
        self.sign_final_spin_precessing = (
            sign_nonprecessing + 1 - sp.Abs(sign_nonprecessing)
        )
        self.a_f_precessing = (
            sign_final_spin
            * sp.sqrt(sp.Max(sp.sympify(0), sqrt_arg))
            / ((1 + q) * (1 + q))
        )

    def final_mass_non_precessing_UIB2016(
        self,
    ) -> None:
        """
        Compute the final mass for the SEOBNRv5 aligned-spin model.
        The mass is calculated using the non-precessing UIB2016 fits with version "v2"
        as outlined in https://lscsoft.docs.ligo.org/lalsuite/lalinference/nrutils_8py_source.html
        """
        m1 = self.m1
        m2 = self.m2
        chi1 = self.chi1
        chi2 = self.chi2
        Shat = (m1 * m1 * chi1 + m2 * m2 * chi2) / (m1 * m1 + m2 * m2)
        nu = m1 * m2 / (m1 + m2) ** 2
        Shat2 = Shat * Shat
        Shat3 = Shat2 * Shat
        nu2 = nu * nu
        nu3 = nu2 * nu
        nu4 = nu3 * nu
        # 1 - 4 nu = delta^2 is never negative; clamp the rounding error that nu
        # = m1 m2 / (m1 + m2)^2 can have for mass ratios extremely close to 1.
        sqrt1m4nu = sp.sqrt(sp.Max(1 - 4 * nu, 0))
        Deltachi = chi1 - chi2
        Deltachi2 = Deltachi * Deltachi
        a2 = f2r(0.5609904135313374)
        a3 = -f2r(0.84667563764404)
        a4 = f2r(3.145145224278187)
        Erad_nu_0 = (
            a4 * nu4 + a3 * nu3 + a2 * nu2 + (1 - sp.Rational(2, 3) * sp.sqrt(2)) * nu
        )
        b1 = -f2r(0.2091189048177395)
        b2 = -f2r(0.19709136361080587)
        b3 = -f2r(0.1588185739358418)
        b5 = f2r(2.9852925538232014)
        f20 = f2r(4.271313308472851)
        f30 = f2r(31.08987570280556)
        f50 = f2r(1.5673498395263061)
        f10 = f2r(1.8083565298668276)
        f21 = 0
        d10 = -f2r(0.09803730445895877)
        d11 = -f2r(3.2283713377939134)
        d20 = f2r(0.01118530335431078)
        d30 = -f2r(0.01978238971523653)
        d31 = -f2r(4.91667749015812)
        f11 = f2r(15.738082204419655)
        f31 = -f2r(243.6299258830685)
        f51 = -f2r(0.5808669012986468)
        bfin1 = b1 * (f10 + f11 * nu + (16 - 16 * f10 - 4 * f11) * nu2)
        bfin2 = b2 * (f20 + f21 * nu + (16 - 16 * f20 - 4 * f21) * nu2)
        bfin3 = b3 * (f30 + f31 * nu + (16 - 16 * f30 - 4 * f31) * nu2)
        bfin5 = b5 * (f50 + f51 * nu + (16 - 16 * f50 - 4 * f51) * nu2)
        Erad_eq_Shat = (
            f2r(0.128) * bfin3 * Shat3
            + f2r(0.211) * bfin2 * Shat2
            + f2r(0.346) * bfin1 * Shat
            + 1
        ) / (1 - f2r(0.212) * bfin5 * Shat)
        Erad_nu_Shat = Erad_nu_0 * Erad_eq_Shat
        d10 = -f2r(0.09803730445895877)
        d11 = -f2r(3.2283713377939134)
        d20 = f2r(0.01118530335431078)
        d30 = -f2r(0.01978238971523653)
        d31 = -f2r(4.91667749015812)
        A_1 = d10 * sqrt1m4nu * nu2 * (d11 * nu + 1)
        A_2 = d20 * nu3
        A_3 = d30 * sqrt1m4nu * nu * (d31 * nu + 1)
        DeltaErad_nu_Shat_Deltachi = (
            A_1 * Deltachi + A_2 * Deltachi2 + A_3 * Deltachi * Shat
        )
        self.M_f = 1 - (Erad_nu_Shat + DeltaErad_nu_Shat_Deltachi)


if __name__ == "__main__":
    import doctest
    import os
    import sys

    import nrpy.validate_expressions.validate_expressions as ve

    results = doctest.testmod()
    if results.failed > 0:
        print(f"Doctest failed: {results.failed} of {results.attempted} test(s)")
        sys.exit(1)
    else:
        print(f"Doctest passed: All {results.attempted} test(s) passed")
    obj = SEOBNR_aligned_spin_constants()
    obj.final_spin_precessing_HBR2016()
    (
        stage_chi1_mag,
        stage_chi2_mag,
        stage_cos_beta,
        stage_cos_gamma,
        stage_sin_beta,
        stage_sin_gamma,
        stage_cos_betas,
        stage_cos_gammas,
        stage_cos_alpha,
        stage_ell,
        stage_sqrt_arg,
        stage_a_f_nonprecessing,
        stage_sign_final_spin,
    ) = sp.symbols(
        "chi1_mag chi2_mag cos_beta cos_gamma sin_beta sin_gamma "
        "cos_betas cos_gammas cos_alpha ell sqrt_arg "
        "a_f_nonprecessing sign_final_spin",
        real=True,
    )
    cos_beta_composed = obj.cos_beta_nonzero.subs(
        stage_chi1_mag, obj.chi1_mag_precessing
    )
    cos_gamma_composed = obj.cos_gamma_nonzero.subs(
        stage_chi2_mag, obj.chi2_mag_precessing
    )
    sin_beta_composed = obj.sin_beta_precessing.subs(stage_cos_beta, cos_beta_composed)
    sin_gamma_composed = obj.sin_gamma_precessing.subs(
        stage_cos_gamma, cos_gamma_composed
    )
    cos_betas_composed = obj.cos_betas_precessing.subs(
        {
            stage_cos_beta: cos_beta_composed,
            stage_sin_beta: sin_beta_composed,
        }
    )
    cos_gammas_composed = obj.cos_gammas_precessing.subs(
        {
            stage_cos_gamma: cos_gamma_composed,
            stage_sin_gamma: sin_gamma_composed,
        }
    )
    cos_alpha_composed = obj.cos_alpha_nonzero.subs(
        {
            stage_chi1_mag: obj.chi1_mag_precessing,
            stage_chi2_mag: obj.chi2_mag_precessing,
        }
    )
    ell_composed = obj.ell_precessing.subs(
        {
            stage_chi1_mag: obj.chi1_mag_precessing,
            stage_chi2_mag: obj.chi2_mag_precessing,
            stage_cos_betas: cos_betas_composed,
            stage_cos_gammas: cos_gammas_composed,
        }
    )
    sqrt_arg_composed = obj.sqrt_arg_precessing.subs(
        {
            stage_chi1_mag: obj.chi1_mag_precessing,
            stage_chi2_mag: obj.chi2_mag_precessing,
            stage_cos_alpha: cos_alpha_composed,
            stage_cos_betas: cos_betas_composed,
            stage_cos_gammas: cos_gammas_composed,
            stage_ell: ell_composed,
        }
    )
    sign_final_spin_composed = obj.sign_final_spin_precessing.subs(
        stage_a_f_nonprecessing, obj.a_f_nonprecessing_reference
    )
    a_f_precessing_composed_nonzero = obj.a_f_precessing.subs(
        {
            stage_sqrt_arg: sqrt_arg_composed,
            stage_sign_final_spin: sign_final_spin_composed,
        }
    )
    test_dict = obj.__dict__.copy()
    test_dict.update(
        {
            "a_f_precessing_composed_nonzero": a_f_precessing_composed_nonzero,
            "cos_alpha_zero_spin": obj.cos_alpha_precessing.subs(
                {stage_chi1_mag: 0, stage_chi2_mag: 0}
            ),
            "cos_beta_zero_spin": obj.cos_beta_precessing.subs(stage_chi1_mag, 0),
            "cos_gamma_zero_spin": obj.cos_gamma_precessing.subs(stage_chi2_mag, 0),
        }
    )
    for skipped_key in ["hNR", "omegaNR"]:
        if skipped_key in test_dict:
            del test_dict[skipped_key]
    test_dict.update(
        {
            "hNR_22": obj.hNR["(2 , 2)"],
            "hNR_33": obj.hNR["(3 , 3)"],
            "hNR_21": obj.hNR["(2 , 1)"],
            "hNR_44": obj.hNR["(4 , 4)"],
            "hNR_43": obj.hNR["(4 , 3)"],
            "hNR_55": obj.hNR["(5 , 5)"],
            "hNR_32": obj.hNR["(3 , 2)"],
            "omegaNR_22": obj.omegaNR["(2 , 2)"],
            "omegaNR_33": obj.omegaNR["(3 , 3)"],
            "omegaNR_21": obj.omegaNR["(2 , 1)"],
            "omegaNR_44": obj.omegaNR["(4 , 4)"],
            "omegaNR_43": obj.omegaNR["(4 , 3)"],
            "omegaNR_55": obj.omegaNR["(5 , 5)"],
            "omegaNR_32": obj.omegaNR["(3 , 2)"],
        }
    )
    nrpy_calibrated_obj = SEOBNR_aligned_spin_constants(nrpy_calibrated=True)
    test_dict.update(
        {
            "a6_nrpy_calibrated": nrpy_calibrated_obj.a6,
            "Delta_t_NS_nrpy_calibrated": nrpy_calibrated_obj.Delta_t_NS,
        }
    )

    results_dict = ve.process_dictionary_of_expressions(
        test_dict,
        fixed_mpfs_for_free_symbols=True,
    )
    ve.compare_or_generate_trusted_results(
        os.path.abspath(__file__),
        os.getcwd(),
        # File basename. If this is set to "trusted_module_test1", then
        #   trusted results_dict will be stored in tests/trusted_module_test1.py
        f"{os.path.splitext(os.path.basename(__file__))[0]}",
        results_dict,
    )
