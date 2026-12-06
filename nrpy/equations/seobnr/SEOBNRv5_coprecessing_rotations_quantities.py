"""
Construct the J frame, complete inertial modes, and observer harmonics for SEOBNRv5.

R_AB maps B components to A components. The J basis has columns B=R_IJ,
the supplied coprecessing rotation is Q=R_JP, and R_IP=BQ. Scalar-first
Hamilton quaternions act actively as q v q*. Their Wigner representation is
D_mk(Rz(alpha) Ry(beta) Rz(gamma)) = exp(-i*m*alpha) d_mk(beta) exp(-i*k*gamma).
Thus hI=D(BQ)hP, and h_plus-i*h_cross=sum(hI_lm * {}_-2 Y_lm(iota,varphi_0)).
The observer polarization basis is (e_theta,e_phi) at the supplied angles,
including its azimuth-dependent limiting basis at either pole.

The symmetric coprecessing approximation uses hP_l,-m=(-1)^l conjugate(hP_lm)
for m>0; an explicitly supplied m=0 is used once without a reality restriction.
This relation is not imposed on the completed inertial modes. These frame
and mode conventions implement the basis definitions and rotation equations in
Sec. III of https://arxiv.org/abs/2303.18046v2.

Authors: Suchindram Dasgupta
         sd00113 at mix dot wvu dot edu
         Zachariah B. Etienne
         zachetie at gmail *dot com
"""

from functools import lru_cache
from typing import Dict, List, Optional, Tuple, cast

import sympy as sp

from nrpy.equations.rotation.SO3_rotations import SO3Expressions


class SEOBNRv5_Coprecessing_Rotations:
    """Construct symbolic J-frame and quaternion mode rotations without Euler poles."""

    _WIGNER_BETA = sp.Symbol("_wigner_beta", real=True)
    _J_SEED_SWITCH = sp.Rational(9, 10)

    @staticmethod
    def j_frame(J: List[sp.Expr]) -> List[List[sp.Expr]]:
        """
        Build B=R_IJ with orthonormal right-handed basis columns for nonzero J.

        Set e3=J/|J|. Project e_x into its normal plane when |e3_x|<0.9;
        otherwise project e_y. Normalize this projection to obtain e1, then
        set e2=e3 cross e1. The seed choice fixes the axial gauge and deliberately
        changes that gauge at the chart boundary. J=0 has no defined J frame.

        :param J: Finite nonzero angular momentum in the inertial basis.
        :return: Matrix whose columns are e1, e2, e3 in the inertial basis.

        Doctests:
        >>> import nrpy.validate_expressions.validate_expressions as ve
        >>> rotations = SEOBNRv5_Coprecessing_Rotations
        >>> x = sp.Rational(999945, 1000000)
        >>> directions = [(0, 0, 1), (0, 0, -1), (1, 0, 0), (-1, 0, 0),
        ...               (3, 4, 5), (x, sp.sqrt(1-x*x), 0),
        ...               (sp.Rational(9, 10), 0, sp.sqrt(19)/10)]
        >>> for direction in directions:
        ...     J = list(map(sp.sympify, direction))
        ...     B = sp.Matrix(rotations.j_frame(J))
        ...     n = sp.Matrix(J) / sp.sqrt(sum(v*v for v in J))
        ...     seed = sp.Matrix([1, 0, 0] if abs(n[0]) < sp.Rational(9, 10) else [0, 1, 0])
        ...     projected = seed - n * (n.dot(seed))
        ...     assert all(ve.check_zero(value, fixed_mpfs_for_free_symbols=True)
        ...                for value in B.T * B - sp.eye(3))
        ...     ve.assert_equal(B.det(), 1, suppress_message=True)
        ...     assert all(ve.check_zero(value, fixed_mpfs_for_free_symbols=True)
        ...                for value in B[:, 2] - n)
        ...     assert all(ve.check_zero(value, fixed_mpfs_for_free_symbols=True)
        ...                for value in B[:, 0] - projected/projected.norm())
        >>> B = rotations.j_frame(list(map(sp.sympify, (3, 0, 4))))
        >>> expected = sp.Matrix([[4, 0, 3], [0, 5, 0], [-3, 0, 4]]) / 5
        >>> ve.assert_equal({"basis": B}, {"basis": expected.tolist()}, suppress_message=True)
        """
        e3, _ = SO3Expressions.normalize_axis(J)
        use_x = sp.Abs(e3[0]) < SEOBNRv5_Coprecessing_Rotations._J_SEED_SWITCH
        seed = [
            sp.Piecewise((sp.S.One, use_x), (sp.S.Zero, True)),
            sp.Piecewise((sp.S.Zero, use_x), (sp.S.One, True)),
            sp.S.Zero,
        ]
        parallel = SO3Expressions.dot_product3(seed, e3)
        projection = [seed[i] - parallel * e3[i] for i in range(3)]
        e1, _ = SO3Expressions.normalize_axis(projection)
        e2 = SO3Expressions.cross_product3(e3, e1)
        return SO3Expressions.build_rotation_matrix_from_hats(e1, e2, e3)

    @staticmethod
    def j_frame_quaternion(B: List[List[sp.Expr]]) -> List[sp.Expr]:
        """
        Express the declared J basis as a scalar-first Hamilton quaternion.

        This uses the gauge fixed by j_frame, not an arbitrary rotation matrix.
        The x-seed basis is Rx(a) Ry(b), with a=atan2(-n_y,n_z) and
        b=atan2(n_x,sqrt(1-n_x^2)). The y-seed basis is
        Ry(a) Rx(b) Rz(pi/2), with a=atan2(n_x,n_z) and
        b=atan2(-n_y,sqrt(1-n_y^2)). In each selected chart the square root
        is bounded away from zero. Neither factorization uses ZYZ Euler angles.

        :param B: Basis columns returned by j_frame.
        :return: Unit quaternion q_IJ representing B, up to its irrelevant sign.

        Doctests:
        >>> import nrpy.validate_expressions.validate_expressions as ve
        >>> rotations = SEOBNRv5_Coprecessing_Rotations
        >>> for direction in [(0, 0, 1), (0, 0, -1), (1, 0, 0), (-1, 0, 0),
        ...                   (3, 4, 5), (10, 1, -2), (-10, 1, 2)]:
        ...     B = rotations.j_frame(list(map(sp.sympify, direction)))
        ...     q = sp.Quaternion(*rotations.j_frame_quaternion(B))
        ...     ve.assert_equal(q.norm(), 1, suppress_message=True)
        ...     assert all(ve.check_zero(value, fixed_mpfs_for_free_symbols=True)
        ...                for value in q.to_rotation_matrix() - sp.Matrix(B))
        """
        ax = sp.atan2(B[2][1], B[1][1])
        bx = sp.atan2(B[0][2], B[0][0])
        qx = sp.Quaternion(sp.cos(ax / 2), sp.sin(ax / 2), 0, 0) * sp.Quaternion(
            sp.cos(bx / 2), 0, sp.sin(bx / 2), 0
        )
        ay = sp.atan2(B[2][1], -B[0][1])
        by = sp.atan2(-B[1][2], B[1][0])
        qy = (
            sp.Quaternion(sp.cos(ay / 2), 0, sp.sin(ay / 2), 0)
            * sp.Quaternion(sp.cos(by / 2), sp.sin(by / 2), 0, 0)
            * sp.Quaternion(sp.sqrt(2) / 2, 0, 0, sp.sqrt(2) / 2)
        )
        use_x = sp.Abs(B[0][2]) < SEOBNRv5_Coprecessing_Rotations._J_SEED_SWITCH
        return [sp.Piecewise((qx.args[i], use_x), (qy.args[i], True)) for i in range(4)]

    @staticmethod
    def _wigner_sum(
        l: int,
        m1: int,
        m2: int,
        a: sp.Expr,
        a_conj: sp.Expr,
        b: sp.Expr,
        b_conj: sp.Expr,
    ) -> sp.Expr:
        """
        Evaluate the common factorial sum for small-d and quaternion Wigner D.

        :param l: Nonnegative degree.
        :param m1: Row magnetic index.
        :param m2: Column magnetic index.
        :param a: First Cayley-Klein component.
        :param a_conj: Conjugate of a.
        :param b: Second Cayley-Klein component, with the small-d sine sign positive.
        :param b_conj: Conjugate of b.
        :return: Wigner matrix element.
        :raises ValueError: If the magnetic indices or degree are invalid.
        """
        if l < 0 or abs(m1) > l or abs(m2) > l:
            raise ValueError("Wigner indices require l >= 0 and |m1|, |m2| <= l.")
        value = sp.sympify(0)
        numerator = sp.sqrt(
            sp.factorial(l + m1)
            * sp.factorial(l - m1)
            * sp.factorial(l + m2)
            * sp.factorial(l - m2)
        )
        for k in range(max(0, m2 - m1), min(l - m1, l + m2) + 1):
            denominator = (
                sp.factorial(l - m1 - k)
                * sp.factorial(l + m2 - k)
                * sp.factorial(k)
                * sp.factorial(k + m1 - m2)
            )
            value += (
                sp.S.NegativeOne ** (k + m1 - m2)
                * numerator
                / denominator
                * a ** (l + m2 - k)
                * a_conj ** (l - m1 - k)
                * b ** (k + m1 - m2)
                * b_conj**k
            )
        return value

    @staticmethod
    @lru_cache(maxsize=None)
    def wigner_d_small_template(l: int, m1: int, m2: int) -> sp.Expr:
        """
        Cache d^l_m1,m2(beta) using the same factorial sum as quaternion Wigner D.

        :param l: Degree index.
        :param m1: Row magnetic index.
        :param m2: Column magnetic index.
        :return: Small-d expression in _WIGNER_BETA.
        """
        c = sp.cos(SEOBNRv5_Coprecessing_Rotations._WIGNER_BETA / 2)
        s = sp.sin(SEOBNRv5_Coprecessing_Rotations._WIGNER_BETA / 2)
        return SEOBNRv5_Coprecessing_Rotations._wigner_sum(l, m1, m2, c, c, s, s)

    @classmethod
    def wigner_d_small(cls, l: int, m1: int, m2: int, beta: sp.Expr) -> sp.Expr:
        """
        Evaluate the Wigner small-d matrix of a positive active y rotation.

        :param l: Degree index.
        :param m1: Row magnetic index.
        :param m2: Column magnetic index.
        :param beta: Rotation angle.
        :return: d^l_m1,m2(beta).
        """
        return cls.wigner_d_small_template(l, m1, m2).xreplace({cls._WIGNER_BETA: beta})

    @classmethod
    def wigner_D_quaternion(cls, l: int, m1: int, m2: int, q: List[sp.Expr]) -> sp.Expr:
        """
        Evaluate Wigner D as a homogeneous polynomial of degree 2*l in a unit q.

        For q=(w,x,y,z), set a=w-i*z and b=y+i*x. In the ZYZ chart,
        a=cos(beta/2) exp(-i*(alpha+gamma)/2) and
        b=sin(beta/2) exp(-i*(alpha-gamma)/2). Each factorial-sum term
        therefore has phase exp(-i*m1*alpha-i*m2*gamma). All powers are
        nonnegative; zero a or b (the Euler poles) needs no special branch.

        :param l: Degree index.
        :param m1: Row magnetic index.
        :param m2: Column magnetic index.
        :param q: Unit scalar-first Hamilton quaternion for the active rotation.
        :return: D^l_m1,m2(q), identical for q and -q at integer l.

        Doctests:
        >>> import nrpy.validate_expressions.validate_expressions as ve
        >>> rotations = SEOBNRv5_Coprecessing_Rotations
        >>> q = [sp.Rational(v, 5) for v in (1, 2, 2, 4)]
        >>> for ell in (1, 2, 3):
        ...     indices = range(-ell, ell+1)
        ...     D = sp.Matrix([[rotations.wigner_D_quaternion(ell, m, k, q)
        ...                     for k in indices] for m in indices])
        ...     inverse = sp.Matrix([[rotations.wigner_D_quaternion(ell, m, k, [q[0]] + [-v for v in q[1:]])
        ...                           for k in indices] for m in indices])
        ...     assert all(ve.check_zero(value, fixed_mpfs_for_free_symbols=True)
        ...                for value in D.H * D - sp.eye(2*ell+1))
        ...     assert all(ve.check_zero(value, fixed_mpfs_for_free_symbols=True)
        ...                for value in inverse - D.H)
        ...     assert all(ve.check_zero(rotations.wigner_D_quaternion(ell, m, k, [-v for v in q])
        ...                - D[m+ell, k+ell], fixed_mpfs_for_free_symbols=True)
        ...                for m in indices for k in indices)
        >>> for beta in (sp.S.Zero, sp.pi/3, sp.pi):
        ...     qy = [sp.cos(beta/2), sp.S.Zero, sp.sin(beta/2), sp.S.Zero]
        ...     for ell in (2, 3):
        ...         for m in range(-ell, ell+1):
        ...             for k in range(-ell, ell+1):
        ...                 assert ve.check_zero(rotations.wigner_D_quaternion(ell, m, k, qy)
        ...                     - rotations.wigner_d_small(ell, m, k, beta), fixed_mpfs_for_free_symbols=True)
        >>> for ell in range(2, 6):
        ...     for m in range(-ell, ell+1):
        ...         for k in range(-ell, ell+1):
        ...             ve.assert_equal(rotations.wigner_D_quaternion(ell, m, k, list(map(sp.sympify, (1,0,0,0)))),
        ...                             int(m == k), suppress_message=True)
        ...             ve.assert_equal(rotations.wigner_D_quaternion(ell, m, k, list(map(sp.sympify, (0,0,1,0)))),
        ...                             (-1)**(ell-m) if m == -k else 0, suppress_message=True)
        >>> w, x, y, z = sp.symbols("w x y z", real=True)
        >>> assert ve.check_zero(rotations.wigner_D_quaternion(2, 2, 2, [w,x,y,z])
        ...     - (w-sp.I*z)**4, fixed_mpfs_for_free_symbols=True)
        >>> assert ve.check_zero(rotations.wigner_D_quaternion(2, 2, 1, [w,x,y,z])
        ...     + 2*(w-sp.I*z)**3*(y+sp.I*x), fixed_mpfs_for_free_symbols=True)
        >>> alpha = sp.symbols("alpha", real=True)
        >>> qz = [sp.cos(alpha/2), sp.S.Zero, sp.S.Zero, sp.sin(alpha/2)]
        >>> assert all(ve.check_zero(rotations.wigner_D_quaternion(2, m, k, qz)
        ...     - (sp.exp(-sp.I*m*alpha) if m == k else 0), fixed_mpfs_for_free_symbols=True)
        ...     for m in range(-2, 3) for k in range(-2, 3))
        """
        w, x, y, z = q
        return cls._wigner_sum(
            l, m1, m2, w - sp.I * z, w + sp.I * z, y + sp.I * x, y - sp.I * x
        )

    @classmethod
    def observer_harmonic(cls, l: int, m: int, theta: sp.Expr, phi: sp.Expr) -> sp.Expr:
        """
        Evaluate the pole-safe Wigner form of the spin-weight -2 harmonic.

        This is sqrt((2*l+1)/(4*pi)) d^l_m,2(theta) exp(i*m*phi), equivalent
        to the Goldberg definition in spin_weighted_spherical_harmonics.Y.

        :param l: Harmonic degree, at least two.
        :param m: Signed magnetic index.
        :param theta: Observer inclination.
        :param phi: Observer azimuth fixing the polarization basis also at poles.
        :return: Spin-weight -2 spherical harmonic.

        Doctests:
        >>> import nrpy.validate_expressions.validate_expressions as ve
        >>> rotations = SEOBNRv5_Coprecessing_Rotations
        >>> for ell in range(2, 6):
        ...     for m in range(-ell, ell+1):
        ...         norm = sp.sqrt((2*ell+1)/(4*sp.pi))
        ...         assert ve.check_zero(rotations.observer_harmonic(ell, m, sp.S.Zero, sp.pi/7)
        ...             - (norm*sp.exp(2*sp.I*sp.pi/7) if m == 2 else 0), fixed_mpfs_for_free_symbols=True)
        ...         assert ve.check_zero(rotations.observer_harmonic(ell, m, sp.pi, sp.pi/7)
        ...             - ((-1)**ell*norm*sp.exp(-2*sp.I*sp.pi/7) if m == -2 else 0), fixed_mpfs_for_free_symbols=True)
        """
        return cast(
            sp.Expr,
            sp.sqrt(sp.Rational(2 * l + 1, 4) / sp.pi)
            * cls.wigner_d_small(l, m, 2, theta)
            * (sp.cos(m * phi) + sp.I * sp.sin(m * phi)),
        )

    def __init__(self, modes: Optional[List[Tuple[int, int]]] = None) -> None:
        """
        Construct staged expressions for hI=D(q_IJ*q_JP)hP and observer harmonics.

        ``modes`` preserves the supplied nonnegative input order. Negative input
        partners are implicit; missing modes are zero. An explicitly selected
        m=0 coefficient is used once, without conjugation or restriction to real
        values. It is omitted by default (no memory is supplied). ``inertial_modes``
        contains all m=-l..l for each selected l, sorted first by l then by m.

        ``B`` depends on J_f. ``quat_IJ`` depends on the resulting B[i][j].
        ``quat_IP`` multiplies qB by qQ; ``hI`` then depends on its qI components
        and the selected complex hP coefficients. These intermediate symbols
        allow generated C to evaluate the fixed J basis only once per history.
        ``harmonics`` depends only on iota and varphi_0, and multiplies the
        completed hI coefficients without reconstructing any inertial symmetry.

        :param modes: Selected nonnegative coprecessing modes, or the default seven.
        :raises ValueError: If modes is empty, duplicated, or outside l>=2, 0<=m<=l.

        The P1 check uses independent explicit 21/22/33 harmonic pairs with
        nonzero azimuth and both real and imaginary amplitudes.

        Doctests:
        >>> import nrpy.validate_expressions.validate_expressions as ve
        >>> theta, phi = sp.pi / 3, sp.pi / 4
        >>> c, s = sp.cos(theta), sp.sin(theta)
        >>> harmonic_pairs = (
        ...     (2, 1,
        ...      sp.sqrt(5 / (16 * sp.pi)) * s * (1 + c) * sp.exp(sp.I * phi),
        ...      sp.sqrt(5 / (16 * sp.pi)) * s * (1 - c) * sp.exp(-sp.I * phi)),
        ...     (2, 2,
        ...      sp.sqrt(5 / (64 * sp.pi)) * (1 + c)**2 * sp.exp(2 * sp.I * phi),
        ...      sp.sqrt(5 / (64 * sp.pi)) * (1 - c)**2 * sp.exp(-2 * sp.I * phi)),
        ...     (3, 3,
        ...      -sp.sqrt(21 / (128 * sp.pi)) * s * (1 + c)**2 * sp.exp(3 * sp.I * phi),
        ...      sp.sqrt(21 / (128 * sp.pi)) * s * (1 - c)**2 * sp.exp(-3 * sp.I * phi)),
        ... )
        >>> q_symbols = sp.symbols("qI_w qI_x qI_y qI_z", real=True)
        >>> observer = dict(zip(sp.symbols("iota varphi_0", real=True), (theta, phi)))
        >>> for ell, m, y_positive, y_negative in harmonic_pairs:
        ...     rotations = SEOBNRv5_Coprecessing_Rotations(modes=[(ell, m)])
        ...     state = dict(zip(q_symbols, (1, 0, 0, 0)))
        ...     hR, hIm = sp.symbols(f"hP_l{ell}m{m}_Re hP_l{ell}m{m}_Im", real=True)
        ...     strain = sum(rotations.hI[mode].subs(state) * rotations.harmonics[mode].subs(observer)
        ...                  for mode in rotations.inertial_modes)
        ...     for amplitude in (sp.S.One, sp.I):
        ...         computed = strain.subs({hR: sp.re(amplitude), hIm: sp.im(amplitude)})
        ...         expected = amplitude*y_positive + (-1)**ell*sp.conjugate(amplitude)*y_negative
        ...         assert ve.check_zero(computed - expected, fixed_mpfs_for_free_symbols=True)

        The physical BQ=I example and a noncommuting composition check the
        multiplication side as well as the complete signed output ordering.

        >>> rotations = SEOBNRv5_Coprecessing_Rotations([(2, 2)])
        >>> rotations.inertial_modes
        [(2, -2), (2, -1), (2, 0), (2, 1), (2, 2)]
        >>> B = rotations.j_frame(list(map(sp.sympify, (3, 0, 4))))
        >>> qB = sp.Quaternion(*rotations.j_frame_quaternion(B))
        >>> qQ = sp.Quaternion(3/sp.sqrt(10), 0, -1/sp.sqrt(10), 0)
        >>> replacements = dict(zip(sp.symbols("qB_w qB_x qB_y qB_z qQ_w qQ_x qQ_y qQ_z", real=True), qB.args + qQ.args))
        >>> cancelled = sp.Quaternion(*[v.subs(replacements) for v in rotations.quat_IP])
        >>> assert all(ve.check_zero(value, fixed_mpfs_for_free_symbols=True)
        ...            for value in cancelled.to_rotation_matrix() - sp.eye(3))
        >>> qB = sp.Quaternion(3/sp.sqrt(10), 0, 0, 1/sp.sqrt(10))
        >>> qQ = sp.Quaternion(2/sp.sqrt(5), 0, 1/sp.sqrt(5), 0)
        >>> replacements = dict(zip(sp.symbols("qB_w qB_x qB_y qB_z qQ_w qQ_x qQ_y qQ_z", real=True), qB.args + qQ.args))
        >>> product = sp.Quaternion(*[v.subs(replacements) for v in rotations.quat_IP])
        >>> assert all(ve.check_zero(value, fixed_mpfs_for_free_symbols=True)
        ...            for value in product.to_rotation_matrix() - qB.to_rotation_matrix()*qQ.to_rotation_matrix())
        >>> assert any(not ve.check_zero(value, fixed_mpfs_for_free_symbols=True)
        ...            for value in product.to_rotation_matrix() - (qQ*qB).to_rotation_matrix())
        >>> D = lambda q: sp.Matrix([[rotations.wigner_D_quaternion(2, m, k, list(q.args)) for k in range(-2, 3)] for m in range(-2, 3)])
        >>> assert all(ve.check_zero(value, fixed_mpfs_for_free_symbols=True)
        ...            for value in D(product) - D(qB)*D(qQ))

        A selected m=0 coefficient is included once, including its imaginary part.
        Input ordering does not change the sorted full inertial output ordering.

        >>> rotations = SEOBNRv5_Coprecessing_Rotations([(3, 3), (2, 0)])
        >>> rotations.inertial_modes == [(2,m) for m in range(-2,3)] + [(3,m) for m in range(-3,4)]
        True
        >>> state = dict(zip(q_symbols, (1, 0, 0, 0)))
        >>> hR, hIm = sp.symbols("hP_l2m0_Re hP_l2m0_Im", real=True)
        >>> ve.assert_equal(rotations.hI[(2, 0)].subs(state), hR + sp.I*hIm, suppress_message=True)
        >>> assert all(ve.check_zero(rotations.hI[(2, m)].subs(state), fixed_mpfs_for_free_symbols=True)
        ...            for m in (-2, -1, 1, 2))
        """
        if modes is None:
            modes = [(2, 2), (2, 1), (3, 3), (3, 2), (4, 4), (4, 3), (5, 5)]
        if not modes or len(set(modes)) != len(modes):
            raise ValueError(
                "Select at least one coprecessing mode, without duplicates."
            )
        if any(l < 2 or m < 0 or m > l for l, m in modes):
            raise ValueError("Coprecessing input modes require l >= 2 and 0 <= m <= l.")
        self.modes = list(modes)
        self.inertial_modes = [
            (l, m) for l in sorted({l for l, _ in modes}) for m in range(-l, l + 1)
        ]

        # Step 1: Evaluate B once; use its columns to construct q_IJ in the same gauge.
        self.B = self.j_frame(list(sp.symbols("J_f_x J_f_y J_f_z", real=True)))
        B: List[List[sp.Expr]] = [
            [sp.Symbol(f"B[{i}][{j}]", real=True) for j in range(3)] for i in range(3)
        ]
        self.quat_IJ = self.j_frame_quaternion(B)

        # Step 2: Hamilton multiplication gives q_IP=q_IJ*q_JP, hence R_IP=BQ.
        qB = sp.Quaternion(*sp.symbols("qB_w qB_x qB_y qB_z", real=True))
        qQ = sp.Quaternion(*sp.symbols("qQ_w qQ_x qQ_y qQ_z", real=True))
        self.quat_IP = list((qB * qQ).args)
        qI = list(sp.symbols("qI_w qI_x qI_y qI_z", real=True))

        # Step 3: Complete every signed inertial degree from sparse coprecessing inputs.
        self.hI: Dict[Tuple[int, int], sp.Expr] = {}
        for l, m in self.inertial_modes:
            value = sp.sympify(0)
            for l_input, k in self.modes:
                if l_input != l:
                    continue
                hR, hIm = sp.symbols(f"hP_l{l}m{k}_Re hP_l{l}m{k}_Im", real=True)
                value += self.wigner_D_quaternion(l, m, k, qI) * (hR + sp.I * hIm)
                if k != 0:
                    value += (
                        self.wigner_D_quaternion(l, m, -k, qI)
                        * (-1) ** l
                        * (hR - sp.I * hIm)
                    )
            self.hI[(l, m)] = value

        # Step 4: Observer weights act on these completed modes, independently of J/Q.
        iota, phi = sp.symbols("iota varphi_0", real=True)
        self.harmonics = {
            (l, m): self.observer_harmonic(l, m, iota, phi)
            for l, m in self.inertial_modes
        }


if __name__ == "__main__":
    import doctest
    import sys

    results = doctest.testmod()
    if results.failed > 0:
        print(f"Doctest failed: {results.failed} of {results.attempted} test(s)")
        sys.exit(1)
    else:
        print(f"Doctest passed: All {results.attempted} test(s) passed")

    import os

    import nrpy.validate_expressions.validate_expressions as ve

    rotations_class = SEOBNRv5_Coprecessing_Rotations()
    expressions: Dict[str, ve.ExpressionValue] = {
        "quat_IP": rotations_class.quat_IP,
        "hI": [rotations_class.hI[mode] for mode in rotations_class.inertial_modes],
        "harmonics": [
            rotations_class.harmonics[mode] for mode in rotations_class.inertial_modes
        ],
    }
    # Resolve both physical seed choices before trusted evaluation: its CSE evaluator
    # does not support Boolean temporaries from symbolic Piecewise conditions.
    for seed_name, direction in (("x_seed", (3, 4, 5)), ("y_seed", (10, 1, -2))):
        B_sample = rotations_class.j_frame(list(map(sp.sympify, direction)))
        expressions[f"B_{seed_name}"] = B_sample
        expressions[f"quat_IJ_{seed_name}"] = rotations_class.j_frame_quaternion(
            B_sample
        )
    results_dict = ve.process_dictionary_of_expressions(
        expressions, fixed_mpfs_for_free_symbols=True
    )
    ve.compare_or_generate_trusted_results(
        os.path.abspath(__file__),
        os.getcwd(),
        os.path.splitext(os.path.basename(__file__))[0],
        results_dict,
    )
