# nrpy/infrastructures/BHaH/simple_loop.py
"""
Simple loop generation for use within the BHaH infrastructure.

Authors: Zachariah B. Etienne
         zachetie **at** gmail **dot* com
         Ken Sible
         ksible *at* outlook *dot* com
         Samuel D. Tootle
         sdtootle **at** gmail **dot* com
"""

from typing import List, Tuple, Union

import nrpy.helpers.loop as lp
import nrpy.params as par

implemented_loop_regions = [
    "",
    "all points",
    "interior",
    "interior plus one upper",
    "interior plus stencil halo in i1",
    "interior plus stencil halo in i2",
    "interior plus stencil halo in i1 i2",
]


def implemented_loop_regions_err(loop_region: str) -> str:
    """
    Generate the string that is printed when a loop_region is not defined.

    :param loop_region: string denoting the intended loop region
    :return: The error message describing the loop_region was not found.
    """
    regions = [f'"{region}"' for region in implemented_loop_regions]
    regions[-1] = f" or {regions[-1]}"
    tmp_str = ",".join(regions)
    return f"loop_region = {loop_region} unsupported. Choose {tmp_str}."


def get_loop_region_ranges(
    loop_region: str, min_idx_prefix: Union[str, None] = None
) -> Tuple[List[str], List[str]]:
    """
    Return Loop region index ranges using a data-driven approach for clarity.

    :param loop_region: Loop region.
    :param min_idx_prefix: String that specifies the starting value prefix (GPU specific).
    :return: A tuple of two lists: loop minimums and loop maximums.
    """
    # Define base components for ranges
    if min_idx_prefix:
        all_points_min = [f"{min_idx_prefix}{i}" for i in reversed(range(3))]
        interior_min = [f"{min_idx_prefix}{i}+NGHOSTS" for i in reversed(range(3))]
    else:
        all_points_min = ["0", "0", "0"]
        interior_min = ["NGHOSTS", "NGHOSTS", "NGHOSTS"]

    all_points_max = [f"Nxx_plus_2NGHOSTS{i}" for i in reversed(range(3))]
    interior_max = [f"{m} - NGHOSTS" for m in all_points_max]
    interior_plus_one_max = [f"{m} + 1" for m in interior_max]

    # The stencil halo is the interior grown by one centered-stencil radius, fd_order/2, so
    # that a gridfunction evaluated over this region can be differentiated once more at every
    # interior point. The radius is taken from fd_order rather than from NGHOSTS, because
    # NGHOSTS carries an extra point only when upwinding is enabled, and the halo must be
    # exactly the stencil radius under either convention. Growing a direction is legal only
    # where its defining expression takes no derivative along it, so the halo regions grow only
    # the transverse directions named after "in".
    # Configuration dictionary maps loop_region to its min/max ranges
    region_map = {
        "all points": (all_points_min, all_points_max),
        "interior": (interior_min, interior_max),
        "interior plus one upper": (interior_min, interior_plus_one_max),
    }

    # Only the halo regions need the finite-difference order, so it is read only for them:
    # ordinary regions must not require finite_difference to have been imported.
    if loop_region.startswith("interior plus stencil halo"):
        stencil_radius = par.parval_from_str("finite_difference::fd_order") // 2
        halo_min = [
            (
                f"{min_idx_prefix}{i}+NGHOSTS-{stencil_radius}"
                if min_idx_prefix
                else f"NGHOSTS - {stencil_radius}"
            )
            for i in reversed(range(3))
        ]
        halo_max = [f"{m} - NGHOSTS + {stencil_radius}" for m in all_points_max]
        # The directions named after "in" are grown; i0 is never grown, which keeps SIMD rows whole.
        grown = loop_region.split(" in ")[1].split()
        region_map[loop_region] = (
            [
                halo_min[k] if f"i{2 - k}" in grown else interior_min[k]
                for k in range(3)
            ],
            [
                halo_max[k] if f"i{2 - k}" in grown else interior_max[k]
                for k in range(3)
            ],
        )

    # Default to empty ranges if loop_region is not found (e.g., "").
    return region_map.get(loop_region, (["", "", ""], ["", "", ""]))


def _simple_loop_pragma(
    enable_OpenMP: bool,
    OMP_custom_pragma: str,
    OMP_collapse: int,
    parallelization: str,
) -> str:
    """
    Generate the OpenMP pragma string.

    :param enable_OpenMP: Flag to enable OpenMP parallelization.
    :param OMP_custom_pragma: A custom OpenMP pragma string to use instead of the default.
    :param OMP_collapse: The number of loops to collapse in the pragma.
    :param parallelization: The parallelization strategy (e.g., "openmp", "cuda").
    :return: The generated OpenMP pragma string, or an empty string if not applicable.
    """
    if OMP_custom_pragma:
        return OMP_custom_pragma
    if enable_OpenMP and parallelization in ("openmp", "hybrid"):
        pragma = "#pragma omp parallel for"
        if OMP_collapse > 1:
            pragma += f" collapse({OMP_collapse})"
        return pragma
    return ""


def simple_loop(
    loop_body: str,
    enable_intrinsics: bool = False,
    loop_region: str = "",
    read_xxs: bool = False,
    CoordSystem: str = "Cartesian",
    enable_rfm_precompute: bool = False,
    enable_OpenMP: bool = True,
    OMP_custom_pragma: str = "",
    OMP_collapse: int = 1,
    loop_bounds: Union[Tuple[List[str], List[str]], None] = None,
) -> str:
    """
    Generate a simple loop in C (for use inside of a function).

    :param loop_body: Loop body
    :param enable_intrinsics: Enable SIMD support
    :param loop_region: Loop over "all points" or "interior" of a numerical grid.
    :param read_xxs: Read the xx[3][:] 1D coordinate arrays if interior dependency exists
    :param CoordSystem: Coordinate system, e.g., "Cartesian"
    :param enable_rfm_precompute: Enable pre-computation of reference metric
    :param enable_OpenMP: Enable loop parallelization using OpenMP
    :param OMP_custom_pragma: Enable loop parallelization using OpenMP with custom pragma
    :param OMP_collapse: Specifies the number of nested loops to collapse
    :param loop_bounds: Optional CPU loop minimums and exclusive maximums, in i2/i1/i0 order.
    :return: The complete loop code as a string.
    :raises ValueError: If the loop region or bounds are unsupported, or if both coordinate read modes are enabled.

    Doctests:
    >>> from nrpy.helpers.generic import clang_format
    >>> bounded = simple_loop("work();", loop_region="interior", enable_OpenMP=False,
    ...     enable_intrinsics=True,
    ...     loop_bounds=(["lo2", "lo1", "NGHOSTS"], ["hi2", "hi1", "Nxx_plus_2NGHOSTS0 - NGHOSTS"]))
    >>> all(part in bounded.replace(" ", "") for part in ("i2=lo2", "i2<hi2", "i1=lo1", "i1<hi1", "i0+=SIMD_WIDTH"))
    True
    >>> "#pragma omp" in bounded
    False

    The halo regions grow the interior by exactly one centered-stencil radius, fd_order/2,
    in the directions transverse to the derivative being stored, and never along the axis
    its defining expression differentiates. The radius follows fd_order, not NGHOSTS, which carries an
    extra point only when upwinding is enabled:
    >>> import nrpy.finite_difference  # registers finite_difference::fd_order
    >>> par.set_parval_from_str("fd_order", 8)
    >>> halo = simple_loop("work();", loop_region="interior plus stencil halo in i1 i2",
    ...     enable_OpenMP=False)
    >>> [line.strip() for line in halo.splitlines() if line.strip().startswith("for")]
    ['for (int i2 = NGHOSTS - 4; i2 < Nxx_plus_2NGHOSTS2 - NGHOSTS + 4; i2++) {', 'for (int i1 = NGHOSTS - 4; i1 < Nxx_plus_2NGHOSTS1 - NGHOSTS + 4; i1++) {', 'for (int i0 = NGHOSTS; i0 < Nxx_plus_2NGHOSTS0 - NGHOSTS; i0++) {']
    >>> halo_i2 = simple_loop("work();", loop_region="interior plus stencil halo in i2",
    ...     enable_OpenMP=False)
    >>> [line.strip() for line in halo_i2.splitlines() if line.strip().startswith("for")]
    ['for (int i2 = NGHOSTS - 4; i2 < Nxx_plus_2NGHOSTS2 - NGHOSTS + 4; i2++) {', 'for (int i1 = NGHOSTS; i1 < Nxx_plus_2NGHOSTS1 - NGHOSTS; i1++) {', 'for (int i0 = NGHOSTS; i0 < Nxx_plus_2NGHOSTS0 - NGHOSTS; i0++) {']
    >>> halo_i1 = simple_loop("work();", loop_region="interior plus stencil halo in i1",
    ...     enable_OpenMP=False)
    >>> [line.strip() for line in halo_i1.splitlines() if line.strip().startswith("for")]
    ['for (int i2 = NGHOSTS; i2 < Nxx_plus_2NGHOSTS2 - NGHOSTS; i2++) {', 'for (int i1 = NGHOSTS - 4; i1 < Nxx_plus_2NGHOSTS1 - NGHOSTS + 4; i1++) {', 'for (int i0 = NGHOSTS; i0 < Nxx_plus_2NGHOSTS0 - NGHOSTS; i0++) {']
    >>> par.set_parval_from_str("fd_order", 4)
    >>> "NGHOSTS - 2" in simple_loop("work();",
    ...     loop_region="interior plus stencil halo in i1 i2", enable_OpenMP=False)
    True
    >>> par.set_parval_from_str("fd_order", 8)
    >>> print(clang_format(simple_loop('// <INTERIOR>', loop_region="all points")))
    #pragma omp parallel for
    for (int i2 = 0; i2 < Nxx_plus_2NGHOSTS2; i2++) {
      for (int i1 = 0; i1 < Nxx_plus_2NGHOSTS1; i1++) {
        for (int i0 = 0; i0 < Nxx_plus_2NGHOSTS0; i0++) {
    <BLANKLINE>
          // <INTERIOR>
        } // END LOOP: for i0 over [0, Nxx_plus_2NGHOSTS0)
      } // END LOOP: for i1 over [0, Nxx_plus_2NGHOSTS1)
    } // END LOOP: for i2 over [0, Nxx_plus_2NGHOSTS2)
    <BLANKLINE>
    >>> print(clang_format(simple_loop('// <INTERIOR>', loop_region="interior", OMP_custom_pragma="#CUSTOM_OMP")))
    #CUSTOM_OMP
    for (int i2 = NGHOSTS; i2 < Nxx_plus_2NGHOSTS2 - NGHOSTS; i2++) {
      for (int i1 = NGHOSTS; i1 < Nxx_plus_2NGHOSTS1 - NGHOSTS; i1++) {
        for (int i0 = NGHOSTS; i0 < Nxx_plus_2NGHOSTS0 - NGHOSTS; i0++) {
    <BLANKLINE>
          // <INTERIOR>
        } // END LOOP: for i0 over [NGHOSTS, Nxx_plus_2NGHOSTS0 - NGHOSTS)
      } // END LOOP: for i1 over [NGHOSTS, Nxx_plus_2NGHOSTS1 - NGHOSTS)
    } // END LOOP: for i2 over [NGHOSTS, Nxx_plus_2NGHOSTS2 - NGHOSTS)
    <BLANKLINE>
    >>> print(clang_format(simple_loop('// <INTERIOR>', loop_region="interior",
    ...       CoordSystem="SinhSymTP", enable_rfm_precompute=True, OMP_collapse=3)))
    Setting up reference_metric[SinhSymTP_rfm_precompute]...
    #pragma omp parallel for collapse(3)
    for (int i2 = NGHOSTS; i2 < Nxx_plus_2NGHOSTS2 - NGHOSTS; i2++) {
      for (int i1 = NGHOSTS; i1 < Nxx_plus_2NGHOSTS1 - NGHOSTS; i1++) {
        for (int i0 = NGHOSTS; i0 < Nxx_plus_2NGHOSTS0 - NGHOSTS; i0++) {
          MAYBE_UNUSED const REAL f1_of_xx1 = rfmstruct->f1_of_xx1[i1];
          MAYBE_UNUSED const REAL f1_of_xx1__D1 = rfmstruct->f1_of_xx1__D1[i1];
          MAYBE_UNUSED const REAL f1_of_xx1__DD11 = rfmstruct->f1_of_xx1__DD11[i1];
          MAYBE_UNUSED const REAL f4_of_xx1 = rfmstruct->f4_of_xx1[i1];
          MAYBE_UNUSED const REAL f4_of_xx1__D1 = rfmstruct->f4_of_xx1__D1[i1];
          MAYBE_UNUSED const REAL f4_of_xx1__DD11 = rfmstruct->f4_of_xx1__DD11[i1];
          MAYBE_UNUSED const REAL f0_of_xx0 = rfmstruct->f0_of_xx0[i0];
          MAYBE_UNUSED const REAL f0_of_xx0__D0 = rfmstruct->f0_of_xx0__D0[i0];
          MAYBE_UNUSED const REAL f0_of_xx0__DD00 = rfmstruct->f0_of_xx0__DD00[i0];
          MAYBE_UNUSED const REAL f0_of_xx0__DDD000 = rfmstruct->f0_of_xx0__DDD000[i0];
          MAYBE_UNUSED const REAL f2_of_xx0 = rfmstruct->f2_of_xx0[i0];
          MAYBE_UNUSED const REAL f2_of_xx0__D0 = rfmstruct->f2_of_xx0__D0[i0];
          MAYBE_UNUSED const REAL f2_of_xx0__DD00 = rfmstruct->f2_of_xx0__DD00[i0];
    <BLANKLINE>
          // <INTERIOR>
        } // END LOOP: for i0 over [NGHOSTS, Nxx_plus_2NGHOSTS0 - NGHOSTS)
      } // END LOOP: for i1 over [NGHOSTS, Nxx_plus_2NGHOSTS1 - NGHOSTS)
    } // END LOOP: for i2 over [NGHOSTS, Nxx_plus_2NGHOSTS2 - NGHOSTS)
    <BLANKLINE>
    >>> print(clang_format(simple_loop('// <INTERIOR>', loop_region="interior",
    ...       CoordSystem="SinhSymTP", enable_rfm_precompute=True, OMP_collapse=2)))
    #pragma omp parallel for collapse(2)
    for (int i2 = NGHOSTS; i2 < Nxx_plus_2NGHOSTS2 - NGHOSTS; i2++) {
      for (int i1 = NGHOSTS; i1 < Nxx_plus_2NGHOSTS1 - NGHOSTS; i1++) {
        MAYBE_UNUSED const REAL f1_of_xx1 = rfmstruct->f1_of_xx1[i1];
        MAYBE_UNUSED const REAL f1_of_xx1__D1 = rfmstruct->f1_of_xx1__D1[i1];
        MAYBE_UNUSED const REAL f1_of_xx1__DD11 = rfmstruct->f1_of_xx1__DD11[i1];
        MAYBE_UNUSED const REAL f4_of_xx1 = rfmstruct->f4_of_xx1[i1];
        MAYBE_UNUSED const REAL f4_of_xx1__D1 = rfmstruct->f4_of_xx1__D1[i1];
        MAYBE_UNUSED const REAL f4_of_xx1__DD11 = rfmstruct->f4_of_xx1__DD11[i1];
    <BLANKLINE>
        for (int i0 = NGHOSTS; i0 < Nxx_plus_2NGHOSTS0 - NGHOSTS; i0++) {
          MAYBE_UNUSED const REAL f0_of_xx0 = rfmstruct->f0_of_xx0[i0];
          MAYBE_UNUSED const REAL f0_of_xx0__D0 = rfmstruct->f0_of_xx0__D0[i0];
          MAYBE_UNUSED const REAL f0_of_xx0__DD00 = rfmstruct->f0_of_xx0__DD00[i0];
          MAYBE_UNUSED const REAL f0_of_xx0__DDD000 = rfmstruct->f0_of_xx0__DDD000[i0];
          MAYBE_UNUSED const REAL f2_of_xx0 = rfmstruct->f2_of_xx0[i0];
          MAYBE_UNUSED const REAL f2_of_xx0__D0 = rfmstruct->f2_of_xx0__D0[i0];
          MAYBE_UNUSED const REAL f2_of_xx0__DD00 = rfmstruct->f2_of_xx0__DD00[i0];
    <BLANKLINE>
          // <INTERIOR>
        } // END LOOP: for i0 over [NGHOSTS, Nxx_plus_2NGHOSTS0 - NGHOSTS)
      } // END LOOP: for i1 over [NGHOSTS, Nxx_plus_2NGHOSTS1 - NGHOSTS)
    } // END LOOP: for i2 over [NGHOSTS, Nxx_plus_2NGHOSTS2 - NGHOSTS)
    <BLANKLINE>
    """
    if not loop_region:
        return loop_body
    if loop_region not in implemented_loop_regions:
        raise ValueError(implemented_loop_regions_err(loop_region))

    if enable_rfm_precompute and read_xxs:
        raise ValueError("enable_rfm_precompute and Read_xxs cannot both be enabled.")

    parallelization = par.parval_from_str("parallelization")
    is_cuda = parallelization == "cuda"
    is_hybrid = parallelization == "hybrid"
    use_simd = enable_intrinsics and not is_cuda and not is_hybrid
    if read_xxs and use_simd:
        raise ValueError("no innerSIMD support for Read_xxs (currently).")

    increment = (
        ["stride2", "stride1", "stride0"]
        if is_cuda
        else ["1", "1", "SIMD_WIDTH" if use_simd else "1"]
    )

    min_idx_prefix = "tid" if is_cuda else None
    i2i1i0_mins, i2i1i0_maxs = get_loop_region_ranges(loop_region, min_idx_prefix)
    if loop_bounds is not None:
        if is_cuda or any(len(bounds) != 3 for bounds in loop_bounds):
            raise ValueError(
                "Custom loop bounds require three CPU minimums and maximums."
            )
        i2i1i0_mins, i2i1i0_maxs = loop_bounds

    rfm_reads = ["", "", ""]
    if enable_rfm_precompute:
        # pylint: disable=C0415
        from nrpy.infrastructures import BHaH

        rfmp = BHaH.rfm_precompute.ReferenceMetricPrecompute(CoordSystem)
        rfm_reads = (
            [
                rfmp.readvr_intrinsics_inner_str[0],
                rfmp.readvr_intrinsics_outer_str[1],
                rfmp.readvr_intrinsics_outer_str[2],
            ]
            if enable_intrinsics
            else list(rfmp.readvr_str)
        )
    elif read_xxs:
        rfm_reads = (
            [
                "MAYBE_UNUSED const REAL xx0 = x0[i0];",
                "MAYBE_UNUSED const REAL xx1 = x1[i1];",
                "MAYBE_UNUSED const REAL xx2 = x2[i2];",
            ]
            if is_cuda
            else [
                "MAYBE_UNUSED const REAL xx0 = xx[0][i0];",
                "MAYBE_UNUSED const REAL xx1 = xx[1][i1];",
                "MAYBE_UNUSED const REAL xx2 = xx[2][i2];",
            ]
        )
    rfm_i0_code, rfm_i1_code, rfm_i2_code = rfm_reads

    effective_collapse = OMP_collapse if parallelization in ("openmp", "hybrid") else 1
    pragma = _simple_loop_pragma(
        enable_OpenMP, OMP_custom_pragma, effective_collapse, parallelization
    )

    prefix_i2, prefix_i1, prefix_i0 = pragma, "", ""
    body_prefix_parts = []

    if effective_collapse == 3:
        body_prefix_parts.extend([rfm_i2_code, rfm_i1_code, rfm_i0_code])
    elif effective_collapse == 2:
        prefix_i0 = "".join(filter(None, [rfm_i2_code, rfm_i1_code]))
        body_prefix_parts.append(rfm_i0_code)
    else:  # Default case: collapse = 1
        prefix_i1 = rfm_i2_code
        prefix_i0 = rfm_i1_code
        body_prefix_parts.append(rfm_i0_code)

    prefix_loop_with = [prefix_i2, prefix_i1, prefix_i0]
    body_prefix = "".join(filter(None, body_prefix_parts))

    final_loop_body = f"{body_prefix}\n\n{loop_body}"

    idx_var = ["i2", "i1", "i0"]
    header = ""
    footer = ""
    if parallelization == "hybrid":
        final_loop_body = "#endif\n" + final_loop_body + "\n#ifndef __CUDACC__"
        header = "#ifdef __CUDACC__\n"
        header += "LOOP("
        bounds_list = []  # type: List[str]
        for i, var in enumerate(idx_var):
            bounds_list = [
                var + "," + i2i1i0_mins[i] + ", " + i2i1i0_maxs[i]
            ] + bounds_list
        header += ", ".join(bounds_list)
        header += (
            ") {\n" + prefix_loop_with[1] + "\n" + prefix_loop_with[2] + "\n#else\n"
        )
        footer = (
            "#else\n} // END LOOP: "
            + f"for {idx_var[0]}/{idx_var[1]}/{idx_var[2]} over [{i2i1i0_mins[0]},{i2i1i0_maxs[0]})/[{i2i1i0_mins[1]},{i2i1i0_maxs[1]})/[{i2i1i0_mins[2]},{i2i1i0_maxs[2]})"
            + "\n END_LOOP;\n#endif\n"
        )

    return (
        header
        + str(
            lp.loop(
                idx_var,
                i2i1i0_mins,
                i2i1i0_maxs,
                increment,
                prefix_loop_with,
                loop_body=final_loop_body,
            )
        )
        + footer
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
