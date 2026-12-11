"""
Set up a complete C code project for the second version of the Spinning Effective-to-Backwards One Body (SEBOBv2) model.

This is a work in progress. The final SEBOBv2 contains
the following improvements over the current SEBOBv1:

[]1. Higher multipolar modes
[*]    1.a. Inspiral modes (2,2), (2,1), (3,3), (3,2), (4,4), (4,3), (5,5); Currently computes all inspiral modes but only outputs (2,2) for now
[]    1.b. Merger-ringdown modes (2,2), (2,1), (3,3), (3,2), (4,4), (4,3), (5,5)
[]    1.c. NQCs for higher modes
[]    1.d. Computing mode-mixing coefficients for higher modes
[x]    1.e. Transformation from co-precessing to inertial frame
[]2. Improved inspiral dynamics, including precession
[x]    2.a. Decoupled PN spin evolution equations
[]    2.b. Decoupled Quasi-precessing EOB Hamiltonian
[]    2.c. Generic spin EOB Hamiltonian
[x]    2.d. Post-adiabatic dynamics
[]3. Improved BOBv2 merger-ringdown
[x]    3.a. News-to-strain conversion
[]    3.b. Improved handling of precessing merger modes
[]    3.c. Analytical multipolar strain peak times
[]    3.d. Memory modes

By default, this example generates an aligned-spin (2,2) IMR calculation using
scalar ``chi1`` and ``chi2`` inputs. Generate with
``--waveform-configuration projected-attachment`` to use vector-spin inputs and
separate PN spin evolution for the remnant and attachment prescriptions.
``chi1_z`` and ``chi2_z`` then define the initial aligned orbital projections.
The generated configurations reject unknown parameter-file fields. Projected
attachment accepts parameter-file inputs only, with no scalar-spin overrides.

Both configurations emit geometric time relative to attachment and the real
and imaginary parts of the unrotated (2,2) mode. Higher inspiral modes are stored
for the existing calculations, but only (2,2) is completed through ringdown.

Authors:
        Anuj Kankani
        aak00009 **at** mix **dot** wvu **dot** edu
        Siddharth Mahesh
        sm0193 **at** mix **dot** wvu **dot** edu
        Suchindram Dasgupta
        sd00113 **at** mix **dot** wvu **dot** edu
        Zachariah B. Etienne
        zachetie **at** gmail **dot* com
"""

import os
import pkgutil
import shutil
from pathlib import Path

import nrpy.c_function as cfc
import nrpy.helpers.parallel_codegen as pcg
import nrpy.params as par
from nrpy.infrastructures import BHaH

# Code-generation-time parameters:
project_name = "sebobv2"
INSPIRAL_MODES = ((2, 2), (2, 1), (3, 3), (3, 2), (4, 4), (4, 3), (5, 5))
OUTPUT_MODES = ((2, 2),)

enable_parallel_codegen = True

# Development flags (NOT command-line-tunable).
# Output the commondata struct to commondata.bin for low-level debugging.
output_commondata_flag = False
# Print the final IMR waveform to stdout. Set to False for performance checks.
output_waveform_flag = True
# Enable the optional inspiral-only coprecessing-rotation sandbox.
validate_sandbox_flag = False
# Write sandbox diagnostics. This only has an effect when validate_sandbox_flag is also True.
enable_sandbox_diagnostics_flag = False

#########################################################
# Step 1: Declare core C functions and register each to
#         cfc.CFunction_dict["function_name"]


def register_CFunction_main_c(
    output_waveform: bool = True,
    output_commondata: bool = True,
    validate_sandbox: bool = False,
    enable_sandbox_diagnostics: bool = False,
    enable_reference_diagnostics: bool = False,
    enable_projected_attachment: bool = False,
) -> None:
    """
    Generate a simplified C main() function for computing the SEBOB waveform.

    :param output_waveform: Flag to enable/disable printing the waveform
    :param output_commondata: Flag to enable/disable outputting commondata to a binary file.
    :param validate_sandbox: Whether to run the isolated coprecessing-rotation sandbox.
    :param enable_sandbox_diagnostics: Whether to write sandbox diagnostic sidecar files.
    :param enable_reference_diagnostics: Whether to print numerical reference and attachment data to stderr.
    :param enable_projected_attachment: Generate the projected-attachment calculation with vector inputs.
    """
    includes = ["BHaH_defines.h", "BHaH_function_prototypes.h"]
    desc = """-={ main() function }=-
Main function for computing the SEBOBv2 waveform.
"""
    cfunc_type = "int"
    name = "main"
    params = "int argc, const char *argv[]"
    body = r"""  commondata_struct commondata; // commondata contains parameters common to all grids.
// Step 1: Set commondata parameters to defaults.
commondata_struct_set_to_default(&commondata);
"""
    if enable_projected_attachment:
        body += r"""
if (argc > 2) {
  fprintf(stderr,
      "Error: projected attachment requires vector spin inputs from a parameter file; "
      "scalar chi1 and chi2 command-line overrides are not supported.\n");
  return EXIT_FAILURE;
} // END IF: projected configuration has unsupported command-line inputs
"""
    body += r"""
// Step 2: Apply parameter-file and command-line inputs.
cmdline_input_and_parfile_parser(&commondata, argc, argv);
"""
    if enable_projected_attachment:
        body += r"""
commondata.chi1 = commondata.chi1_z;
commondata.chi2 = commondata.chi2_z;
"""

    body += r"""
// Step 3: Initialize masses and model coefficients.
SEOBNRv5_quasi_precessing_spin_coefficients(&commondata);
"""
    if enable_projected_attachment:
        body += r"""
// Step 4: Evolve the spin dynamics.
SEOBNRv5_quasi_precessing_spin_dynamics(&commondata);
"""
    body += r"""
// Step 5: Compute conservative initial conditions.
SEOBNRv5_aligned_spin_initial_conditions_conservative(&commondata);
// Step 6: Generate the inspiral trajectory.
SEOBNRv5_aligned_spin_pa_integration(&commondata);
"""
    if enable_projected_attachment:
        body += r"""
SEOBNRv5_projected_attachment_reference(&commondata);
"""
    body += r"""
// Step 7: Calculate special amplitude coefficients.
SEOBNRv5_aligned_spin_special_coefficients(&commondata);
// Step 8: Generate the inspiral waveform.
SEOBNRv5_aligned_spin_waveform_from_dynamics(&commondata);
"""
    if enable_reference_diagnostics:
        body += r"""
fprintf(stderr, "NRPY_REFERENCE ready=%d r=%.17g t=%.17g omega=%.17g raw_origin=%.17g raw_start_r=%.17g initial_omega=%.17g phi=%.17g prstar=%.17g pphi=%.17g min_omega_dot=%.17g\n",
    commondata.projected_reference_ready, commondata.r_r10M, commondata.t_r10M, commondata.omega_r10M,
    commondata.t_dynamics_raw_origin, commondata.dynamics_raw[IDX(0,R)], commondata.initial_omega,
    commondata.phi_r10M, commondata.prstar_r10M, commondata.pphi_r10M, commondata.min_reference_omega_dot);
fprintf(stderr, "NRPY_SPINS lnx=%.17g lny=%.17g lnz=%.17g c1x=%.17g c1y=%.17g c1z=%.17g c2x=%.17g c2y=%.17g c2z=%.17g p1=%.17g p2=%.17g\n",
    commondata.lnhat_r10_x, commondata.lnhat_r10_y, commondata.lnhat_r10_z,
    commondata.chi1_r10_x, commondata.chi1_r10_y, commondata.chi1_r10_z,
    commondata.chi2_r10_x, commondata.chi2_r10_y, commondata.chi2_r10_z,
    commondata.chi1_projected_r10, commondata.chi2_projected_r10);
fprintf(stderr, "NRPY_ATTACH before=%.17g t_ISCO=%.17g Delta_t=%.17g chi1=%.17g chi2=%.17g c21=%.17g c43=%.17g c55=%.17g\n",
    commondata.t_attach, commondata.t_ISCO, commondata.Delta_t, commondata.chi1, commondata.chi2,
    commondata.c_21, commondata.c_43, commondata.c_55);
for (size_t sample = 0; sample < commondata.nsteps_fine; sample++) {
  fprintf(stderr, "NRPY_FINE t=%.17g re=%.17g im=%.17g r=%.17g prstar=%.17g omega=%.17g\n", commondata.dynamics_fine[IDX(sample,TIME)],
      creal(commondata.waveform_fine[IDX_WF(sample,STRAIN22)]), cimag(commondata.waveform_fine[IDX_WF(sample,STRAIN22)]),
      commondata.dynamics_fine[IDX(sample,R)], commondata.dynamics_fine[IDX(sample,PRSTAR)], commondata.dynamics_fine[IDX(sample,OMEGA)]);
} // END LOOP: report fine inspiral samples
"""

    if validate_sandbox:
        sandbox_diagnostics_flag = "1" if enable_sandbox_diagnostics else "0"
        inertial_modes = tuple(
            (ell, emm)
            for ell in sorted({ell for ell, _ in INSPIRAL_MODES})
            for emm in range(-ell, ell + 1)
        )
        body += r"""
// Optional validation sandbox: inspiral-only coprecessing rotations.
// Sampled PN axes define minimal-rotation quaternions. Complete every signed
// inertial mode before projecting those same modes onto the observer basis.
// These samples precede NQC and cover only the existing projected inspiral.
{
  const size_t n_low = commondata.nsteps_low;
  const size_t n_fine = commondata.nsteps_fine;
  const size_t n_insp = n_low + n_fine;
  const int enable_sandbox_diagnostics = """
        body += sandbox_diagnostics_flag
        body += r""";
  const size_t n_input_modes = NUMMODES - 1;
  const size_t n_inertial_modes = """
        body += str(len(inertial_modes))
        body += r""";
  const REAL sandbox_iota = 0.9;
  const REAL sandbox_varphi_0 = 0.3;

  REAL *real_buffers = (REAL *)calloc(n_insp, 2 * sizeof(REAL));
  COMPLEX *complex_buffers = (COMPLEX *)calloc(n_insp, (n_input_modes + n_inertial_modes) * sizeof(COMPLEX));

  if (real_buffers != NULL && complex_buffers != NULL) {
    // Partition sandbox work buffers.
    REAL *h_plus_I  = real_buffers + 0 * n_insp;
    REAL *h_cross_I = real_buffers + 1 * n_insp;

    COMPLEX *hP = complex_buffers;
    COMPLEX *hI = complex_buffers + n_input_modes * n_insp;

    // Splice and unpack all seven positive-m coprecessing inspiral modes.
    for (size_t i = 0; i < n_low; i++) {
      for (size_t mode = 0; mode < n_input_modes; mode++) {
        hP[n_input_modes * i + mode] = commondata.waveform_low[IDX_WF(i, mode + 1)];
      } // END LOOP: positive coprecessing modes
    } // END LOOP: low-frequency inspiral modes
    for (size_t i = 0; i < n_fine; i++) {
      const size_t dest_idx = i + n_low;
      for (size_t mode = 0; mode < n_input_modes; mode++) {
        hP[n_input_modes * dest_idx + mode] = commondata.waveform_fine[IDX_WF(i, mode + 1)];
      } // END LOOP: positive coprecessing modes
    } // END LOOP: fine-frequency inspiral modes

    // Generate P-to-J quaternions on these same low- plus fine-inspiral times.
    SEOBNRv5_coprecessing_angles(&commondata);

    // Rotate once; observer evaluations can reuse the resulting signed modes.
    SEOBNRv5_coprecessing_rotations(
        n_insp,
        commondata.J_f_x, commondata.J_f_y, commondata.J_f_z,
        commondata.quat_JP, hP, hI);
    SEOBNRv5_observer_strain(n_insp, sandbox_iota, sandbox_varphi_0,
        hI, h_plus_I, h_cross_I);

    // Optionally write complete sample-major frame, mode, and strain data.
    FILE *fp = enable_sandbox_diagnostics ? fopen("validation_waveform.txt", "w") : NULL;
    if (fp != NULL) {
      fprintf(fp, "# Physical coprecessing-rotation validation: iota=%.15e varphi_0=%.15e J_f=(%.15e, %.15e, %.15e)\n",
          sandbox_iota, sandbox_varphi_0, commondata.J_f_x, commondata.J_f_y, commondata.J_f_z);
"""
        body += rf"""
      fprintf(fp, "# hP mode order: {INSPIRAL_MODES}\n");
      fprintf(fp, "# hI mode order: {inertial_modes}\n");
"""
        body += r"""
      fprintf(fp, "# time/M alpha_JP beta_JP gamma_JP q_w q_x q_y q_z (Re Im)*hP (Re Im)*hI h_plus h_cross\n");
      for (size_t i = 0; i < n_insp; i++) {
        const REAL time = i < n_low ? commondata.dynamics_low[IDX(i, TIME)]
                                   : commondata.dynamics_fine[IDX(i - n_low, TIME)];
        fprintf(fp, "%.17g %.17g %.17g %.17g", time,
            commondata.alpha_JP[i], commondata.beta_JP[i], commondata.gamma_JP[i]);
        for (size_t component = 0; component < 4; component++) {
          fprintf(fp, " %.17g", commondata.quat_JP[4 * i + component]);
        } // END LOOP: scalar-first quaternion components
        for (size_t mode = 0; mode < n_input_modes; mode++) {
          fprintf(fp, " %.17g %.17g", creal(hP[n_input_modes * i + mode]), cimag(hP[n_input_modes * i + mode]));
        } // END LOOP: coprecessing input modes
        for (size_t mode = 0; mode < n_inertial_modes; mode++) {
          fprintf(fp, " %.17g %.17g", creal(hI[n_inertial_modes * i + mode]), cimag(hI[n_inertial_modes * i + mode]));
        } // END LOOP: full signed inertial modes
        fprintf(fp, " %.17g %.17g\n", h_plus_I[i], h_cross_I[i]);
      } // END LOOP: common-time frame, mode, and polarization samples
      fclose(fp);
    } // END IF: diagnostic file opened
    else if (enable_sandbox_diagnostics) {
      fprintf(stderr, "Warning: Could not open validation_waveform.txt for writing.\n");
      fflush(stderr);
    } // END ELSE IF: diagnostic file open failed
  } // END IF: sandbox buffers allocated
  else {
    if (enable_sandbox_diagnostics) {
      fprintf(stderr, "Warning: Validation memory allocation failed. Skipping sandbox diagnostics.\n");
      fflush(stderr);
    } // END IF: diagnostic allocation failure
  } // END ELSE: sandbox work-buffer allocation failed

  // Free sandbox work buffers immediately.
  free(real_buffers);
  free(complex_buffers);
} // END BLOCK: optional inspiral-only coprecessing-rotation sandbox
"""
    body += r"""
// Step 9: Compute and apply NQC corrections.
SEBOBv2_NQC_corrections(&commondata);
"""
    if enable_reference_diagnostics:
        body += r"""
REAL checked_omega, checked_tau;
SEOBNRv5_evaluate_l2m2_qnm(commondata.a_f, commondata.M_f, &checked_omega, &checked_tau);
REAL attachment_amplitudes[3], attachment_frequencies[2];
BOB_v2_NQC_rhs(&commondata, attachment_amplitudes, attachment_frequencies);
fprintf(stderr, "NRPY_NQC after=%.17g a_f=%.17g M_f=%.17g omega=%.17g omega22=%.17g checked_omega=%.17g tau=%.17g tau22=%.17g checked_tau=%.17g A=%.17g Adot=%.17g Addot=%.17g w=%.17g wdot=%.17g a1=%.17g a2=%.17g a3=%.17g b1=%.17g b2=%.17g\n",
    commondata.t_attach, commondata.a_f, commondata.M_f, commondata.omega_qnm, commondata.omega_qnm_l2m2, checked_omega,
    commondata.tau_qnm, commondata.tau_qnm_l2m2, checked_tau, attachment_amplitudes[0], attachment_amplitudes[1],
    attachment_amplitudes[2], attachment_frequencies[0], attachment_frequencies[1],
    commondata.a_1_NQC, commondata.a_2_NQC, commondata.a_3_NQC, commondata.b_1_NQC, commondata.b_2_NQC);
for (size_t sample = 0; sample < commondata.nsteps_fine; sample++) {
  const size_t index = sample + commondata.nsteps_low;
  fprintf(stderr, "NRPY_CORRECTED t=%.17g re=%.17g im=%.17g phi=%.17g\n", commondata.dynamics_fine[IDX(sample,TIME)],
      creal(commondata.waveform_inspiral[IDX_WF(index,STRAIN22)]), cimag(commondata.waveform_inspiral[IDX_WF(index,STRAIN22)]),
      commondata.dynamics_fine[IDX(sample,PHI)]);
} // END LOOP: report corrected inspiral samples
"""
    body += r"""
// Step 10: Compute the IMR waveform.
SEBOBv2_IMR_waveform(&commondata);
"""
    if enable_reference_diagnostics:
        body += r"""
const REAL diagnostic_dT = commondata.dt / (commondata.total_mass * 4.925490947641266978197229498498379006e-6);
const size_t diagnostic_ringdown_count = 15 * (size_t)(commondata.tau_qnm / diagnostic_dT);
const size_t diagnostic_split = commondata.nsteps_IMR - diagnostic_ringdown_count;
fprintf(stderr, "NRPY_IMR split=%.17g first_ringdown_time=%.17g\n", (REAL)diagnostic_split,
    creal(commondata.waveform_IMR[IDX_WF(diagnostic_split,TIME)]));
"""

    if output_waveform:
        body += r"""
// Step 11: Print the IMR waveform.
for (size_t i = 0; i < commondata.nsteps_IMR; i++) {
    printf("%.15e %.15e %.15e\n", creal(commondata.waveform_IMR[IDX_WF(i,TIME)])
    , creal(commondata.waveform_IMR[IDX_WF(i,STRAIN22)]), cimag(commondata.waveform_IMR[IDX_WF(i,STRAIN22)]));
} // END LOOP: IMR waveform samples
"""

    if output_commondata:
        body += r"""
commondata_io(&commondata, "commondata.bin");
"""
    if enable_projected_attachment:
        body += r"""
SEOBNRv5_quasi_precessing_spin_dynamics_free(&commondata);
"""
    body += r"""
free(commondata.dynamics_low);
free(commondata.dynamics_fine);
free(commondata.dynamics_raw);
free(commondata.waveform_low);
free(commondata.waveform_fine);
free(commondata.waveform_inspiral);
free(commondata.waveform_IMR);
"""
    if validate_sandbox:
        body += r"""
free(commondata.alpha_JP);
free(commondata.beta_JP);
free(commondata.gamma_JP);
free(commondata.quat_JP);
"""
    body += """
return 0;
"""
    cfc.register_CFunction(
        includes=includes,
        desc=desc,
        cfunc_type=cfunc_type,
        name=name,
        params=params,
        body=body,
    )


def generate_project(
    waveform_configuration: str = "aligned", enable_reference_diagnostics: bool = False
) -> None:
    """
    Generate the SEBOBv2 C project in project/sebobv2 for the selected spin inputs.

    Validate the configuration before setting code-generation parameters or
    replacing the generated project directory.
    Run each project in a fresh Python process and its own working directory;
    NRPy's function and parameter registrations persist within a process.

    :param waveform_configuration: Use scalar spins for "aligned" or vector spins and separate PN spin evolution for "projected-attachment".
    :param enable_reference_diagnostics: Print projected-reference and attachment quantities from the generated executable.
    :raises ValueError: If the configuration is unknown or diagnostics or the rotation sandbox require projected attachment.
    :raises FileNotFoundError: If the packaged spline_struct.h header cannot be loaded.

    Doctests:
    >>> generate_project("invalid")
    Traceback (most recent call last):
        ...
    ValueError: waveform_configuration must be 'aligned' or 'projected-attachment'.
    >>> generate_project("aligned", enable_reference_diagnostics=True)
    Traceback (most recent call last):
        ...
    ValueError: Reference diagnostics require the projected-attachment configuration.
    """
    if waveform_configuration not in ("aligned", "projected-attachment"):
        raise ValueError(
            "waveform_configuration must be 'aligned' or 'projected-attachment'."
        )
    enable_projected_attachment = waveform_configuration == "projected-attachment"
    if enable_reference_diagnostics and not enable_projected_attachment:
        raise ValueError(
            "Reference diagnostics require the projected-attachment configuration."
        )
    if validate_sandbox_flag and not enable_projected_attachment:
        raise ValueError(
            "The rotation sandbox requires the projected-attachment configuration."
        )

    par.set_parval_from_str("Infrastructure", "BHaH")
    par.set_parval_from_str("enable_parallel_codegen", enable_parallel_codegen)
    project_dir = os.path.join("project", project_name)
    shutil.rmtree(project_dir, ignore_errors=True)

    # Step 1: Register utilities needed by the waveform calculation.
    if output_commondata_flag:
        BHaH.seobnr.utils.commondata_io.register_CFunction_commondata_io()
    BHaH.seobnr.utils.handle_gsl_return_status.register_CFunction_handle_gsl_return_status()
    BHaH.seobnr.utils.SEOBNRv5_aligned_spin_unwrap.register_CFunction_SEOBNRv5_aligned_spin_unwrap()
    BHaH.seobnr.utils.dy_dx.register_CFunction_dy_dx()
    BHaH.seobnr.utils.finite_difference_stencil.register_CFunction_finite_difference_stencil()
    BHaH.seobnr.utils.root_finding_1d.register_CFunction_root_finding_1d()
    BHaH.seobnr.utils.root_finding_multidimensional.register_CFunction_root_finding_multidimensional()
    BHaH.seobnr.utils.integration_stencil.register_CFunction_integration_stencil()
    BHaH.seobnr.utils.cumulative_integration.register_CFunction_cumulative_integration()

    # Register SEOBNRv5 coefficients using the SEBOB mass initialization.
    BHaH.seobnr.SEOBNRv5_aligned_spin_coefficients.register_CFunction_SEOBNRv5_evaluate_l2m2_qnm()
    BHaH.seobnr.SEOBNRv5_quasi_precessing_spin_coefficients.register_CFunction_SEOBNRv5_quasi_precessing_spin_coefficients(
        enable_vector_spins=enable_projected_attachment
    )

    # Register h_NR fits.
    BHaH.seobnr.SEOBNRv5_aligned_spin_hNR_fits_at_t_attach.register_Cfunction_SEOBNRv5_aligned_spin_hNR_fits_at_t_attach()
    BHaH.seobnr.SEOBNRv5_aligned_spin_omegaNR_fits_at_t_attach.register_Cfunction_SEOBNRv5_aligned_spin_omegaNR_fits_at_t_attach()

    # Register initial condition routines.
    BHaH.seobnr.initial_conditions.SEOBNRv5_aligned_spin_multidimensional_root_wrapper.register_CFunction_SEOBNRv5_multidimensional_root_wrapper()
    BHaH.seobnr.initial_conditions.SEOBNRv5_aligned_spin_Hamiltonian_circular_orbit.register_CFunction_SEOBNRv5_aligned_spin_Hamiltonian_circular_orbit()
    BHaH.seobnr.initial_conditions.SEOBNRv5_aligned_spin_initial_conditions_conservative_nodf.register_CFunction_SEOBNRv5_aligned_spin_initial_conditions_conservative_nodf()
    BHaH.seobnr.initial_conditions.SEOBNRv5_aligned_spin_radial_momentum_condition.register_CFunction_SEOBNRv5_aligned_spin_radial_momentum_condition()
    BHaH.seobnr.initial_conditions.SEOBNRv5_aligned_spin_initial_conditions_dissipative.register_CFunction_SEOBNRv5_aligned_spin_initial_conditions_dissipative()

    # Register PN spin evolution and the projected attachment reference.
    if enable_projected_attachment:
        BHaH.seobnr.dynamics.SEOBNRv5_quasi_precessing_spin_dynamics.register_CFunction_SEOBNRv5_quasi_precessing_spin_dynamics()
        BHaH.seobnr.SEOBNRv5_projected_attachment_reference.register_CFunction_SEOBNRv5_projected_attachment_reference()

    # Register PA integration routines.
    BHaH.seobnr.dynamics.SEOBNRv5_aligned_spin_pa_integration.register_CFunction_SEOBNRv5_aligned_spin_pa_integration()
    BHaH.seobnr.dynamics.SEOBNRv5_aligned_spin_pphi0_equation.register_CFunction_SEOBNRv5_pphi0_equation()
    BHaH.seobnr.dynamics.SEOBNRv5_aligned_spin_pphi_equation.register_CFunction_SEOBNRv5_pphi_equation()
    BHaH.seobnr.dynamics.SEOBNRv5_aligned_spin_pr_equation.register_CFunction_SEOBNRv5_pr_equation()
    BHaH.seobnr.dynamics.SEOBNRv5_aligned_spin_phi_equation.register_CFunction_SEOBNRv5_phi_equation()
    BHaH.seobnr.dynamics.SEOBNRv5_aligned_spin_t_equation.register_CFunction_SEOBNRv5_t_equation()

    # Register trajectory integration and processing routines.
    BHaH.seobnr.dynamics.eval_abs_deriv.register_CFunction_eval_abs_deriv()
    BHaH.seobnr.dynamics.find_local_minimum_index.register_CFunction_find_local_minimum_index()
    BHaH.seobnr.dynamics.SEOBNRv5_aligned_spin_augments.register_CFunction_SEOBNRv5_aligned_spin_augments()
    BHaH.seobnr.dynamics.SEOBNRv5_aligned_spin_interpolate_dynamics.register_CFunction_SEOBNRv5_aligned_spin_interpolate_dynamics()
    BHaH.seobnr.dynamics.SEOBNRv5_aligned_spin_iterative_refinement.register_CFunction_SEOBNRv5_aligned_spin_iterative_refinement()
    BHaH.seobnr.dynamics.SEOBNRv5_aligned_spin_right_hand_sides.register_CFunction_SEOBNRv5_aligned_spin_right_hand_sides()
    BHaH.seobnr.dynamics.SEOBNRv5_aligned_spin_ode_integration.register_CFunction_SEOBNRv5_aligned_spin_ode_integration()

    # Register inspiral waveform routines.
    BHaH.seobnr.inspiral_waveform.SEOBNRv5_aligned_spin_gamma_wrapper.register_CFunction_SEOBNRv5_aligned_spin_gamma_wrapper()
    BHaH.seobnr.inspiral_waveform.SEOBNRv5_aligned_spin_interpolate_modes.register_CFunction_SEOBNRv5_aligned_spin_interpolate_modes()
    BHaH.seobnr.inspiral_waveform.SEOBNRv5_aligned_spin_waveform_from_dynamics_higher_mode.register_CFunction_SEOBNRv5_aligned_spin_waveform_from_dynamics()
    BHaH.seobnr.inspiral_waveform.SEOBNRv5_aligned_spin_waveform_higher_mode.register_CFunction_SEOBNRv5_aligned_spin_waveform()
    BHaH.seobnr.inspiral_waveform.SEOBNRv5_aligned_spin_special_amplitude_coefficients.register_Cfunction_SEOBNRv5_aligned_spin_special_amplitude_coefficients_rholm()
    BHaH.seobnr.inspiral_waveform.SEOBNRv5_aligned_spin_special_amplitude_coefficients.register_Cfunction_SEOBNRv5_aligned_spin_special_amplitude_coefficients(
        enable_projected_attachment=enable_projected_attachment
    )
    BHaH.seobnr.dynamics.SEOBNRv5_aligned_spin_flux.register_CFunction_SEOBNRv5_aligned_spin_flux()
    if validate_sandbox_flag:
        BHaH.seobnr.SEOBNRv5_coprecessing_rotations.register_CFunction_SEOBNRv5_J_frame()
        BHaH.seobnr.SEOBNRv5_coprecessing_angles.register_CFunction_SEOBNRv5_coprecessing_frame()
        BHaH.seobnr.SEOBNRv5_coprecessing_angles.register_CFunction_SEOBNRv5_coprecessing_angles(
            enable_forensic_diagnostics=enable_sandbox_diagnostics_flag,
        )
        BHaH.seobnr.SEOBNRv5_coprecessing_rotations.register_CFunction_SEOBNRv5_coprecessing_rotations(
            modes=list(INSPIRAL_MODES)
        )

    # Register SEBOBv2 NQC corrections.
    BHaH.seobnr.nqc_corrections.SEBOBv2_NQC_corrections.register_CFunction_SEBOBv2_NQC_corrections()
    BHaH.seobnr.nqc_corrections.BOB_v2_NQC_rhs.register_CFunction_BOB_v2_NQC_rhs()

    # Register BOBv2 merger-ringdown and IMR waveform routines.
    BHaH.seobnr.merger_waveform.BOB_v2_setup_peak_attachment.register_CFunction_BOB_v2_setup_peak_attachment()
    BHaH.seobnr.merger_waveform.BOB_v2_waveform.register_CFunction_BOB_v2_waveform()
    BHaH.seobnr.merger_waveform.BOB_v2_waveform_from_times.register_CFunction_BOB_v2_waveform_from_times()
    BHaH.seobnr.SEBOBv2_IMR_waveform.register_CFunction_SEBOBv2_IMR_waveform()
    pcg.do_parallel_codegen()

    # Step 2: Generate headers and the parameter file, then register input parsing.
    BHaH.CodeParameters.write_CodeParameters_h_files(
        set_commondata_only=True, project_dir=project_dir
    )
    BHaH.CodeParameters.register_CFunctions_params_commondata_struct_set_to_default()
    BHaH.cmdline_input_and_parfiles.generate_default_parfile(
        project_dir=project_dir, project_name=project_name
    )
    with Path(project_dir, f"{project_name}.par").open(
        "a", encoding="utf-8"
    ) as output_file:
        output_file.write(
            f"\n# Waveform configuration: {waveform_configuration}\n"
            f"# Stored inspiral modes (INSPIRAL_MODES): {INSPIRAL_MODES}\n"
            f"# Output modes (OUTPUT_MODES): {OUTPUT_MODES}\n"
            "# Output columns: time/M relative to t_attach, Re(h22), Im(h22).\n"
            "# h22 is the unrotated (2,2) mode, not the observer polarizations.\n"
        )
    BHaH.cmdline_input_and_parfiles.register_CFunction_cmdline_input_and_parfile_parser(
        project_name=project_name,
        cmdline_inputs=(
            []
            if enable_projected_attachment
            else ["mass_ratio", "chi1", "chi2", "initial_omega", "total_mass", "dt"]
        ),
        enable_strict_parfile=True,
    )

    # Both orbital configurations use the packaged GSL spline structure.
    data_bytes = pkgutil.get_data("nrpy.infrastructures.BHaH.seobnr", "spline_struct.h")
    if data_bytes is None:
        raise FileNotFoundError("spline_struct.h not found via pkgutil.get_data")
    spline_struct_h = data_bytes.decode("utf-8")
    with Path(project_dir, "spline_struct.h").open(
        "w", encoding="utf-8"
    ) as output_file:
        output_file.write(spline_struct_h)

    additional_includes = [
        str(Path("gsl") / Path("gsl_vector.h")),
        str(Path("gsl") / Path("gsl_multiroots.h")),
        str(Path("gsl") / Path("gsl_errno.h")),
        str(Path("gsl") / Path("gsl_roots.h")),
        str(Path("gsl") / Path("gsl_matrix.h")),
        str(Path("gsl") / Path("gsl_odeiv2.h")),
        str(Path("gsl") / Path("gsl_spline.h")),
        str(Path("gsl") / Path("gsl_interp.h")),
        str(Path("gsl") / Path("gsl_sf_gamma.h")),
        str(Path("gsl") / Path("gsl_linalg.h")),
        "complex.h",
        "spline_struct.h",
    ]
    seobnr_defines = """
#include<complex.h>
#define COMPLEX double complex
"""
    if enable_projected_attachment:
        seobnr_defines += """#define NUMVARS_SPIN 10
#define LN_X 0
#define LN_Y 1
#define LN_Z 2
#define CHI1_X 3
#define CHI1_Y 4
#define CHI1_Z 5
#define CHI2_X 6
#define CHI2_Y 7
#define CHI2_Z 8
#define OMEGA_PN 9
#define IDX_SPIN(idx,var) ((idx)*NUMVARS_SPIN + (var))
"""
    seobnr_defines += """#define NUMVARS 8
#define TIME 0
#define R 1
#define PHI 2
#define PRSTAR 3
#define PPHI 4
#define H 5
#define OMEGA 6
#define OMEGA_CIRC 7
#define IDX(idx, var) ((idx)*NUMVARS + (var))
#define NUMVARS_COEFFICIENTS 3
#define RHO21 0
#define RHO43 1
#define RHO55 2
#define IDX_COEFFICIENTS(idx, var) ((idx)*NUMVARS_COEFFICIENTS + (var))
#define NUMVARS_HNRFITS 7
#define HNR22 0
#define HNR21 1
#define HNR33 2
#define HNR32 3
#define HNR43 4
#define HNR44 5
#define HNR55 6
#define IDX_HNRFITS(idx, var) ((idx)*NUMVARS_HNRFITS + (var))
"""
    seobnr_defines += f"#define NUMMODES {1 + len(INSPIRAL_MODES)}\n"
    for index, (ell, emm) in enumerate(INSPIRAL_MODES, start=1):
        seobnr_defines += f"#define STRAIN{ell}{emm} {index}\n"
    seobnr_defines += f"#define NUMMODESSTORED {1 + len(OUTPUT_MODES)}\n"
    seobnr_defines += """#define STRAIN 1
#define IDX_WF(idx,var) ((idx)*NUMMODES + (var))
"""
    BHaH.BHaH_defines_h.output_BHaH_defines_h(
        project_dir=project_dir,
        additional_includes=additional_includes,
        enable_rfm_precompute=False,
        supplemental_defines_dict={"SEOBNR": seobnr_defines},
    )
    register_CFunction_main_c(
        output_waveform=output_waveform_flag,
        output_commondata=output_commondata_flag,
        validate_sandbox=validate_sandbox_flag,
        enable_sandbox_diagnostics=enable_sandbox_diagnostics_flag,
        enable_reference_diagnostics=enable_reference_diagnostics,
        enable_projected_attachment=enable_projected_attachment,
    )

    # Step 3: Write the C functions and Makefile with the GSL compiler and linker flags.
    addl_cflags = ["$(shell gsl-config --cflags)"]
    BHaH.Makefile_helpers.output_CFunctions_function_prototypes_and_construct_Makefile(
        project_dir=project_dir,
        project_name=project_name,
        exec_or_library_name=project_name,
        addl_CFLAGS=addl_cflags,
        addl_libraries=["$(shell gsl-config --libs)"],
    )

    print(
        f"Finished! Now go into project/{project_name} and type `make` to build, then ./{project_name} to run."
    )
    print(f"    Parameter file can be found in {project_name}.par")


if __name__ == "__main__":
    import argparse
    import doctest
    import sys

    parser = argparse.ArgumentParser(description="Generate the SEBOBv2 C executable.")
    parser.add_argument(
        "--waveform-configuration",
        choices=("aligned", "projected-attachment"),
        default="aligned",
        help="Select scalar aligned spins or vector spins with projected attachment.",
    )
    parser.add_argument(
        "--projected-attachment-diagnostics",
        action="store_true",
        help="Emit reference and attachment data for generated-executable numerical checks.",
    )
    args = parser.parse_args()
    if args.projected_attachment_diagnostics and args.waveform_configuration != (
        "projected-attachment"
    ):
        parser.error(
            "--projected-attachment-diagnostics requires --waveform-configuration projected-attachment"
        )

    doctest_result = doctest.testmod()
    if doctest_result.failed:
        print(f"Doctest failed: {doctest_result.failed} failure(s).")
        sys.exit(1)
    print(f"Doctest passed: {doctest_result.attempted} test(s).")
    generate_project(
        waveform_configuration=args.waveform_configuration,
        enable_reference_diagnostics=args.projected_attachment_diagnostics,
    )
