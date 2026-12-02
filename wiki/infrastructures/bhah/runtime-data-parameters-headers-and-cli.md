# Runtime Data, Parameters, Headers, And CLI

> BHaH route for generated runtime structs, parameter defaults, headers, parfiles, and command-line overrides. Status: confirmed.
> Up: [BHaH](index.md)

## Summary

BHaH runtime state is assembled from NRPy `CodeParameter` registrations, extra
struct contributions, generated headers, default-setter C functions, and a
parameter-file parser. `commondata_struct` stores simulation-wide runtime data,
`params_struct` stores per-grid parameters, and `griddata_struct` stores per-grid
pointers and module-owned substructures such as MoL, reference-metric
precompute, and curvilinear boundary data.

## Detail

`output_BHaH_defines_h()` builds `BHaH_defines.h`. It registers general includes
and macros, emits `REAL` and `DOUBLE`, converts `#define`-typed CodeParameters
into C preprocessor definitions, registers `params_struct` and
`commondata_struct`, adds finite-difference macros such as `NGHOSTS` when finite
differencing is present, and appends grid macros plus `griddata_struct`. The
struct split is controlled by each CodeParameter's `commondata` flag:
non-`#define` parameters with `commondata=True` become members of
`commondata_struct`; the rest become members of `params_struct`.

`griddata_struct` always contains `REAL *xx[3]` and then collects registered
per-grid declarations from `griddata_commondata`. The BHaH core registers
`params_struct params`; optional modules register their own entries, such as
`rfm_struct* rfmstruct`, `bc_struct bcstruct`, and
`MoL_gridfunctions_struct gridfuncs`. `griddata_commondata` also owns
`griddata_free()` and, for non-OpenMP builds, `griddata_free_device()`, freeing
reference-metric tables, curvilinear boundary arrays, MoL gridfunction storage,
auxevol storage, coordinate arrays, and the `griddata` array according to enabled
features.

`CodeParameters.py` registers two generated default setters:
`commondata_struct_set_to_default()` zeroes `commondata` and fills defaults for
simulation-wide parameters, while `params_struct_set_to_default()` loops over
`MAXNUMGRIDS` and fills each grid's `params`. Scalars, strings, and `REAL` or
`int` arrays have separate assignment paths. The same module writes generated
parameter-access fragments: `set_CodeParameters.h`,
`set_CodeParameters-nopointer.h`, and `set_CodeParameters-simd.h`. These are the
BHaH source-backed parameter include files used by generated C functions; the
local source does not show a separate BHaH writer for a literal
`CodeParameters.h` file.

`cmdline_input_and_parfiles.py` generates the runtime parser
`cmdline_input_and_parfile_parser(commondata, argc, argv)`. The parser considers
only CodeParameters that are both `commondata=True` and `add_to_parfile=True`.
It builds a parameter descriptor table, strips comments and whitespace, accepts
scalar values and array values of at most `MAX_ARRAY_SIZE` (currently 100),
rejects oversized arrays before writing temporary storage, rejects duplicate
definitions, and writes recognized values into `commondata`. The default
parfile writer emits a project-named parfile, grouped by CodeParameter module,
with only commondata parfile parameters.

`register_CFunction_cmdline_input_and_parfile_parser` defaults to
`enable_strict_parfile=False`: an unrecognized parameter produces a warning and
parsing continues. Opting into `enable_strict_parfile=True` instead emits
`Error: Unrecognized parameter <name>.`, closes the parfile, and exits with
`EXIT_FAILURE`. This generation option changes unknown-field handling; it does
not require every registered field to appear in the file. The registration
doctest compares default and strict OpenMP parser text through
`validate_strings`; those comparisons alone do not execute the generated C.

Claim evidence:
- Claim: The shared BHaH parser warns and continues on unrecognized parameters by default (`enable_strict_parfile=False`); with `True`, it reports the unrecognized name, closes the parfile, and exits with `EXIT_FAILURE`, without requiring every registered field to be supplied.
- Role: descriptive behavior
- Deciding authority: [cmdline_input_and_parfiles.py](../../../nrpy/infrastructures/BHaH/cmdline_input_and_parfiles.py), `register_CFunction_cmdline_input_and_parfile_parser`, `_generate_c_body`, and the registration doctest
- Corroboration: [strict OpenMP parser reference](../../../nrpy/infrastructures/BHaH/tests/cmdline_input_and_parfiles_cmdline_input_and_parfile_parser__openmp__strict.c), `cmdline_input_and_parfile_parser` unknown-parameter branch for `example_project` with `runtime_mode`; this reference specifies generated text, not a compiled-C result.

SEBOBv2 opts into strict parsing for both generated waveform configurations.
An old `use_projected_attachment` field is therefore an error in either
configuration. Vector-spin fields are unknown in `aligned`, and scalar `chi1`
and `chi2` fields are unknown in `projected-attachment`; the latter are derived
internally from `chi1_z` and `chi2_z` before coefficient initialization.
The projected executable also rejects positional overrides before parsing.

Claim evidence:
- Claim: Both SEBOBv2 configurations reject the removed runtime flag and spin fields belonging to the other configuration before waveform output; projected attachment derives internal scalar projections from vector z-components and rejects positional overrides before parsing.
- Role: descriptive behavior
- Deciding authority: [sebobv2.py](../../../nrpy/examples/sebobv2.py), `generate_project` and `register_CFunction_main_c`; [SEOBNRv5_quasi_precessing_spin_coefficients.py](../../../nrpy/infrastructures/BHaH/seobnr/SEOBNRv5_quasi_precessing_spin_coefficients.py), `register_CFunction_SEOBNRv5_quasi_precessing_spin_coefficients`
- Corroboration: [sebobv2_projected_attachment_check.py](../../../nrpy/examples/tests/sebobv2_projected_attachment_check.py), `main` requires the named rejection diagnostics, failure status, and empty stdout for its invalid CLI and parfile cases.

Command-line steerable parameters are explicitly validated at generation time:
duplicate names, unsupported names, and array parameters are rejected. For a
generated list `cmdline_inputs=[name1, ..., nameN]`, runtime forms are:

```text
./<project>
./<project> <parfile>
./<project> <value1> ... <valueN>
./<project> <parfile> <value1> ... <valueN>
```

The first and third forms read `<project>.par`; the second and fourth read the
named parfile. Overrides are bare positional values for every registered input,
in exact `cmdline_inputs` order. A `name=value` token is not interpreted as a
named override; it is the literal positional token passed to that slot's type
parser. `./<project> --help` prints the generated order. One single-input edge
case is ambiguous: with `N=1`, the generated `argc == 2` branch first tries to
open the token as a file. A readable path is treated as the option-2 parfile,
not as the option-3 override. Use the fourth form with an explicit parfile when
a lone override value names a readable path.

CUDA builds add device-facing runtime state. `output_device_headers()` writes
`BHaH_device_defines.h`, `BHaH_global_device_defines.h`, and
`BHaH_CUDA_global_init.h` only when `parallelization == "cuda"`. The device
header declares `__constant__ params_struct d_params[NUM_STREAMS]`,
`__constant__ commondata_struct d_commondata`, CUDA streams, parity arrays, and
optional wavespeed or `f_infinity` arrays. CUDA runtime helpers copy
`commondata` and per-grid `params` to constant memory, copy gridfunction buffers
host to device or device to host asynchronously, copy coordinate arrays back to a
host mirror grid, and copy `bc_struct` metadata and inner/outer boundary arrays
to device storage.

These CUDA statements describe emitted source paths and checked-in generated
string evidence. Current `codegen-ubuntu` and `codegen-mac` workflow commands
generate and build default example paths without `--cuda`; they do not prove a
CUDA build or runtime result. Source inspection of `_C_PARSE_VALUE_FUNC` shows
that the array bound is checked before
`values[count]` is written. The registration-function doctest is configured to
format generated C and compare it through `validate_strings` against caller-
relative golden text; configuration alone does not prove execution. The owner
route does not establish compiled-C oversized-array behavior.

## Sources

- [BHaH_defines_h.py](../../../nrpy/infrastructures/BHaH/BHaH_defines_h.py) - `output_BHaH_defines_h`, `register_BHaH_defines`, `parse_cparam_type`, `_register_param_structs`, `register_griddata_struct_and_return_griddata_struct_str`
- [BHaH_device_defines_h.py](../../../nrpy/infrastructures/BHaH/BHaH_device_defines_h.py) - `CUDA_BHaH_device_defines_h`, `BHaH_CUDA_global_init_h`, `BHaH_CUDA_global_defines_h`, `output_device_headers`
- [CodeParameters.py](../../../nrpy/infrastructures/BHaH/CodeParameters.py) - `register_CFunctions_params_commondata_struct_set_to_default`, `write_CodeParameters_h_files`
- [cmdline_input_and_parfiles.py](../../../nrpy/infrastructures/BHaH/cmdline_input_and_parfiles.py) - `_C_PARSE_VALUE_FUNC`, `_generate_c_body`, `register_CFunction_cmdline_input_and_parfile_parser` and its `Doctests:`, `generate_default_parfile`
- [strict OpenMP parser reference](../../../nrpy/infrastructures/BHaH/tests/cmdline_input_and_parfiles_cmdline_input_and_parfile_parser__openmp__strict.c) - `cmdline_input_and_parfile_parser` for `example_project` with `runtime_mode`
- [sebobv2.py](../../../nrpy/examples/sebobv2.py) - `generate_project`, `register_CFunction_main_c`
- [SEOBNRv5_quasi_precessing_spin_coefficients.py](../../../nrpy/infrastructures/BHaH/seobnr/SEOBNRv5_quasi_precessing_spin_coefficients.py) - `register_CFunction_SEOBNRv5_quasi_precessing_spin_coefficients`
- [sebobv2_projected_attachment_check.py](../../../nrpy/examples/tests/sebobv2_projected_attachment_check.py) - `main` strict-input rejections
- [generic.py](../../../nrpy/helpers/generic.py) - `clang_format`, `validate_strings`
- [griddata_commondata.py](../../../nrpy/infrastructures/BHaH/griddata_commondata.py) - `GridCommonData`, `register_griddata_commondata`, `register_CFunction_griddata_free`, `register_CFunction_griddata_free__device`
- [cuda_utilities.py](../../../nrpy/infrastructures/BHaH/parallelization/cuda_utilities.py) - `register_CFunctions_HostDevice__operations`, `register_CFunction_cpyHosttoDevice_commondata__constant`, `register_CFunction_cpyHosttoDevice_params__constant`, `register_CFunction_cpyHosttoDevice_bc_struct`, `register_CFunction_cpyDevicetoHost__grid`, `register_CFunction_cpyDevicetoHost__gf`, `register_CFunction_cpyHosttoDevice__gf`
- [c_function.py](../../../nrpy/c_function.py) - `CFunction`, `generate_full_function`
- [main.yml](../../../.github/workflows/main.yml) - `codegen-ubuntu`, `codegen-mac` configured default example commands

## See Also

- [BHaH](index.md)
- [Lifecycle And Project Assembly](lifecycle-and-project-assembly.md)
- [Gridfunctions And Parameters](../../core/gridfunctions-and-parameters.md)
