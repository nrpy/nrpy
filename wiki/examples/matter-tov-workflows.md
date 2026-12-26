# Matter TOV Workflows

> Route neutron-star, static-fluid, GRoovy, and MANGA-adjacent TOV workflows. · Status: confirmed
> Up: [Examples](index.md)

## Summary

The matter-facing TOV examples split into runnable standalone BHaH
projects and a library generator. `tovola_neutron_star` solves TOV initial
data with TOVola, interpolates it through `TOVola_interp`, and validates
constraints without time evolution. `hydro_without_hydro` keeps the fluid
static while evolving BSSN spacetime variables with matter coupling.
`groovy_TOV_BSSN__Spherical` evolves a GRHD TOV star through GRoovy and
requires GRHayL at build time. `manga_bhah_lib`
generates `project/bhah_lib/` as a library target for MANGA-facing integration,
not a normal runnable executable workflow.

## Detail

### TOVola Initial Data And Hydro-Without-Hydro Projects

Run repository-checkout examples as modules after installing the package or
after putting `.` on `PYTHONPATH` from the repository root. The command shapes
are:

```bash
python -m nrpy.examples.tovola_neutron_star
python -m nrpy.examples.hydro_without_hydro
python -m nrpy.examples.groovy_TOV_BSSN
python -m nrpy.examples.manga_bhah_lib
```

`tovola_neutron_star` writes `project/tovola_neutron_star/`. It sets
`CoordSystem = "SinhSpherical"`, `IDtype = "TOVola_interp"`, and
`IDCoordSystem = "Spherical"`. The generator registers both `TOVola_solve` and
`TOVola_interp`, stores TOV arrays in the initial-data persist struct, calls
`TOVola_solve(commondata, &ID_persist)` before initial-data interpolation, and
frees the persisted radius, density, pressure, mass, metric, and isotropic
radius arrays afterward. It enables checkpoint-aware initial data, matter
source support through `enable_T4munu=True`, Ricci and constraint evaluation,
nearest and volume diagnostics, RK4 Method of Lines scaffolding with an empty
RHS, curvilinear boundary infrastructure, coordinate conversion helpers, and
default checkpoint registration with `default_checkpoint_every = 2.0`.

The generated `tovola_neutron_star` target is buildable with GSL flags from
`gsl-config`:

```bash
cd project/tovola_neutron_star
make
./tovola_neutron_star
```

Its expected validation milestone is generation plus `make` and `make clean`;
configured Ubuntu and macOS CI both install GSL and exercise that build path,
but do not run the executable or check constraints. Runtime defaults
include `t_final = 1.0e-10`, so this is an initial-data and constraints-oriented
workflow rather than a long evolution.

The local helper also passes `--cuda` to this generator, but
`tovola_neutron_star.py` has no argument parser and hardcodes no CUDA path; the
extra token is ignored. That helper cell is another ordinary C build, not CUDA
evidence.

`hydro_without_hydro` writes `project/hydro_without_hydro/`. It defaults to
OpenMP and accepts `--cuda` to generate CUDA source and use `nvcc`.
TOVola requires `--floating_point_precision double` (the default) for GSL.
The parser checks precision before cleaning the project directory.

Evidence (descriptive behavior): `hydro_without_hydro.py::parser`

The default coordinate and ID choices
are `CoordSystem = "Spherical"` and `IDtype = "TOVola_interp"` with spherical
TOV initial-data coordinates. It uses `BHSHarmonicSlicing`, frozen shift, RK4,
fourth-order finite differences, outgoing radiation boundaries, checkpointing
every `2.0`, and `t_final = 7.5` from `grid_physical_size`.

This example is "hydro without hydro" because TOVola supplies matter initial
data and `enable_T4munu=True`, while the RHS evolves the spacetime through
BSSN-style `rhs_eval` and constraint paths coupled to `T4munu`; there is no
GRHD flux update in its RHS. With separate Ricci enabled, the RHS first calls
`Ricci_eval`, then `rhs_eval`, then radiation boundary conditions. The
generated target also uses `gsl-config` for C flags and libraries:

```bash
cd project/hydro_without_hydro
make
./hydro_without_hydro
```

Configured CI checks the default OpenMP path on Ubuntu and macOS by generating the
project, building it, and running `make clean`. CUDA is a source-supported
option from the example; the local helper configures a CUDA build, while no
configured route runs either executable or checks results.

### GRoovy TOV Evolution And MANGA Library Generation

`groovy_TOV_BSSN.py` writes `project/groovy_TOV_BSSN__Spherical/` by default.
It sets `CoordSystem = "Spherical"`, `IDType = "TOV"`, evolving spacetime on,
evolving temperature off, `OnePlusLog` lapse, covariant second-order gamma
driver shift, RK4, fourth-order finite differences, Kreiss-Oliger dissipation,
and `t_final = 2300.0`. The spherical setup suppresses symbolic azimuthal
derivatives only. Polar derivatives remain active on the coarse angular
grid. The finite-volume flux loop still runs in all three directions.

Evidence (descriptive behavior): `groovy_TOV_BSSN.py::CoordSystem`, `indexedexp.py::zero_out_derivatives_across_symmetry_axes` and `grhd_rhs_eval.py::register_CFunction_grhd_rhs_eval`

Importing the module leaves the project untouched. Generate in a fresh
directory to protect existing results. Generation needs no GRHayL installation.
At build time, make looks for headers in `include/ghl` and `libghl` in `lib`
under `GRHAYL_PREFIX`, defaulting to the project's `GRHayL` directory.
Use a simple path without spaces. On macOS, the dylib install name must
resolve at runtime through `@rpath` or an accessible absolute path.

Evidence (descriptive behavior): `groovy_TOV_BSSN.py::ghl_prefix`; corroboration: `groovy_TOV_BSSN.py::project_dir`

```sh
cd project/groovy_TOV_BSSN__Spherical
make GRHAYL_PREFIX=/path/to/install
./groovy_TOV_BSSN__Spherical
```

Each run starts from fresh TOVola data. The runtime central density
`initial_central_density` defaults to `1.28e-3`. TOVola and the GRHayL
hybrid EOS share `poly_eos_Gamma` and `poly_eos_K`, which default to
`2` and `100`. The driver requires double precision, evolving BSSN,
precomputed reference-metric quantities and separate Ricci evaluation.
It rejects tabulated evolution because TOVola provides a cold polytrope.
Tabulated GRoovy runs need their own consistent initial data and EOS setup.

Evidence (descriptive behavior): `groovy_TOV_BSSN.py::rho_baryon_central`, `groovy_TOV_BSSN.py::grhayl_setup_str`, `groovy_TOV_BSSN.py::evolving_temperature` and `groovy_TOV_BSSN.py::fp_type`

Startup projects the metric before limiting the initial fluid. The RK
stages use outgoing radiation for spacetime. After each stage, primitive
recovery and copy/outflow boundary conditions precede the conversion back
to conservatives, replacing temporary fluid ghost values. Nearest-point
hydro diagnostics sample the resulting state.

Evidence (descriptive behavior): `groovy_TOV_BSSN.py::post_initial`, `groovy_TOV_BSSN.py::post_RHS_string`, `groovy_TOV_BSSN.py::diagnostics_nearest` and `hybrid_EoS_TOV_initial_data.py::register_CFunction_hybrid_EoS_TOV_initial_data`

`manga_bhah_lib.py` writes `project/bhah_lib/` and must be read as library
generation. It sets `project_name = "bhah_lib"`, uses spherical coordinates,
`IDtype = "TOVola_interp"`, spherical initial-data coordinates, BSSN evolution
registration, `enable_T4munu=True`, checkpointing every `2.0`, and a custom
diagnostic set that includes Hamiltonian-constraint and metric quantities plus
`T4UU00`. It registers `TOVola_solve`, `TOVola_interp`, checkpoint/progress
helpers, grids, diagnostics, BSSN initial data, RHS, Ricci, determinant
enforcement, constraints, curvilinear boundary conditions, RK4 Method of Lines
functions, coordinate transforms, and coordinate-system wrappers.

The library split happens at Makefile generation: `exec_or_library_name` is
`libbhah_lib`, `create_lib=True`, and `register_CFunctions_bhah_lib()` provides
the library-facing C entry points. The generated project still uses GSL build flags,
but the expected product is a library, not a standalone executable run:

```bash
cd project/bhah_lib
make
```

The source's final messages say to run `./bhah_lib` and find `bhah_lib.par`, but
the Makefile call explicitly creates a library, command-line parser registration
is commented out, and no default-parfile writer is called. No executable or
generated parfile is source-backed for this workflow; treat both prints as stale
generic messaging. Claim status: stale; contradiction: CONTR-0001. See
[CONTR-0001](../contradictions.md#contr-0001). The checked-in CI workflows
contain commented-out Ubuntu and macOS commands for generating
`manga_bhah_lib` and building `project/bhah_lib`. Source and workflow evidence
therefore support generation intent and a disabled/commented CI status, not
active CI coverage.

Across these examples, GSL is the common external C build dependency because
their generated Makefiles add `$(shell gsl-config --cflags)` and
`$(shell gsl-config --libs)`. GRoovy adds GRHayL on top of GSL. The runnable
examples produce executable targets named after their project directories;
`manga_bhah_lib` produces a `libbhah_lib` library target and should be kept
separate from executable run instructions.

## Sources

- [tovola_neutron_star.py](../../nrpy/examples/tovola_neutron_star.py) - `project_name`, `CoordSystem`, `IDtype`, `IDCoordSystem`; `register_CFunction_TOVola_interp`, `register_CFunction_TOVola_solve`, `register_CFunction_initial_data`; `BHaH.read_checkpoint.register_CFunction_read_checkpoint`, `BHaH.write_checkpoint.register_CFunction_write_checkpoint`, `BHaH.Makefile_helpers.output_CFunctions_function_prototypes_and_construct_Makefile`
- [hydro_without_hydro.py](../../nrpy/examples/hydro_without_hydro.py) - `parser`, `parallelization`, `project_name`, `CoordSystem`, `IDtype`; `enable_T4munu`, `rhs_string`, `output_CFunctions_function_prototypes_and_construct_Makefile`
- [indexedexp.py](../../nrpy/indexedexp.py) - `zero_out_derivatives_across_symmetry_axes`
- [grhd_rhs_eval.py](../../nrpy/infrastructures/BHaH/GRoovy/grhd_rhs_eval.py) - `register_CFunction_grhd_rhs_eval`
- [groovy_TOV_BSSN.py](../../nrpy/examples/groovy_TOV_BSSN.py) - `project_name`, `CoordSystem`, `IDType`, `rho_baryon_central`, `grhayl_setup_str`, `evolving_temperature`, `fp_type`, `register_all_grhd_gridfunctions`, `register_CFunction_grhd_rhs_eval`, `post_initial`, `post_RHS_string`, `diagnostics_nearest`, `additional_includes`, `ghl_prefix`
- [hybrid_EoS_TOV_initial_data.py](../../nrpy/infrastructures/BHaH/GRoovy/hybrid_EoS_TOV_initial_data.py) - `register_CFunction_hybrid_EoS_TOV_initial_data`
- [manga_bhah_lib.py](../../nrpy/examples/manga_bhah_lib.py) - `project_name`, `set_of_CoordSystems`, `IDtype`; `register_CFunctions_bhah_lib`, `create_lib=True`
- [.github/workflows/main.yml](../../.github/workflows/main.yml) - `codegen-ubuntu`, `codegen-mac`
- [README.md](../../README.md) - `Prerequisites by Workflow`
- [GSL Using the Library](https://www.gnu.org/software/gsl/doc/html/usage.html) - `Compiling and Linking`

## See Also

- Validated by: [Generated Project CI](../validation/generated-project-ci.md)
- Depends on: [GRoovy GRHD Runtime](../infrastructures/bhah/groovy-grhd-runtime.md)
- Depends on: [Project Assembly, main.c, And Makefile Emission](../infrastructures/bhah/lifecycle-and-project-assembly.md)
