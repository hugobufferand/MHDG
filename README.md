## Dependencies
This is an example to build on local PC with scotch-pastix solver and gmsh for mesh refinement.
To run the code one needs a fortran compiler, openmpi (or other MPI), BLAS, LAPACK, LAPACKE, Xt, HDF5, SCOTCH+PASTIX (or PETSc), GMSH libraries
### Debian
```zsh
sudo apt-get install gfortran openmpi-bin openmpi-common openmpi-doc libopenmpi-dev libblas-dev liblapacke-dev  liblapack-dev libxt-dev libhdf5-serial-dev 
```
Then install [SCOTCH](https://gitlab.inria.fr/scotch/scotch) [Pastix](https://solverstack.gitlabpages.inria.fr/pastix/md_docs_doxygen_chapters_Pastix_MPI.html). Install int32 versions of both.
Next, install and load gmsh 4.11.1 SDK [pack](https://gmsh.info/bin/Linux/) (only tested with this gmsh version), you can also install gmsh from source code

## Building
Make sure that you specify properly the paths to needed libraries.
By defualt `arch.make` file contains instructions for local build with gfortran, OpenMPI, SCOTCH+PASTIX, GMSH libraries.
`arch.make_meso` contains instructions to build on mesocentre cluster with intel 2020 compiler. `init_vars_libs_meso.sh` is another example of environment setup
```zsh
cd lib
source Make.inc/init_vars_libs.sh
make
```

The GCC configuration in `lib/Make.inc/arch.make` discovers HDF5, dense algebra,
and the selected sparse solver through `pkg-config`. It supports both
`hdf5_fortran` metadata and the local Debian `hdf5` metadata layout. Dense algebra
uses OpenBLAS when available, otherwise the separate `blas` and `lapack` packages;
set `MHDG_BLAS_PACKAGES='blas lapack'` to retain that implementation explicitly.
Gmsh still requires `MHDG_GMSH_DIR`, with its shared library detected in `lib` or
`lib64`. Use an LP64 BLAS/LAPACK installation and real double-precision PETSc
with 32-bit indices and Fortran bindings.

For Pitagora DCGP, after installing Gmsh under `$HOME/libs/gmsh-4.14.1`, load
the dependency environment:

```bash
cd lib
source Make.inc/init_vars_libs_pitagora.sh
```

The script loads the GCC/OpenMPI modules and PETSc built with MUMPS. It exports
`MODE=parall`, `PASTIX=no`, and `PETSC=yes`; explicit `make` arguments override
these selections. The local initializer and default PaStiX selection remain
available. Clean existing objects before changing the model, execution mode,
compiler, or solver backend. Source the same environment script in runtime jobs.

For a PETSc direct solve with MUMPS, set these entries in the existing
`&LSSOLV_LST` block of `param.txt`:

```fortran
sollib = 3
kspmethd = 'KSPPREONLY'
pctype = 'PCLU'
petsc_factor_solver = 'mumps'
```

Omitting `petsc_factor_solver` retains PETSc's default factorization package.
An explicit selection requires `PCLU` and an available backend in the loaded
PETSc installation; unavailable backends stop the run instead of falling back.

## Domain decomposition (MPI runs)

The mesh is split between MPI processes either by graph partitioning of the
element connectivity with SCOTCH (recommended) or by geometric strips (the
former default, rotated by 5 degrees until a valid cut is found).

Build with SCOTCH (sequential `libscotch`, same integer size as the build):

```bash
export MHDG_SCOTCH_DIR=/path/to/scotch     # contains include/scotchf.h and lib/libscotch.a
make SCOTCH=yes
```

With `SCOTCH=yes` the graph partitioner is used by default; set
`MHDG_PARTITIONER=strips` to use the strips instead (`mpirun -x MHDG_PARTITIONER ...`
forwards it to all ranks). Without SCOTCH, or if partitioning fails, the strips
are used. Rank 0 prints the number of elements per part and of interface faces.

Each rank writes its decomposed mesh to `<mesh>_<rank>_<nprocs>.h5`; check it with
`python tools/check_domain_decomposition.py "<mesh>_*_<nprocs>.h5"`.

## Regression testing

The tracked regression harness supports external case bundles, isolated
warm/cold workflows, MPI/OpenMP layouts, and golden-reference comparison. See
the [regression test guide](regression_tests/README.md).

## Mesh generation

The machine wall outline is needed with knowing the locations of puff and pump.
Then a `.geo` file is needed to make `.msh` files using GMSH GUI.
`.geo` should be put in `test/res/geometries` folder, `.msh` files to `test/Meshes`
The refinement level for initial mesh should be of order of 1k P8 elements for a machine like TCV, then it will be automatically refined if mesh adaptivity is used.
Without mesh adaptivity typicla P8 mesh for WEST tokamak has ~15-20k elements refined at the divertor targets and at the wall in the far SOL

## Input configuration

The solver reads `param.txt` from the working directory. The four templates in
`test/` use the same input keys: `param_initial.txt` starts from a mesh at high
diffusion, `param_diffred.txt` reduces diffusion through pseudo-steady states,
`param_steady.txt` reconverges at fixed diffusion, and `param_reference.txt`
provides an adaptive steady-state example with separate particle and heat
diffusivities. Set paths and case-specific values before use.

The neutral limiter temperature source is `'ti'` (local ion temperature) or
`'fixed'` (requires `neutral_flux_limiter_tn_eV > 0`). Flux regularization and
the minimum cap flux are specified in `m^-2 s^-1`. Set
`neutral_flux_limiter_save_2d = .true.` in `SWITCH_LST` to save nodal limiter
diagnostics; this can also be used with the limiter off.

Enabled balance diagnostics require a 2D neutral-temperature model and
`bohmtypebc = 0`. `summary` reports compact content, inputs/outputs, and total
balances; `equations` reports individual equation balances; `detailed` adds
physical, discrete, and boundary-condition components. Physical wall reporting
supports Bohm, BohmPump, and BohmPuff boundaries; other physical boundaries
produce a warning.

`INPUT_LST` selects the auxiliary namelists, with paths relative to the working
directory unless absolute paths are supplied:

- `transport_model_path = 'transport_model.nml'` supplies
  `TRANSPORT_MODEL_1D_LST` when `transport_1d` is enabled. See the
  [sample](test/transport_model.nml) and
  [transport guide](src/Models/NGammaTiTe/transport_1d/README.md) for topology
  policies, particle-diffusion taper, and pinch settings.
- `impurity_model_path = 'impurity_model.nml'` supplies
  `IMPURITY_RADIATION_LST` and is required when `impurity_radiation` is enabled.
  The [sample](test/impurity_model.nml) shows the current input format. Species
  names (`'N'`, `'W'`) and non-negative concentrations are arrays, with
  concentrations expressed as fractions of electron density. Mixture settings
  and the moving-equilibrium concentration-file controls belong in this file.
- Impurity ramp (`SWITCH_LST`, pseudo-time `psdtime` runs): with
  `impurity_ramp = .true.` the run starts with `impurity_ramp_start` (default
  0.01) times the concentrations of `impurity_model.nml`. Once the diffusion
  has reached `diffmin` and converged, the concentrations step up at each
  converged level, up to the target; the run ends at the target. The steps depend
  on `impurity_ramp_mode`:
  - `'geometric'` (default): multiply by `impurity_ramp_factor` (default 2);
  - `'linear'`: add `impurity_ramp_step` (default 0.1) times the target. P_rad grows
    linearly with the concentrations, so every level adds about the same power. After
    each level converged without retry, the step is multiplied by
    `impurity_ramp_growth` (default 1.5), up to `impurity_ramp_step_max`
    (default 0.3). A retry halves the step, which then stays halved for the
    next level. When less than a quarter step would remain, the step goes straight
    to the target, if that stays within the max step. `ramp_retry`, `ramp_dt_start` and
  `adapt_before_reduce` apply to these steps as to the D steps. All species
  are scaled together. The balance summary prints the radiated power.
- dt within the levels of a D or impurity ramp (`TIME_LST`, `psdtime` runs): with
  `ramp_dt_start > 0` each level starts at that dt, which grows by `ramp_dt_growth`
  (default 4) up to `dt0`: every `ramp_dt_steps` time steps if it is > 0, else
  (default 0) after each easy step. With `ramp_dt_steps > 0` the first level starts
  at `ramp_dt_start` too. A level ends as soon as the residual reaches `tTM`, which
  can be before dt reaches `dt0`.
- dt ramp (`TIME_LST`, plain time runs such as an initialisation: `psdtime` and
  `steady` false, no `time_mode`, `tis = 1`): with `dt_ramp_start > 0` the run
  starts at dt = `dt_ramp_start`. After `dt_ramp_steps` time steps (default 20)
  dt is multiplied by `dt_ramp_factor` (default 10), the last level stopping
  exactly at `dt0`. The run ends with "dt ramp done: dt0 reached" once the `dt0`
  level has made its steps, or earlier when the time residual reaches `tTM`.
  `nts` still bounds the total number of steps. A failed step (Newton divergence or
  solver failure, or a diverged or non-finite time residual) goes back to the state
  before it. A step where Newton only reaches `nrp` iterations is kept, as it is
  without the ramp.
  It is retried with half the dt increase of its level (in log dt; at the first
  level, dt / `dt_ramp_factor`), up to `dt_ramp_max_retries` (default 5) times
  per level ("DT STEP REJECTED" in the log).

The feedback gains apply to the existing density and impurity controllers. The spelling
`feedback_propotional_gain` (and its `_xpr` counterpart) matches the reader.
For explicit physical-time modes, controllers and source schedules are independent
of magnetic evolution. Empty schedule paths retain configured constant puff,
Zeff or impurity concentrations. See the [control input guide](src/Models/control_series.md)
for the existing `target_variable` selections and required feedback target files.

The physical-time configuration is being introduced in stages. `TIME_LST` now
accepts `time_mode = 'fixed'`, `'prescribed'` or `'adaptive'`, `t_start` (default
zero), and `t_final`. Explicit modes require `steady = .false.`,
`psdtime = .false.`, and BDF1 (`tis = 1`). Fixed and prescribed modes are enabled;
adaptive execution and the reduction/growth options remain unavailable until
temporal recovery is implemented.
The existing templates retain their working legacy configuration.

For explicit modes, one equilibrium frame means fixed magnetic equilibrium and
multiple frames mean moving equilibrium; `ME` is inferred internally. Magnetic
and heating providers sample the proposed physical endpoint, interpolating when
it lies between frames. Fixed magnetic fields are rebuilt only when the mesh
changes. Runs advance to `t_final`, even when the plasma reaches a local steady
state earlier. Fixed stepping shortens the last interval when necessary.
Checkpoint classification, physical-clock restoration and output metadata are
described in the [restart guide](src/InOut/physical_restart.md).

`time_units = 'seconds'` converts namelist `dt0`, `t_start` and the final time
once during input normalization. Omitted units mean `'normalized'`, preserving
existing inputs. Equilibrium, heating and control-file timestamps remain in
seconds, independently of namelist units. Printed time values after normalization
and the existing HDF5 `Final_time` field remain in solver units.

The independent options `dt_reduce_on_failure` and `dt_grow_on_easy` default to
false. Fixed mode allows neither; prescribed mode permits failure subdivision
but no growth; adaptive mode permits both. Actual reduction and growth will be
enabled in the temporal-recovery stage. Fixed/adaptive modes require positive
`dt0`; prescribed mode takes its intervals from the equilibrium timestamps.

Without `time_mode`, legacy step-count/convergence stopping remains active.
The reader resolves this to fixed or prescribed stepping internally while
retaining the compatibility stopping rules; there is no fourth timestep mode.
Legacy `tfi` remains readable with a warning, and remains unenforced in that
mode. In explicit modes it is a deprecated alias for required `t_final`;
conflicting values are rejected. Supplying `t_final` or a nonzero `t_start`
without an explicit mode is rejected rather than silently ignored. The new
configuration adds no `max_steps` setting.

### Core boundary condition (`bcflags = 6`)

Set the `bcflags` entry of the core boundary (gmsh physical group `IN`, flag 8) to 6
to choose, in `PHYS_LST`, what is imposed on the core interface:

| Parameter | Values | Meaning |
| --- | --- | --- |
| `core_density_bc` | `'flux'` (default) / `'dirichlet'` | particle flux `part_source` [particles/s] or density `core_density` [m^-3] |
| `core_energy_bc` | `'power'` (default) / `'dirichlet'` | power `ener_source` [W] or temperatures `core_Ti`, `core_Te` [eV] |
| `core_power_ion_fraction` | 0–1, default 0.5 | share of `ener_source` given to the ions |

The flux and power are spread uniformly over the core area. The defaults reproduce
the previous behaviour. Dirichlet values are imposed weakly on the face trace; with
Dirichlet temperatures, the ion and electron energies follow the face density.
The settings are saved in `simulation_parameters/physics` of the solution files.

## Running 
The pipeline to get solution for a case without meshadaptivity and in serial is described in [demo](https://github.com/wave46/HDG_postprocess/blob/main/demos/hdg_solution_basics_neutrals.ipynb)
First, go to `test` folder, where executable is. It is convinient to create `Meshes` folder and put your mesh there.
Take the `param_initial.txt` and copy its contents to `param.txt`. Specify the magnetic-field and plasma-current filenames and the output folder. Grid dimensions and control-series lengths are inferred from HDF5; legacy dimension entries remain accepted and are ignored.
To initialize simulation one should start with high diffusion (usually arond 20m^2/s) and several small timesteps (`dt0=1e3` in adimensional values).
Run the following command
```zsh
./MHDG-NGammaTiTeNeutral-serial-2D ./Meshes/mesh_P4.msh
```
Full filenames are preferred. Legacy mesh and restart stems remain accepted;
input extensions do not change output names or mesh-adaptation filenames.
For 2D node-based equilibrium input, each file contains `Br`, `Bz`, `Bt` and
`flux` vectors in global mesh-node order, plus `psiSep`. Runtime partitions read
the same file and select their nodes through the mesh mapping; per-rank equilibrium
files are no longer used. Numbered ME files also provide `time` and `dt`.
Having first initial guess for high diffusion (in a file with shortest name, without _NR00, _000 and so on), now we can reduce diffusion to the desired values (usually around 1m^2/s). This is done automatically in the code.
One copy `param_diffred.txt` to `param.txt`. For each diffusion value a (pseudo)steady state will be achieved and then the diffusion value will be multiplied by `diffred` parameter and then a steady state for lower diffusion will be found.
Usually simulation runs until it crashes for very low diffusion, or you can specify number of (pseudo)timesteps (i.e. number of (pseudo)steady states will be found for decreasing diffusion values) with parameter `nts` (10 in the example).
Or you can also set the value of minimal desired diffusion `diffmin`.
To restart your simulation from initialization solution from previous step, run 
```zsh
./MHDG-NGammaTiTeNeutral-serial-2D ./Meshes/mesh_P4.msh /path/to/initial/solution.h5
```

Quite often the last diffusion value from previous solution is not exactly what you needed. For example, you started from 20 m^2/s, `diffred`=0.6 and you wished to have `diffmin`=0.5. 
In this case your closest diffusion value will be 0.56 m^2/s. Also it was not a "true" steady state solution, but a solution with very big timestep. 
So it's always convenient to find a base solution for your future scan for precise value of diffusion and in steady state.
Copy `param_steady.txt` to `param.txt` and rerun from soltion with closest diffusion to desired one:

```zsh
./MHDG-NGammaTiTeNeutral-serial-2D ./Meshes/mesh_P4.msh /path/to/solution/with/0.560E+00/in/name.h5
```

From now on you can conduct your scans, for example, puff scan (`puff` in parameters), various diffusions (`diff_n`, `diff_u`, `diff_e`, `diff_ee`), recycling (`R`), etc... 
Sometimes if you change parameters too much, the simulation may "crash", i.e. Newton-Raphson algorithm will not converge. 
You may then change the desired values in scan less or you can also play with minimal and maximal Newton-Raphson damping factors (dumpnr_min,dumpnr_max, dumpnr_width, dumpnr_n0).

## Postprocessing
For visualizing the results, see this [python package](https://github.com/wave46/HDG_postprocess).
