# AFiD-BVI Manual

This manual documents the input parameters, code structure, geometry handling, and
output files of AFiD-BVI. For the physical background and simulation results, see
[Soriano & Ostilla-Mónico, Phys. Rev. Fluids 9, 054701 (2024)](https://doi.org/10.1103/PhysRevFluids.9.054701).

Contents:

- [Input parameters and dimensionless groups](#input-parameters-and-dimensionless-groups)
- [Code structure](#code-structure)
- [Input files](#input-files)
- [Body geometry (GTS files)](#body-geometry-gts-files)
- [Output files](#output-files)
- [Running a simulation](#running-a-simulation)

## Input parameters and dimensionless groups

The vortex circulation is hardcoded as $\Gamma = 1$ in `CreateInitialConditions.F90`.
The key dimensionless groups from the paper are recovered from the input parameters
as follows:

| Dimensionless group | Formula | Input parameters |
|---------------------|---------|------------------|
| Impact parameter $I_P$ | $2\pi\sigma_0 V / \Gamma$ | `VORTR` ($\sigma_0$), `VORTSPEED` ($V$), $\Gamma = 1$ |
| Circulation Reynolds number $Re_\Gamma$ | $\Gamma / \nu$ | `REN` $= Re_\Gamma$ (since $\Gamma = 1$, $\nu = 1/$`REN`) |
| Thickness parameter $T$ | $D / \sigma_0$ | $D$ from the GTS geometry scaled by `SCLF`; `VORTR` ($\sigma_0$) |
| Cylinder Reynolds number $Re_c$ | $V D / \nu$ | $Re_c = Re_\Gamma \, I_P \, T / (2\pi)$ |

**Example (default `bou.in` and `mlspart.in`):** with `VORTR` = 0.095,
`VORTSPEED` = 0.419, `REN` = 1000, and the provided `cylinder.gts` at
`SCLF` = 10.0 (cylinder diameter $D = 0.1$, length 8.0):

- $I_P = 2\pi \times 0.095 \times 0.419 / 1.0 = 0.25$
- $Re_\Gamma = 1000$
- $T = 0.1 / 0.095 \approx 1.05$
- $Re_c = V D / \nu = 0.419 \times 0.1 \times 1000 \approx 42$

This is the $I_P = 0.25$, $Re_\Gamma = 1000$ weak-vortex-regime case of the paper.
The paper takes $D \approx \sigma_0$ ($T \approx 1$) when it quotes lengths, so
its numbers map to these inputs as follows:

| Quantity | Paper | These inputs |
|----------|-------|--------------|
| Domain | $30\sigma_0 \times 30\sigma_0 \times 90\sigma_0$ | $3 \times 3 \times 9$, which is $30D \times 30D \times 90D$ or $31.6\sigma_0 \times 31.6\sigma_0 \times 94.7\sigma_0$ |
| Travel to the vortex axis | $10\sigma_0$ | 0.9, which is $9D$ or $9.5\sigma_0$ |
| Cylinder and core sizes | $D = 0.95\sigma_0$, $T = 0.95$ | $D = 0.1$ and $\sigma_0 = 0.095$, so $\sigma_0/D = 0.95$ and $D/\sigma_0 \approx 1.05$ |
| $Re_c$ | 37.8 | $VD/\nu \approx 42$; $Re_\Gamma I_P/(2\pi) \times 0.95 = 37.8$ |
| Time stamps | $t\Gamma/D^2$ | 100 times the code time, since $\Gamma = 1$ and $D = 0.1$ |

To simulate other cases, adjust `VORTSPEED` ($V$) and `REN` ($Re_\Gamma$). For
example, for $I_P = 0.05$ at $Re_\Gamma = 1000$:
$V = I_P \Gamma / (2\pi\sigma_0) = 0.05 / (2\pi \times 0.095) = 0.0838$.
A slower cylinder also needs a longer run: at this speed it takes about 10.7 time
units to cover the 0.9 length units to the vortex axis, so the default `TMAX` =
5.0 must be raised, and `NTST` with it.

## Code structure

### Program flow

The main program is `papero` (`papero.F90`); the executable is named `boutnp`
(see the Makefile). The startup sequence is:

1. MPI initialization and work distribution (`InitializeMPI`, `mpi_workdistribution`).
2. Input parsing: `ReadInputFile` (`bou.in`), `ReadMLSInput` (`mlspart.in`),
   `ReadPpartInput` (`ppart.in`).
3. Time-scheme coefficients (`InitTimeMarchScheme`), array allocation (`InitArrays`).
4. Body setup: `tri_geo` reads the GTS geometry, scales it by `SCLF`, translates it
   by the position in `spos.in`, and builds the triangle connectivity; the initial
   body mesh is written to `vtkfiles/`.
5. Grid and pressure solver setup (`CreateGrid`, `InitPressSolv`).
6. Initial conditions: `CreateInitialConditions` (fresh start, `NREAD` = 0) or
   `ReadInitCond` (restart, `NREAD` = 1).
7. Time loop: CFL evaluation and time-step adjustment, `CalcHITRandomForce`,
   `TimeMarcher` (one full time step), periodic checks and output every `TPIN`
   time units, flow-field snapshots every `DUMPMOVIET` when `MOVIE` = 1.
8. Shutdown (`QuitRoutine`): continuation files, final statistics, `Total_time.out`.

### Time stepping (`TimeMarcher.F90`)

Each time step first advances the rigid body: every surface vertex is assigned the
prescribed velocity $(V, 0, 0)$ with $V =$ `VORTSPEED` and displaced accordingly,
after which the triangle properties and the body's grid indices are refreshed
(`convert_geo`, `calculate_area`, `findindices`). The velocity field is then
integrated over `NSST` substeps; each substep performs, in order:

1. `ExplicitTermsVX` / `ExplicitTermsVY` / `ExplicitTermsVZ` — explicit
   (advective and forcing) terms.
2. `ImplicitAndUpdateVX` / `ImplicitAndUpdateVY` / `ImplicitAndUpdateVZ` —
   Crank-Nicolson viscous terms with direction-split (approximately factored)
   periodic tridiagonal solves (`SolveTridX/Y/Z`, `PerTridiagSolve`).
3. Ghost-cell exchange of the intermediate velocity (`update_both_ghosts`).
4. If `IMLSFORC` > 0: `CalcMLSForce` and `MLSForceVelocity` — the moving
   least squares immersed-boundary forcing that imposes the body velocity on
   the fluid.
5. `CalcLocalDivergence` and `SolvePressureCorrection` — right-hand side and
   FFT-based solution of the pressure-correction Poisson equation.
6. `CorrectVelocity` and `CorrectPressure` — projection to a solenoidal field
   and pressure update.

After the substep loop, if `IMLSSTRUC` > 0, the surface loads are measured
(`calculate_normal`, `mlsStruc_closed_rigid`) and reduced across ranks, and the
integrated pressure force is appended to `fforce.out`. The point-particle
routines run only when point particles are enabled (see `ppart.in`).

`NSST` = 3 selects the standard three-substep low-storage third-order
Runge-Kutta scheme; `NSST` = 1 selects second-order Adams-Bashforth
(`InitTimeMarchScheme.F90`).

### Discretization and parallelization

- Uniform staggered grid, periodic in all three directions; energy-conserving
  second-order centered finite differences.
- Pressure Poisson equation solved directly in Fourier space (FFTW3):
  2-D FFT in x-y, a global transpose, a 1-D FFT in z, and division by the
  second-order modified wavenumbers (`InitPressSolv.F90`,
  `SolvePressureCorrection.F90`).
- MPI parallelization with a one-dimensional slab decomposition: physical-space
  arrays are distributed as z-slabs and transposed to y-slabs for the
  z-direction implicit solves and FFTs (`mpi_routines.F90`,
  `matrix_transpose.F90`, custom `MPI_ALLTOALLV` routines). The number of MPI
  ranks must not exceed min(`N2M`, `N3M`/3), because the halo is three z-planes
  deep (`lvlhalo` = 3 in `param.F90`).
- OpenMP directives exist in parts of the code but are disabled in the provided
  Makefile (`-qno-openmp`) and are not maintained; the code should be treated
  as MPI-only.

### Source file overview

| File(s) | Purpose |
|---------|---------|
| `papero.F90` | Main program: initialization, time loop, termination. |
| `param.F90` | Global modules: `param`, `local_arrays`, `stat_arrays`, `mpih`, `mpi_param`, `mls_param`, `mls_local`, `pointparticle`, `local_aux`. |
| `ReadInputFile.F90`, `ReadMLSInput.F90`, `ReadPpartInput.F90` | Parse `bou.in`, `mlspart.in`, `ppart.in`. |
| `CreateGrid.F90` | Uniform periodic grid, wrap-around index arrays, metrics. |
| `InitArrays.F90` | Allocation of flow, statistics, and forcing arrays. |
| `CreateInitialConditions.F90` | Lamb-Oseen vortex initial condition (axis along y, $\Gamma = 1$). |
| `ReadInitCond.F90`, `interp.F90` | Restart from continuation files; trilinear interpolation of the velocity when the grid has changed. |
| `InitTimeMarchScheme.F90` | Runge-Kutta / Adams-Bashforth coefficients. |
| `TimeMarcher.F90` | One time step (see above). |
| `ExplicitTermsVX/VY/VZ.F90` | Explicit advective terms plus random-force contribution. |
| `ImplicitAndUpdateVX/VY/VZ.F90`, `SolveTridX/Y/Z.F90`, `PerTridiagSolve.F90` | Crank-Nicolson viscous update via periodic (cyclic) tridiagonal solves. |
| `CalcLocalDivergence.F90`, `SolvePressureCorrection.F90`, `InitPressSolv.F90` | Pressure-correction right-hand side, 3-D FFT Poisson solve, FFTW plans and modified wavenumbers. |
| `CorrectVelocity.F90`, `CorrectPressure.F90` | Velocity projection and pressure update. |
| `CalcMaxCFL.F90`, `CheckMaxVel.F90`, `CheckDivergence.F90`, `LocateLargeDivergence.F90` | Runtime diagnostics. |
| `CalcDissipation.F90`, `StatRoutines.F90` | Dissipation monitoring (`dissipation.out`), rms statistics (`rms_vel.out`, `stafield_*.h5`). |
| `CalcVorticity.F90`, `CalcWriteQ.F90` | Vorticity; Q-criterion and enstrophy checkpoint fields. |
| `CalcHITRandomForce.F90`, `InitRandomForce.F90`, `WriteRandForcCoef.F90` | Optional random (HIT-type) forcing: generation, setup, checkpointing. |
| `tri_geo.F90`, `allocate_trigeo.F90`, `TriAuxRoutines.F90` | GTS geometry input, scaling and placement; triangle geometry helpers. |
| `CalcMLSForce.F90`, `MLSForceVelocity.F90`, `MLSAuxRoutines.F90`, `findindices.F90`, `partindicesMLS.F90`, `allocate_mls_local.F90` | Moving-least-squares immersed boundary method: shape functions, force spreading, support-domain indexing. |
| `mlsStruc_closed_rigid.F90` | Surface pressure and viscous load measurement on the (closed, rigid) body. |
| `InitPointP.F90`, `PointPartAuxRoutines.F90`, `PointPartIO.F90`, `UpdatePointParticlePosition.F90`, `partvel_explicit.F90`, `CalcMaterialDerivative.F90` | Optional point-particle subsystem. |
| `mpi_routines.F90`, `matrix_transpose.F90`, `MpiAuxRoutines.F90` | Slab decomposition, halo exchange, parallel HDF5 continuation I/O, global transposes. |
| `AuxiliaryRoutines.F90`, `HdfAuxRoutines.F90` | Allocation and serial HDF5 helpers. |
| `OpenLogs.F90`, `QuitRoutine.F90` | Log-file handling; orderly shutdown and error reporting. |
| `DumpMovieFiles.F90`, `write_to_vtk.F90` | Flow-field snapshots (`flowmov/`); body mesh + surface loads in VTK format (`vtkfiles/`). |
| `mkmov_flo.F90`, `mkmov_str.F90`, `write_3dfield.F90` | Additional writers; only `continua_str1` (body checkpoint, in `mkmov_str.F90`) is called by the current code. |
| `make_xmf.F`, `make_xmf_hit.F` | Standalone post-processing utilities that generate XDMF wrappers for the HDF5 snapshots (not linked into `boutnp`). `make_xmf_hit.F` is a legacy version with a hardcoded grid and a unit-length domain; use `make_xmf.F`. |

### Files not compiled into `boutnp`

`mlsStruc_open_rigid.F90` (load measurement for open surfaces), `upnodepos.F90`
(node motion driven by surface forces), and `um_ib.f90` (a legacy tagging-based
immersed-boundary implementation) are kept for reference but are not part of the
Makefile object list and are never called. In particular, the interaction-potential
machinery for deformable bodies (spring constants in `mlspart.in`, quartet data
structures) is inherited from the framework of Spandan et al. (2017) but is not
active: the body in AFiD-BVI is rigid and its motion is prescribed.

## Input files

All four input files below must be present in the run directory, together with
the GTS geometry file named in `mlspart.in`.

**Note on naming:** several `bou.in` labels differ from the internal Fortran
variable names; where they differ, the internal name is given in parentheses.

### `bou.in`

Read by `ReadInputFile.F90`. The file alternates label lines and value lines;
values are read in the exact order below.

Line 1 — `N1M N2M N3M NSST NWRIT NREAD`

| Parameter | Meaning |
|-----------|---------|
| `N1M`, `N2M`, `N3M` | Number of computational cells in x, y, z. The grid is uniform; the spacing is `XLEN/N1M`, etc. |
| `NSST` | Number of time substeps: 3 = third-order Runge-Kutta, 1 = second-order Adams-Bashforth. |
| `NWRIT` | Read but not used by the current code (legacy). |
| `NREAD` | 1 = restart from continuation files, 0 = start from the initial conditions generated in the code. |

Line 2 — `NTST TFRAME TPIN TMAX WALLTIMEMAX IRESET`

| Parameter | Meaning |
|-----------|---------|
| `NTST` | Maximum number of time steps (the loop counter runs from 0 to `NTST`). |
| `TFRAME` | Legacy frame-numbering interval; only used to number the outputs of the point-particle writer and of inactive movie writers. It does not affect the standard outputs. |
| `TPIN` | Time interval between runtime checks and time-series output (CFL/divergence checks, `dissipation.out`, `rms_vel.out`, body VTK output). If the time step is larger than `TPIN`, these run every step; this happens with the default inputs once dt exceeds `TPIN` = 1e-3 (`DTMAX` is 2e-3), so raise `TPIN` to reduce the number of VTK files. |
| `TMAX` | Maximum simulation time; on a restart the limit is the restart time plus `TMAX`. |
| `WALLTIMEMAX` | Maximum wall-clock time in seconds; when exceeded the run shuts down cleanly, writing continuation files. The default (1650000 s) is far longer than the 24 h limit in `job.sbatch`; set it below the scheduler limit, otherwise the job is killed without writing continuation files. |
| `IRESET` | 1 = reset the simulation clock to zero on restart (also rewinds the log files), 0 = continue the time axis. |

Line 3 — `XLEN YLEN ZLEN`

Domain lengths in x, y, z. The default 3.0 x 3.0 x 9.0 box corresponds to
(`XLEN`/`VORTR`) x (`YLEN`/`VORTR`) x (`ZLEN`/`VORTR`) ≈ 31.6 x 31.6 x 94.7
vortex core radii.

Line 4 — `REN DT RESID CFLMAX`

| Parameter | Meaning |
|-----------|---------|
| `REN` | Circulation Reynolds number $Re_\Gamma = \Gamma/\nu$. Since $\Gamma = 1$, the kinematic viscosity is $\nu = 1/$`REN`. |
| `DT` | The fixed time step when `IDTV` = 0. With `IDTV` = 1 it is replaced by the CFL-based value before the first step. |
| `RESID` | Maximum allowed velocity divergence, checked every `TPIN`; the run aborts if it is exceeded. |
| `CFLMAX` | Target CFL number used to set the time step when `IDTV` = 1. |

Line 5 — `TSTA STAREAD` (internal: `tsta`, `starea`)

| Parameter | Meaning |
|-----------|---------|
| `TSTA` | Time at which statistics collection starts. |
| `STAREAD` | 1 = read the statistics continuation files (`stafield_data.h5`, `stafield_master.h5`), 0 = start statistics from zero. The stored `Vx_rms` field is not restored by the current code (`InitStats` in `StatRoutines.F90`). |

Line 6 — `TL EPSSTAR KFMAX`

Parameters of the optional random low-wavenumber (HIT-type) forcing
(`CalcHITRandomForce.F90`), inherited from a homogeneous-isotropic-turbulence
configuration of the code: `TL` is the forcing time scale, `EPSSTAR` the
energy-injection amplitude, and `KFMAX` the highest forced wavenumber in units
of $2\pi$ (at most two modes per direction are summed). The
forcing routine runs every step, but with `EPSSTAR` = 0.0 (the default) its
amplitude is exactly zero. Leave `EPSSTAR` = 0 for blade-vortex interaction runs.

Line 7 — `IDTV DTMAX CFLLIM`

| Parameter | Meaning |
|-----------|---------|
| `IDTV` | 1 = variable time stepping (dt adjusted to `CFLMAX`), 0 = fixed time step `DT`. |
| `DTMAX` | Maximum time step allowed with variable time stepping. |
| `CFLLIM` | CFL limit for fixed-time-step runs; the run aborts if it is exceeded. |

Line 8 — `MOVIE DUMPMOVIET` (internal: `imovie`, `tmovie`)

| Parameter | Meaning |
|-----------|---------|
| `MOVIE` | 1 = write flow-field snapshots to `flowmov/`, 0 = no snapshots. |
| `DUMPMOVIET` | Time interval between snapshots. |

Line 9 — `VORTR VORTSPEED` (internal: `vortexrad`, `wirev`)

| Parameter | Meaning |
|-----------|---------|
| `VORTR` | Lamb-Oseen core radius $\sigma_0$ used by `CreateInitialConditions.F90`. |
| `VORTSPEED` | Translational velocity $V$ of the body along +x. Despite the name, this is the body (wire) velocity, not a vortex property: $I_P = 2\pi\,$`VORTR`$\,\times\,$`VORTSPEED`$/\Gamma$ with $\Gamma = 1$. |

### `mlspart.in`

Read by `ReadMLSInput.F90` (five label/value line pairs).

Line 1 — `IMLSFORC IMLSSTRUC IMLSREF PREAD`

| Parameter | Meaning |
|-----------|---------|
| `IMLSFORC` (`imlsfor`) | 1 = the immersed body forces the fluid (MLS direct forcing on). This is the switch that makes the body exist for the flow. |
| `IMLSSTRUC` (`imlsstr`) | 1 = measure the surface loads on the body once per time step, after the substep loop (`mlsStruc_closed_rigid`); required for `fforce.out` data and non-zero surface loads in the VTK output. It does not make the body deformable: the motion is always the prescribed rigid translation. |
| `IMLSREF` | Scales the MLS force-transfer coefficient by (1 - 0.75 `IMLSREF`) in `CalcMLSForce.F90`; 0 in the provided configuration. |
| `PREAD` | 1 = restore the body state from `contstr/str1_....dat` on restart, 0 = place the body from the GTS file and `spos.in`. |

Line 2 — `WCHECK FCHECK WCUB WEXP NEL`

| Parameter | Meaning |
|-----------|---------|
| `WCHECK` | 1 = verify the partition-of-unity property of the MLS shape functions at each application (aborts on failure). |
| `FCHECK` | Read but not used by the current code. |
| `WCUB`, `WEXP` | Select the MLS weight function: cubic spline (`WCUB` = 1) or exponential (`WEXP` = 1). Exactly one should be set. |
| `NEL` | Number of grid points in the MLS support: 27 (3x3x3) or 125 (5x5x5). |

Line 3 — `WCON WSCL SCLF RHOP`

| Parameter | Meaning |
|-----------|---------|
| `WCON` | Width constant of the exponential weight function. |
| `WSCL` | Half-width of the MLS weight function in each direction, in grid spacings. It must cover the support: at least 1.5 for `NEL` = 27 and 2.5 for `NEL` = 125. |
| `SCLF` | Scale factor applied to the GTS geometry: all vertex coordinates are multiplied by `SCLF` when the body is read. The body size in simulation units is therefore the GTS extent times `SCLF`. |
| `RHOP` | Read but not used by the current code (nominally the body-to-fluid density ratio; irrelevant for a body with prescribed motion). |

Line 4 — `Kelas Kbend Kvol KTotAr KLocAr KVisc CVirt`

Stiffness constants of the interaction-potential structural solver for
deformable bodies (Spandan et al., 2017). They are read but not used by any
routine compiled into `boutnp`; they are kept for compatibility with the
deformable-body framework the immersed-boundary implementation descends from.

Line 5 — `GTSFX DATFX`

| Parameter | Meaning |
|-----------|---------|
| `GTSFX` | Name of the GTS geometry file to read (default: `cylinder.gts`). |
| `DATFX` | Suffix (up to five characters) of the body checkpoint file read when `PREAD` = 1: `contstr/str1_00001_<DATFX>.dat`. The code always writes the checkpoint with the suffix `resta`, so keep the default unless you rename the file. |

### `spos.in`

A single line `x y z`, read by `tri_geo.F90`: the translation applied to the
scaled geometry, i.e. the initial body position. With the default
`0.1 1.5 4.5`, the cylinder starts at x = 0.1 and translates in +x toward the
vortex, whose axis is initialized at (x, z) = (`XLEN`/3, `ZLEN`/2) = (1.0, 4.5).

### `ppart.in`

Read by `ReadPpartInput.F90` (four label/value line pairs, in the order below);
controls an optional point-particle subsystem inherited from a bubbly-flow
configuration of the code. The particles respond to drag and fluid acceleration
and do not act back on the flow (one-way coupling). The subsystem is
disabled in the default configuration (`NPOINTPART` = 0) and was not used in
the paper.

| Parameter | Meaning |
|-----------|---------|
| `NPOINTPART` | Number of point particles; 0 disables the subsystem. |
| `TIME ON` (`timeONp`) | Simulation time at which particles are released. |
| `IRESETPART` | 1 = seed the particles at random positions in the seeding box. 0 is meant to continue from `outputdir/parthist.h5`, but the routine that reads it is never called. |
| `TOUTPPART` | Time interval between particle-data outputs. The files are numbered by time/`TFRAME`, so set `TFRAME` no larger than `TOUTPPART` or they overwrite each other. |
| `PART1/TOTAL` (`p1p2`) | Fraction of the particles that are of type 1; the rest are type 2. |
| `1/FROUDE` | Inverse Froude number (gravity scale). It enters only the two-way coupling term, which is switched off in `partvel_explicit.F90`, so it has no effect. |
| `PART1_DIAM`, `PART2_DIAM` | Particle diameters. |
| `RHO_PART1/RHO_F`, `RHO_PART2/RHO_F` | Particle-to-fluid density ratios. |
| `STOKESP1`, `STOKESP2` | Particle Stokes numbers. |
| `LX_IN/XLEN` ... `LZ_OUT/ZLEN` | Min/max corners of the particle seeding box, as fractions of the domain. |

Particle output goes to `outputdir/` and `outputdir/flowmov/`, which must exist
if the subsystem is enabled.

## Body geometry (GTS files)

The body surface is a triangulated mesh in the ASCII format of the
[GNU Triangulated Surface Library](https://gts.sourceforge.net/) (GTS):

- First line: `nv ne nf` — the numbers of vertices, edges, and faces (trailing
  tokens such as `GtsSurface GtsFace GtsEdge GtsVertex` are ignored).
- `nv` lines with the vertex coordinates `x y z`.
- `ne` lines with the two (1-based) vertex indices of each edge.
- `nf` lines with the three edge indices of each face.

`tri_geo.F90` reads the file named by `GTSFX`, multiplies all vertex
coordinates by `SCLF`, translates them by the position in `spos.in`, and
rebuilds the face-vertex connectivity. At startup the code prints the bounding
box of the body before and after scaling — use this to confirm the body size
and placement.

Provided geometries:

| File | Size (vertices/edges/faces) | Description |
|------|------------------------------|-------------|
| `cylinder.gts` | 194,402 / 583,200 / 388,800 | The wire: with `SCLF` = 10.0, a closed cylinder of diameter 0.1 and length 8.0 with its axis along z. The face count matches the paper. |
| `circularplate9000.gts` | 4,630 / 13,629 / 9,000 | A circular plate of radius 1 (before scaling) in the x-y plane, provided as an alternative example geometry. It is an open surface, while the load measurement (`IMLSSTRUC` = 1) assumes a closed one. |
| `sphere.gts` | 162 / 480 / 320 | A coarse sphere of radius 1 (before scaling), useful for quick tests. |

On restarts the connectivity is always rebuilt from the GTS file; the node
positions are taken from the GTS file and `spos.in` when `PREAD` = 0, or from
the body checkpoint `contstr/str1_00001_<DATFX>.dat` when `PREAD` = 1. Set
`PREAD` = 1 when continuing a run, otherwise the body snaps back to its initial
position.

## Output files

### Time-series log files

| File | Written | Contents |
|------|---------|----------|
| `dissipation.out` | Every `TPIN` after `TSTA` | time, mean dissipation rate, and the resolution indicator $k_{max}\eta$ (used to check grid adequacy). $k_{max}$ is computed as $\pi$`N1M`, i.e. for a unit domain length; divide the printed value by `XLEN` for other domains. |
| `rms_vel.out` | Every `TPIN` after `TSTA` | time and the square root of the volume integral of $v_x^2$, $v_y^2$, $v_z^2$, and of the squared velocity magnitude (not divided by the domain volume). |
| `fforce.out` | Every time step, **only when `IMLSSTRUC` = 1** | time and the x-direction pressure force summed over the faces with 0.3 < z < 2.7. This band is hardcoded in `TimeMarcher.F90`; with the default inputs it covers only one end of the cylinder (which spans z = 0.5 to 8.5) and not the impact point at z = 4.5. |
| `fforce_nor.out`, `viscf.out` | Never (the writes are disabled in `TimeMarcher.F90`) | Opened at startup but left empty by the current code. |
| `Total_time.out` | At the end of the run | Total wall-clock time of the run in seconds. |

### Flow-field snapshots (`flowmov/`)

When `MOVIE` = 1, `DumpMovieFiles.F90` writes `flowmov/ww_#####.h5` every
`DUMPMOVIET` time units, where `#####` is the time multiplied by 100. Each file
contains a single dataset `ww` with the vorticity magnitude on the full grid (the
velocity-snapshot blocks are disabled in the current code). The standalone
utility `make_xmf.F`, run from the run directory, generates XDMF wrappers so
these files can be opened in ParaView/VisIt. It replaces `continua_master.h5`
with its own grid file. It also reads the second value line of `bou.in` into
integers, so real entries such as `TPIN` = 1e-3 can stop it with a read error;
read that line into a real variable if this happens.

### Body output (`vtkfiles/`)

`write_to_vtk.F90` writes `vtkfiles/struc_00001_#####.vtk` at startup and every
`TPIN` time units, where `#####` is the time multiplied by 1000: the body mesh (points and triangles) with per-face load
components `Ex-For1/2/3` as cell data. The loads are non-zero only when
`IMLSSTRUC` = 1.

### Continuation (checkpoint) files

Written only at the end of a successful run (by `QuitRoutine`, and by
`continua_str1` for the body checkpoint); nothing is checkpointed during the run:

| File | Contents |
|------|----------|
| `continua_vx.h5`, `continua_vy.h5`, `continua_vz.h5`, `continua_pr.h5` | Full 3-D velocity components and pressure. |
| `continua_master.h5` | Reynolds number and grid coordinates. (Its `Pr` entry is vestigial and not meaningful — the variable is never set by this code.) |
| `continua_qvort.h5`, `continua_enst.h5` | Q-criterion in dataset `qtens` and vorticity magnitude in dataset `enst`, both at cell centers, for post-processing. Q is written as ½(‖Ω‖² − ‖S‖²), with Ω and S the rotation and strain-rate tensors; this is half the Q defined in the paper. A `continua_qvort.h5` written by a build from before commit `b628561` does not hold a valid Q and should be regenerated from the checkpoint. |
| `continua_grid.dat` | Grid dimensions and the final simulation time (plain text). |
| `continua_bcoefs.h5` | Random-forcing coefficients (needed to continue runs with `EPSSTAR` > 0). |
| `contstr/str1_00001_resta.dat` | Body node positions/velocities/accelerations (the body checkpoint; the suffix `resta` is hardcoded in `mkmov_str.F90`). |
| `stafield_data.h5`, `stafield_master.h5` | Accumulated statistics: running sums of velocity, pressure, and their squares, and the number of samples (`averaging_time`). Always written; the sums are zero if no sample was taken after `TSTA`. |

A restart run (`NREAD` = 1) needs `continua_grid.dat`, the four `continua_*.h5`
field files, and `continua_bcoefs.h5` in the run directory; add
`stafield_*.h5` when `STAREAD` = 1 and the body checkpoint when `PREAD` = 1.
Restarting onto a different grid is supported: `ReadInitCond.F90` interpolates
the velocity fields trilinearly when the grid in `bou.in` differs from the one
in `continua_grid.dat`. The new grid can have at most about twice the old
resolution in each direction, and the pressure is not interpolated but starts
from zero.

## Running a simulation

### Requirements in the run directory

- The executable `boutnp` (see the build instructions in the
  [README](README.md)).
- Input files: `bou.in`, `mlspart.in`, `ppart.in`, `spos.in` — all four are
  opened unconditionally; a missing file is a fatal error.
- The GTS geometry named in `mlspart.in` (default `cylinder.gts`).
- Output directories, which the code does **not** create by itself:
  - `vtkfiles/` — required at startup;
  - `contstr/` — required at the end of every run (the body checkpoint is
    always written);
  - `flowmov/` — required when `MOVIE` = 1;
  - `outputdir/` and `outputdir/flowmov/` — required only when point particles
    are enabled.

  The repository ships `flowmov/`, `vtkfiles/`, and `contstr/` as empty,
  tracked directories.

### Launching

The code takes no command-line arguments and is launched with `mpirun`/`srun`,
e.g.

```bash
mpirun -np 420 ./boutnp
```

`job.sbatch` is a Slurm template matching the default grid (10 nodes x 42
tasks). The number of MPI ranks must not exceed min(`N2M`, `N3M`/3): every rank
needs at least one grid plane in y and three in z, the depth of the halo. The
code itself only stops when a rank has no plane at all. Rank counts that divide
`N2M` and `N3M` evenly give the best load balance.

### Termination

The run ends cleanly, writing all continuation files, when the first of the
following is reached: `NTST` time steps, simulation time `TMAX`, or wall time
`WALLTIMEMAX`. It aborts with a message on: divergence above `RESID`, CFL above
`CFLLIM` (fixed dt), a collapsed time step, or a velocity blow-up.

### Restarting

1. Keep the continuation files listed above in the run directory.
2. Set `NREAD` = 1 (and `STAREAD` = 1 to continue statistics).
3. Set `PREAD` = 1 in `mlspart.in` so the body continues from its checkpointed
   position.
4. Leave `IRESET` = 0 to continue the time axis.
