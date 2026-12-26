# AFiD-BVI

A parallel application for simulating blade-vortex interactions (BVI) using
direct numerical simulation (DNS).

AFiD-BVI is built from [AFiD](https://github.com/PhysicsofFluids/AFiD), a
highly parallel finite-difference solver for the incompressible Navier-Stokes
equations. This version couples the flow solver to a rigid immersed body
through an immersed boundary method (IBM) with a moving-least-squares (MLS)
formulation. It was developed to study the interaction of a thin cylinder
(wire) cutting through a columnar vortex tube at normal incidence, as described
in [Soriano & Ostilla-Mónico (2024)](#citing-this-work).

![A wire cutting a vortex tube in the weak vortex regime](docs/images/q_weak_vortex_ip0p25_re1000.png)

*Weak vortex regime ($Re_\Gamma = 1000$, $I_P = 0.25$, the default case of this
repository): volume rendering of $Q$ over time. Blue marks strongly positive
$Q$; the wire is the solid black object. The tube deforms and carries axial
waves but stays coherent.*

![A wire cutting a vortex tube in the strong vortex regime](docs/images/q_strong_vortex_ip0p05_re1000.png)

*Strong vortex regime ($Re_\Gamma = 1000$, $I_P = 0.05$): the same rendering.
Vorticity shed from the wire wraps around the tube, and little of the tube
remains after the wire has passed.*

Both figures are from Soriano & Ostilla-Mónico, *Phys. Rev. Fluids* **9**,
054701 (2024).

## Physical problem

The code simulates normal blade-vortex interaction: a cylinder of diameter $D$
translates at velocity $V$ through a Lamb-Oseen vortex of circulation $\Gamma$
and core radius $\sigma_0$, with the vortex axis perpendicular to the cylinder
axis. The interaction is governed by three dimensionless parameters:

- **Impact parameter**: $I_P = 2\pi\sigma_0 V / \Gamma$ — ratio of the body's
  free-stream velocity to the maximum vortex swirl velocity
- **Circulation Reynolds number**: $Re_\Gamma = \Gamma / \nu$ — set via `REN`
  in `bou.in`
- **Thickness parameter**: $T = D / \sigma_0$ — ratio of the cylinder diameter
  to the vortex core radius

Two interaction regimes are distinguished:

| Regime | Condition | Behavior |
|--------|-----------|----------|
| **Strong vortex** | $I_P < 0.08$ | Boundary layer separates and wraps around the primary vortex before impact, heavily disrupting the vortex |
| **Weak vortex** | $I_P > 0.2$ (thin bodies, $T \lesssim 1$) | Minimal boundary layer interaction; the vortex deforms and propagates axial waves but retains coherence |

## Numerical methods

The incompressible Navier-Stokes equations are discretized on a uniform,
staggered, triply periodic grid with energy-conserving second-order centered
finite differences. Time marching uses a third-order Runge-Kutta scheme for
the nonlinear terms and second-order Crank-Nicolson for the viscous terms; the
pressure-correction Poisson equation is solved directly in Fourier space
(FFTW3) with second-order modified wavenumbers. The code is parallelized with
MPI using a slab decomposition and custom all-to-all transposes.

The body is a rigid triangulated surface, read in GTS (GNU Triangulated
Surface) format, that translates at the prescribed velocity $V$; it is coupled
to the flow with a direct-forcing immersed boundary method based on a
moving-least-squares formulation (following Spandan et al., 2017). The vortex
is initialized with a Lamb-Oseen profile of circulation $\Gamma = 1$
(hardcoded in `CreateInitialConditions.F90`) and core radius $\sigma_0$ set via
`VORTR` in `bou.in`; the cylinder velocity $V$ is set via `VORTSPEED` (see the
[manual](MANUAL.md) for the full input-parameter reference).

Optional subsystems inherited from the code's heritage — random low-wavenumber
forcing for homogeneous isotropic turbulence and Lagrangian point particles —
are present but disabled in the default configuration.

## Documentation

- [MANUAL.md](MANUAL.md) — input-parameter reference, code structure, geometry
  input, output files, and run/restart instructions.
- [example/AFiD_BVI_Example.pdf](example/AFiD_BVI_Example.pdf) — a worked
  example that sets up the default case.
- [CONTRIBUTING.md](CONTRIBUTING.md) — how to report issues and contribute.

The default configuration in `bou.in` and `mlspart.in` corresponds to the
$I_P = 0.25$, $Re_\Gamma = 1000$ weak-vortex case of Soriano & Ostilla-Mónico
(2024), with a cylinder of diameter $D = 0.1$ and length $8$ on a
$624 \times 624 \times 1872$ grid. The vortex core radius is
$\sigma_0 = 0.095 = 0.95D$, so $T = D/\sigma_0 \approx 1.05$, which the paper
rounds to $T \approx 1$. The paper quotes lengths with $D \approx \sigma_0$: its
$30\sigma_0 \times 30\sigma_0 \times 90\sigma_0$ domain is the
$3 \times 3 \times 9$ box used here, which is $30D \times 30D \times 90D$.
The [manual](MANUAL.md#input-parameters-and-dimensionless-groups) maps the
paper's numbers to the inputs.

## Building

### Prerequisites

- A Fortran compiler and MPI
- HDF5 with parallel I/O and the Fortran interface (providing the `h5pfc`
  compiler wrapper)
- FFTW3
- BLAS and LAPACK (the provided Makefile links Intel MKL)

### Compiling

The provided [Makefile](Makefile) builds the executable `boutnp` with the
`h5pfc` wrapper and Intel compiler flags:

```bash
make
```

Adjust the `FC` line of the Makefile for your compiler (a GNU-based example is
included, commented out) and the `LINKSAFTER` line for your BLAS/LAPACK and
FFTW installations. On the Carya cluster of the Research Computing Data Core
(RCDC) at the University of Houston, where the code was developed, the required
environment is loaded with:

```bash
module load intel
module load FFTW
module load HDF5
```

## Running

A run directory needs the executable, the four input files (`bou.in`,
`mlspart.in`, `ppart.in`, `spos.in`), the GTS geometry named in `mlspart.in`
(`cylinder.gts` by default), and the output directories `vtkfiles/`,
`contstr/`, and `flowmov/` (all three ship with the repository). The code is
then launched with MPI, e.g.:

```bash
mpirun -np 420 ./boutnp
```

The number of MPI ranks must not exceed min(`N2M`, `N3M`/3). `job.sbatch` is a
Slurm submission template for the default grid. See the
[manual](MANUAL.md#running-a-simulation) for the produced output files and the
restart procedure.

## Citing this work

If you use this code, please cite the following:

**Primary paper:**

Soriano, S. & Ostilla-Mónico, R. "Direct numerical simulations of a cylinder
cutting a vortex." *Phys. Rev. Fluids*, **9**, 054701 (2024).
https://doi.org/10.1103/PhysRevFluids.9.054701

```bibtex
@article{PhysRevFluids.9.054701,
  title         = {Direct numerical simulations of a cylinder cutting a vortex},
  author        = {Soriano, Steven and Ostilla-M\'onico, Rodolfo},
  journal       = {Phys. Rev. Fluids},
  volume        = {9},
  issue         = {5},
  pages         = {054701},
  year          = {2024},
  month         = {May},
  publisher     = {American Physical Society},
  doi           = {10.1103/PhysRevFluids.9.054701},
  url           = {https://link.aps.org/doi/10.1103/PhysRevFluids.9.054701},
  eprint        = {2401.05034},
  archivePrefix = {arXiv}
}
```

**Base numerical code (AFiD):**

Van Der Poel, E. P., Ostilla-Mónico, R., Donners, J. & Verzicco, R. "A pencil
distributed finite difference code for strongly turbulent wall-bounded flows."
*Computers & Fluids*, **116**, 10-16 (2015).
https://doi.org/10.1016/j.compfluid.2015.04.007

**Immersed boundary method (MLS formulation):**

Spandan, V., Meschini, V., Ostilla-Mónico, R., Lohse, D., Querzoli, G.,
de Tullio, M. D. & Verzicco, R. "A parallel interaction potential approach
coupled with the immersed boundary method for fully resolved simulations of
deformable interfaces and membranes." *Journal of Computational Physics*,
**348**, 567-590 (2017). https://doi.org/10.1016/j.jcp.2017.07.036

## License and attribution

This repository is distributed under the [MIT License](LICENSE). The upstream
[AFiD](https://github.com/PhysicsofFluids/AFiD) code, from which this solver
derives, is free and unencumbered software released into the public domain by
its authors (Twente University, SURFsara, and University of Rome "Tor
Vergata").
