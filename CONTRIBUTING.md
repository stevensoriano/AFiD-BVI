# Contributing to AFiD-BVI

AFiD-BVI is a research code developed for the blade-vortex interaction study of
[Soriano & Ostilla-Mónico, Phys. Rev. Fluids 9, 054701 (2024)](https://doi.org/10.1103/PhysRevFluids.9.054701).
It is maintained on a best-effort basis. Contributions that improve correctness,
documentation, or portability are welcome.

## Reporting issues

Please open a GitHub issue and include:

- Compiler and library versions (Fortran compiler, MPI, FFTW, HDF5).
- The input files used (`bou.in`, `mlspart.in`, `spos.in`, and the GTS geometry
  if it is not one of the files shipped with the repository).
- Grid size and number of MPI ranks.
- The relevant portion of the job log (the code prints diagnostics at startup
  and at regular intervals; see `papero.F90`).

## Pull requests

- Keep each pull request focused on a single change.
- Match the style of the file you are editing; do not reformat code wholesale.
- Changes that affect the numerics should come with evidence that the results
  are unchanged (or improved), e.g. divergence checks and a comparison against
  the default configuration, which corresponds to the $I_P = 0.25$,
  $Re_\Gamma = 1000$ case of the paper.
- If you add, rename, or remove an input parameter, update the parameter
  reference in [MANUAL.md](MANUAL.md) in the same pull request.
- Documentation-only improvements are welcome.

## Scope

The supported configuration is the one studied in the paper: a rigid body
(read from a GTS surface mesh) translating at constant velocity through a
Lamb-Oseen vortex in a triply periodic domain. Generic development of the
underlying flow solver belongs upstream in
[AFiD](https://github.com/PhysicsofFluids/AFiD).

## Licensing

The code is distributed under the MIT License (see [LICENSE](LICENSE)). By
submitting a contribution you agree that it may be distributed under the same
terms.
