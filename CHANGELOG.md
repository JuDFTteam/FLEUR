# Changes since MaX-R9.0

## Changed

- The text output file `out` was restructured. It starts with a description of the calculation (calculation type, Bravais and reciprocal matrix, atom types, all atoms with element, type and internal and Cartesian positions, basis cutoffs, XC functional, symmetry, k-points, self-consistency and parallelization settings) and has a header and a short summary (energies, Fermi energy, band gap, density distance, runtime) for each iteration. Sections start with `## Title`, values are written as `key ..... : value  unit`, so the file reads well as plain text and as markdown. The lines that scripts commonly search for (`total energy=`, `free energy=`, `distance of charge densities`) are unchanged. The charges, magnetic moments, orbital moments, hyperfine and EFG output are written as tables with a `###` heading per block; the per-shell core tables, the energy-parameter updates, the Fermi-energy search details, the force components per spin and the hybrid mixed-basis details are only written at `detailed`. In the force output the typo "No new postions" was corrected. The results of the force theorems (MAE, DMI, Jij, spin-spiral dispersion) are now also written to `out` as tables, with a section per loop; k-point eigenvalues remain only in `out.xml`.
- The amount of information in `out` is controlled by the new attribute `verbosity` of the `<output>` element in `inp.xml` (`minimal`, `normal` (default), `detailed`, `debug`) and by the command line option `-verbose <level>`, which overrides it. Debug output that was written on every run (multipole moments, lattice harmonics, symmetry multiplication tables, nearest-neighbour shifts, radial-function tables, k-point eigenvalues, the Fermi-energy search, the spin-orbit matrices, the density-potential integrals) is only written at `detailed` or `debug`. `-verbose debug` also switches on the continuity checks of the potential (`vchk`). `-minimalOutput` now also sets the level `minimal`.
- `configure.sh` points to fleur-install, the recommended way to install FLEUR, on its first run. Run from a terminal, it stops after the message; run it again to configure. The message is kept in `.configure_message` in the source directory, whose presence suppresses it. fleur-install creates this file before it calls `configure.sh`.

## Removed

- The `inpgen` input generator and its build target have been removed (`src/tools/inpgen2`), including the optional kplib interface that only it used.

# Changes in FLEUR MaX-R9.0

This list covers the major changes since MaX-R8.1. It is not complete: many smaller bugfixes are not listed here. Please see the documentation, the commit messages and the issues for details, and always use the newest FLEUR version.

## Features

- **Wannier functions (wannierlib).** FLEUR calls Wannier90 as a library, configured from a `<wannierlib>` block in `inp.xml`. No `.amn`/`.mmn`/`.eig` files and no separate `wannier90.x` run are needed.
  - Operators in the Wannier gauge: Hamiltonian, position, spin, orbital moment, spin-orbit coupling, exchange field and exchange torque. Each can be written in the Bloch basis, in real space (Wannier90/FLEUR `hr` format) or interpolated.
  - The B, C and F pair tensors for the modern theory of orbital magnetisation.
  - Wannier interpolation of bands, velocities and operators on user-defined k-point domains, and ballistic conductance (`<transport>`).
  - The old Wannier code (`<wannier>` input, `src/fleur/wannier`) has been removed.
- **Meta-GGA functionals** (for example SCAN) through libxc. An auxiliary GGA (`<AuxGGA>`) is used to generate the radial basis functions.
- **APW+lo** works again, now built on the unified radial basis. It supports collinear, non-collinear and spin-spiral calculations, SOC in first and second variation, DFT+U and forces. Input: `<lo type="APW" .../>` and `atomicCutoffs@lmaxAPW`.
- **Relativistic local orbitals** for SOC in the first variation.
- **DFPT:**
  - electron-phonon matrix elements, including films
  - phonons for coplanar non-collinear magnetism
  - −q Sternheimer solution for noco and SOC (`-dfpt_minusq`)
  - work on electric-field and magnetic-field perturbations (Born effective charges, polar materials, `l_bfield`)
  - phonon interpolation along labelled q-paths
  - output collected in a few HDF5 files (`dfpt_cdn.hdf`, `dynmat.hdf`)
  - The input element `<juPhon>` has been replaced by `<dfpt>`, and `inpgen -dfpt` writes the DFPT input.
  - DFPT is still an experimental feature.
- **Band-resolved local density matrix** (`<bandDOS><densityMatrix .../>`): for every state, k-point and selected atom, the full local density matrix is stored in `banddos.hdf`. m-, j- or t2g/eg-resolved weights and similar projections can then be computed in a few lines of Python.
- **Mössbauer parameters** (`<moessbauerParams>`): isomer shift, electric field gradient and hyperfine fields, including the valence contributions.
- **Core-level spectroscopy** (`<xas>`, `<rixs>`): first independent-particle implementation of XAS and RIXS. Experimental.
- **Mixing:** a saddle-point-free Anderson mixer (`imix="AndersonSF"`).
- **Forces** are now evaluated only in iterations whose charge distance is below `minDistance`, and in the last iteration. Before, they were evaluated in every iteration.
- **Eigensolver:** a new LAPACK divide-and-conquer solver (`lapack_stable`) is now the default LAPACK solver. The previous one is available as `lapack_fast`, and `-diag lapack` selects `lapack_stable`.

## Performance and GPU

- GPU (OpenACC/NVHPC) builds:
  - DFPT now runs on the GPU.
  - batched cuFFT band loop in `pwden`
  - cuSOLVER for the standard eigenproblem, so the SOC second variation runs on the GPU
  - more data kept on the device
  - fixes for GPU forces, LDA+V, hybrid films and the eigensolver interfaces
- Faster muffin-tin density matrix, muffin-tin Hamiltonian setup, SOC matrix elements and force coefficients, mostly through ZGEMM contractions and better OpenMP.
- `-abcoeff_store` caches the matching coefficients.

## Notable bugfixes

- Orientation of the SOC quantization axis in the second variation (sign of phi).
- Orbital moments with several MPI processes.
- Symmetry handling in films, including nonsymmorphic films, and missing symmetry checks for SOC.
- Symmetrisation of the spin off-diagonal density in noco+SOC calculations.
- Forces:
  - LO-LO term
  - core-tail forces at force level 1
  - near-nucleus treatment of the A3/A8 terms
  - SOC force terms
  - NaN and wrong steps in the CG relaxation
- GGA and meta-GGA with libxc: stability of the gradient terms. Muffin-tin gradients for `l_mtNocoPot=T`.
- Vacuum: star phases and multiplicities in the density, the mixing metric and the film Kerker preconditioner. G=0 Coulomb sum in films (#844).
- Jij force theorem: real-space Fourier transform.
- DOS: off-diagonal weights and MPI collection.
- Hybrid functionals: the mixed product basis is generated only once per run.
- MPI: hangs and heap corruption in the error-message path; missing BLACS frees; a missing parallel eigensolver is reported instead of hanging.
- Memory leak of OpenMP-private arrays in `pwden` with ifx (#843).
- Segfault of `-xmlXPath` when the path has no match.

## Configure, build and usage

- The input file version is now `fleurInputVersion="0.40"`. Older `inp.xml` files can still be read.
- LLVM flang (version 20 or newer) is supported. The CI now also covers gfortran 16, ifx and NVHPC 26.5.
- One `fleur` CMake target. MPI builds still produce `fleur_MPI`.
- `configure.sh` stops early if the compiler fails with the given flags, and exits with a non-zero status on failure. `FFLAGS` from the environment are used.
- New command-line option `-features`: the build features of the executable as JSON.
- `runlog.json` records why the SCF loop stopped: converged, maximum number of iterations, walltime or stop file.
- `inpgen3` has been removed. The old XML input reader and other unused code have been removed.
- EasyBuild recipes are in `packaging/easybuild`. The fleurbox container image is rebuilt automatically from the release branch.
