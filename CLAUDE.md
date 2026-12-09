# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## General Rules (User generated)

- do not state in commit messages that CLAUDE is a co-author
- ask the user before doing a commit
- commit messages should be <300 words
- code comments should be short and not include references to previous code versions

## Building

FLEUR uses CMake via a `configure.sh` wrapper:

```bash
# Standard build (creates ./build/ directory)
./configure.sh

# Build with a label (creates ./build.<label>/)
./configure.sh <label>

# Debug build
./configure.sh -debug

# After configure, build from the build directory
cd build && make -j
```

The configure script auto-detects compilers (GFortran, Intel OneAPI, NVHPC) and optional dependencies (MPI, HDF5, ELSI, ELPA, libxc, ScaLAPACK). CMake configuration output goes to `configure.out`. All configure flags: `./configure.sh -h`.

### Double-precision compilation

FLEUR source code uses plain, undecorated `real` declarations throughout (not explicit `real(kind=dp)` typing). Double precision is enforced by a compiler flag chosen per-compiler in `cmake/tests/test_precision.cmake`, applied per-target (not via global `CMAKE_Fortran_FLAGS`). A normal FLEUR build always applies this flag — do not assume plain `real` means single precision when reading source.

## Running Tests

Tests use pytest and require a built FLEUR. The easiest way from the build directory:

```bash
./run_tests.sh                        # all tests
./run_tests.sh -k <substring>         # tests matching name substring
./run_tests.sh -m <marker>            # tests with a specific marker
./run_tests.sh -x                     # stop at first failure
./run_tests.sh testing/tests/parameterized/test_basic.py # single file
./run_tests.sh -k CuBulk               # one case from tests.md
```

Alternatively, from `testing/` with a non-default build dir:

```bash
cd testing
pytest --build_dir=../build.123
pytest tests/parameterized/test_basic.py --build_dir=../build
```

Common test markers: `bulk`, `film`, `collinear`, `non_collinear`, `soc`, `noco`, `forces`, `hybrid`, `dfpt`, `greensfunction`, `fast`, `slow`, `very_slow`, `spinspiral`, `lo`, `ldau`, `xml`, `mpi`, `serial`.

The build step generates `pytest_incl.py` in the build dir with marker exclusions based on which libraries were linked (e.g., libxc/ELPA tests auto-skipped if those weren't built). Failed test directories are preserved in `build/Testing/failed_test_results/`.

Set `juDFT_PYTHON` to override the Python interpreter used by `run_tests.sh`.

## Coding Conventions (Fortran)

- **Indentation:** 3 spaces (no tabs)
- **Module naming:** prefix with `m_` (e.g., `m_sorad`, `m_types_fleur`)
- **File/module correspondence:** one module per file, names must match
- **Every module:** starts with `implicit none` and `private`, and lists its exports in `public` statements. Re-exporting facades (`m_juDFT`, `m_xmloutput`, `m_hdf_tools`) list the re-exported names too
- **USE placement:** all `USE` statements go into the module (or program) head, never into contained procedures; only interface bodies may have their own `USE`
- **Import from the defining module:** e.g. `USE m_types_atoms` for `t_atoms`; the aggregators `m_types` and `m_types_setup` were removed (issue #795), `m_types_fleurinput` only exports `t_fleurinput`
- **Error handling:** use `judft_error()`, `judft_warn()`, `judft_end()` — never `stop`
- **Array arguments:** use shape-assumed `real, intent(in) :: x(:,:)` or allocatable arrays; avoid explicit-size `real, intent(in) :: x(n,m)` which allows unsafe rank/size reinterpretation
- **No file I/O outside `io/`:** files are not substitutes for common blocks or status variables
- **OpenMP private allocatables:** deallocate every `PRIVATE`/`FIRSTPRIVATE` allocatable inside the region before `!$OMP END PARALLEL` / `END PARALLEL DO`, and in a `PARALLEL DO` at the end of each iteration. This includes allocatable components of private derived types, e.g. `t_fftGrid%grid`, and arrays allocated by called routines through `intent(out)`. ifx with `-fiopenmp` neither deallocates nor finalizes private copies at the end of the region, while gfortran does. A missing deallocation therefore leaks memory on every call with ifx only, even with one thread (see `edfb9a40f` in `local_ham`, and issue #843 for `pwden` after `f20aef703`).

Pre-commit hooks (`.pre-commit-config.yaml`) enforce several of these rules; `check-use-placement` moves `USE` statements itself. Install them with:

```bash
pre-commit install
```

For Fortran static analysis, `fortitude` is configured via `fortitude.toml` at the repo root (`fix = true`, line-length 192, ignores C003/C121/C131). Because of `fix = true`, a plain `fortitude check` rewrites the files in place, including lines a change did not touch:

```bash
fortitude check --no-fix src/  # check only, files stay unchanged
fortitude check src/           # check and auto-fix (fix = true)
```

## inpgen

`src/tools/inpgen2/` builds the `inpgen` binary (the CMake target is named `inpgen2` but its output is renamed to `inpgen`). Note that `src/libraries/fleurinput/CMakeLists.txt` compiles four k-point sources (`tetcon.f90`, `triang.f`, `bravais.f90`, `brzone2.f90`) directly out of `src/tools/inpgen2/kpoints/`, so the core `fleurinput` library has a source-level dependency on this tool's tree.

## Environment Variables

- `juDFT_MPI` — Custom MPI command template (use `{mpi_procs}` as placeholder)
- `juDFT_NPROCS` — Override number of MPI processes for tests
- `juDFT_PYTHON` — Override the Python interpreter used by `run_tests.sh`
- `juDFT_ARGS` — Extra command-line arguments passed to FLEUR

## Writing Tests

Test helpers are fixtures in `testing/conftest.py`. `out.xml` is validated against `src/fleur/io/xml/FleurOutputSchema.xsd`; `inp.xml` against `FleurInputSchema.xsd` in the same directory.

## User Documentation

A user-visible change (new or changed `inp.xml` input, new output in `out.xml`, files or HDF5, new command-line option) is not finished without user documentation. Before calling such work done, propose the documentation and follow the `fleur-docs` skill (`.claude/skills/fleur-docs/`). The skill writes theory, howto and reference pages and a tutorial notebook (`tutorial/`) for the www.flapw.de repo, the single source of the FLEUR documentation, and delivers them as one MR into its `develop` branch. Do not put user documentation into this repo's `docs/`; existing files there are drafts to be moved to the site.

## Git Workflow

- `develop` — default branch; small changes and bugfixes go here directly
- `stable` — snapshots of develop considered stable (no direct commits)
- Feature branches — for larger developments; merge `develop` frequently
- CI pipeline on GitLab (`iffgit.fz-juelich.de/fleur/fleur`) must pass before merging; check `.gitlab-ci.yml` for pipeline details
- Bugs in the `release` branch require a dedicated bugfix branch + merge request into `release`, then merge the fix back into `develop`
