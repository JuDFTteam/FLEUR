# gfleur smoke tests

Light-weight, self-contained regression tests for the Green's-function
embedding executables `gfleur` / `gfleur_MPI`.

They are **not** wired into the main fleur pytest fixtures (which are built
around the `fleur`/`inpgen` binaries). Each test locates the gfleur binary,
stages a minimal input set into a temporary directory, runs it, and checks
that the whole initialisation + driver chain completes cleanly.

## Running

```
# from a build that produced the gfleur target
GFLEUR_BINARY=/path/to/build/gfleur pytest testing/gfleur -v
```

If `GFLEUR_BINARY` is unset the tests look for `<repo>/build*/gfleur`. When no
binary (or no `FleurInputSchema.xsd`) is found the tests skip, so the file is
safe to collect in a plain fleur build.

The MPI executable can be checked the same way, e.g.

```
GFLEUR_BINARY="$(pwd)/build.mpi/gfleur_MPI" pytest testing/gfleur -v
```
(run it under `mpirun` yourself for a genuine multi-rank check; the fixture
runs the binary directly, which is a single rank).

## Fixtures

* `inputfiles/2layer_film/` — two identical 1-atom Fe film layers
  (`layer1_inp.xml`, `layer2_inp.xml`), a minimal `gf_inp` (tmat mode,
  `iter = 0`) and a 3-point energy contour `gf_en`.

* `inputfiles/cu_supercell/` — a 4-atom Cu fcc supercell along (001), used by
  `test_gfprep.py`. The test converges it briefly with `fleur` and converts it with
  `gfprep` into four layers. It then checks the outputs and the accuracy of
  the conversion, and starts `gfleur` on the result. `gfprep`, `fleur` and
  `gfleur` are taken from the same build directory. Point to it with
  `GFPREP_BINARY=/path/to/build/gfprep`.

* `inputfiles/cu_film/` — a Cu(001) film of three atomic planes (RMT 1.6,
  Kmax 4.5 set by hand after inpgen), used by `test_gfprep_film.py`. The test
  converges it with `fleur`, converts it with `gfprep` into one or three
  layers with vacuum embedding planes on both sides (also with `zvac=1`), and
  compares the DOS peaks of `gfleur` at Gamma with the film eigenvalues of
  `fleur`. A surface run embeds two film planes between a bulk lead (CBS of
  `cu_supercell`) and the vacuum.

* `test_gfleur_transport.py` also starts from `cu_supercell` (ABAB stacking,
  two atomic planes per lattice period), for two MT radii: 2.35 (the
  embedding planes cut the MT spheres) and 1.6 (they do not). One period is
  cut as a single layer, and a CBS run (`&CBSMODE cbs=t`) writes the lead
  embedding potentials. The tests compare the propagating CBS states at Gamma
  with a `fleur` band run along (0,0,kz), check `spectral=f` against
  `spectral=t`, and require the transmission of one layer (`curr=-1`) and of
  a two-layer stack (`curr=3`, `curr=16`) to equal the number of open
  channels. At E=0.1 with RMT 2.35 the CBS tests are expected to fail
  (`xfail`) because of the cut spheres.

## Scope

Covered: the per-layer setup, gfprep for bulk and films (conversion
accuracy), T-matrices and Green functions with the gfprep potential, the
DOS with vacuum embedding, the CBS with the lead embedding potentials, and
the Landauer transmission. Not covered: self-consistent charge (`charge=t`),
the bias-dependent current, and MPI runs.

* `test_gfleur_noco.py` also covers spin-orbit coupling (first-variation SOC of
  the noco Hamiltonian, `l_soc="T"` with `l_noco="T"`): the Mn film with the
  moment along z (symmetry reduced to E and sigma_z, as FLEUR demands for SOC)
  reproduces the SOC splitting of a d-level pair at Gamma of the `fleur`
  eigenvalues, and sc Fe with SOC transmits every open channel. Collinear
  inputs with `l_soc="T"` (second variation) are rejected by gfprep and gfleur.

* `test_gfleur_charge.py` tests the charge mode (self-consistency): a stack of two Cu layers
  between bulk leads (fixed point from the bulk density, zero-mixing stationarity, Broyden
  convergence) and a semi-infinite Cu(001) surface (upper four planes of the 7-plane film in
  `inputfiles/cu_film7` between a shifted bulk lead and the frozen vacuum, converged with `imix=5`
  to the charges of the film; the two top layers, run on the substrate that the stack writes at a
  plane, reproduce the stack; a single surface layer is rejected). The module takes about twenty
  minutes.

  The charge test `test_charge_mpi_equals_serial` needs an MPI build: run the module with
  `GFPREP_BINARY=<serial build>/gfprep GFLEUR_BINARY=<MPI build>/gfleur_MPI GFLEUR_MPI="mpirun -np 2"`
  (the lead CBS runs always use one rank). It skips without `GFLEUR_MPI`.

* `test_gfleur_leads.py` tests leads computed by gfleur from the outer layers
  of the stack (`&LEADS left/right='bulk'`, gfprep `lead_planes_left/right`) on
  the Cu supercell of `test_gfleur_charge.py`: the lead layers and the shift
  written by gfprep and its input errors, the embedding potentials of the lead
  layers against CBS runs of the same period (two planes, and one plane with
  `d1=d2=0.5`), the transmission (also with one lead from a file), the setup
  errors of gfleur, the first charge iteration against the file workflow, and
  a Broyden SCF with frozen lead layers.

* `test_gfleur_incomm.py` checks the substrate embedding potential for an
  ad-layer of another 2D lattice (`incomm_inp`). Most tests use a synthetic
  substrate file (analytic amplitudes on a hexagonal 6x6 mesh, stored at the
  irreducible k-points) and stop gfleur after the transformation; they compare
  with the NumPy reference `tools/incomm_ref.py` (identity, 2x2 supercell with
  shift, sqrt3 R30, incommensurate, vacuum, exact k-list, Umklapp correction
  collinear and noco, symmetry check, ~30 s, need numpy and h5py). `test_writeup_film` converges
  the Cu film of `cu_film` with `fleur` and checks the potential of the film at
  its outer planes (`writeup=t`, top plane of a surface) against the film
  eigenvalues.
