# gfleur

`gfleur` is FLEUR's Green's-function embedding executable for layered,
film-like systems.  It initializes one FLEUR calculation for each layer and
then evaluates the embedding Green function on a shared two-dimensional
k-point mesh and energy contour.

The executable is built only when HDF5 is available.  A serial build produces
`gfleur`; an MPI build produces `gfleur_MPI`.  The `gfprep` executable is built
alongside them and prepares a layered calculation from a converged bulk
supercell or film.

## Preparing a calculation

The usual workflow is:

1. Run a converged bulk FLEUR calculation for a supercell stacked along the
   z direction, or a film calculation.
2. In a separate working directory, create `gfprep_inp` and run `gfprep`.
   See [`../prep/README.md`](../prep/README.md) for its input and output.
3. Adjust the generated `gf_inp`, provide an energy grid in `gf_en`, and run
   `gfleur` in that working directory.

`gfprep` writes the layer input files and an initial `gf_inp` template.  Its
generated HDF5 files, including `gf_pot.hdf` and `gf_cdn.hdf`, are needed for
modes that use the converted potential or perform charge self-consistency.

## Required input files

`gfleur` reads the following files from its current directory:

* `gf_inp` contains the Green's-function-specific namelists and the layer
  geometry.
* `gf_en` defines the complex energy grid.
* `<prefix><i>_inp.xml` is the normal FLEUR input for layer `i`.  With the
  default prefix, these are `layer1_inp.xml`, `layer2_inp.xml`, and so on.
  The input files must describe film geometries.
* `FleurInputSchema.xsd` and `FleurOutputSchema.xsd` must be available in the
  run directory, as for a normal FLEUR calculation.

The layer XML files are the source of the electronic-structure settings:
basis parameters, local orbitals and the exchange-correlation potential are
configured there, not in `gf_inp`.  (LDA+U is not supported by the
Green's-function kernels, spin-orbit coupling needs `l_noco="T"`, see below.)  All layers must have the same in-plane lattice, two-dimensional
k-point set, number of spin channels, and non-collinear setting.

## Minimal `gf_inp`

The following is sufficient to initialize a two-layer calculation without
self-consistency:

```fortran
&LAYERS nlayers=2 /
&MODE charge=f, dos=f, tmat=t, gmat=f /
```

`&LAYERS` is mandatory.  Its `prefix` defaults to `layer`; optional arrays
`c1`, `c2`, `d`, `dt`, and `c` describe each layer's embedding geometry.
`gfprep` generates these values.  If supplied, `d` and `dt` should agree with
the layer XML `dVac` and `dTilda`, respectively.

`&MODE` is also mandatory.  It selects the calculation type.  The most common
switches are `tmat`, `gmat`, `charge`, `dos`, and `curr`.  Charge generation
and conductance calculations require `addemb=t` in the optional `&EMB`
namelist.  Self-consistency is controlled with the optional `&SC` namelist;
for example, `iter` selects the number of iterations.  Keep `iter=0` when
only checking that a newly prepared setup initializes correctly.

## Basis of the layer Green function

The interstitial of a layer is described by plane waves of period `dt`
along z. `&BASIS napw` (default 15, one value per layer) sets their number;
thicker layers need more. With `&MODE spectral=t` (default) the Green
function is built from the eigenstates of the layer Hamiltonian. These plane
waves are an overcomplete set on the layer, so the overlap matrix becomes
ill-conditioned as `napw` grows. With `&MODE s_eps=<x>` (default 0, off),
eigenvectors of the overlap with eigenvalues below `x` times the largest one
are dropped before the eigenvalue problem is solved, e.g. `s_eps=1e-10`.

## Energy grid

`gf_en` contains records of fixed format. The first line of a record has the type
in column 1 and the number of energies right-aligned in columns 9-18. The record
type `l` lists the energies, each line has four numbers of width 10: real and
imaginary part of the energy (Htr) and of the weight (a weight of zero is
replaced by one). A three-point list is:

```text
l               3
  -0.10000   0.01000   1.00000   0.00000
   0.00000   0.01000   1.00000   0.00000
   0.10000   0.01000   1.00000   0.00000
```

The types `i` (equidistant) and `n` (equidistant, Simpson weights) take two
lines with the first and last energy, `c` takes two real energies and
generates a semicircle in the complex plane (the number of points must be
2**n-1). Records can be combined in one file.

## Embedding-potential I/O: `gf_io`

`gf_io` is an optional text file that routes two-dimensional matrices to and
from HDF5 files.  It is required when `&EMB addemb=t` is used to read
external embedding potentials.  The matrix data are stored in the referenced
`*.hdf` files; `gf_io` only identifies the file, boundary, and access mode.

For `addemb=t`, provide exactly one readable conventional embedding potential
(`mode='E'`) for each lead boundary:

* the left boundary: `region=1`, `side=1`;
* the right boundary: `region=<nlayers>`, `side=2`.

A boundary with vacuum embedding (`surface`, `vacleft`, see below) has no
lead and must not have a read handle.

The first line of `gf_io` is the number of `&IO` records.  It is followed by
one `&FILE` record for every file ID used by an `&IO` record.  For a two-layer
calculation, a minimal read-only configuration is:

```fortran
2
&IO mode='E', region=1, side=1, rw='r', id=1 /
&IO mode='E', region=2, side=2, rw='r', id=2 /

&FILE name='embpot11', energy_shift=0.0, kpts_eps=1e-5, en_eps=(1e-5,1e-5) /
&FILE name='embpotN2', energy_shift=0.0, kpts_eps=1e-5, en_eps=(1e-5,1e-5) /
```

This configuration reads `embpot11.hdf` and `embpotN2.hdf`.  The principal
`&IO` fields are:

| field | meaning |
|---|---|
| `mode` | matrix category; use `E` for a conventional embedding potential |
| `region`, `side` | layer/region and its boundary (`1` left, `2` right), matched exactly; `region=0, side=2` and `region=<nlayers+1>, side=1` are the outer planes (see below) |
| `rw` | access mode: `r` read, `w` write, or `b` read/write |
| `id` | one-based index of the associated `&FILE` record |
| `spinrot`, `theta`, `phi` | optional spin rotation applied on read |
| `shift` | optional in-plane interface translation |

`&FILE name` is a base name; `gfleur` adds the `.hdf` suffix.  `kpts_eps` and
`en_eps` control the tolerances for matching the stored k-points and complex
energy grid.  HDF5 files contain the matrix data together with their energy
grid, in-plane k-points, reciprocal vectors, and symmetry metadata.

The special first line `default` selects a two-boundary default that reads
`embpot11.hdf` (region 1, side 1) and `embpotN2.hdf` (region `<nlayers>`,
side 2).  In complex-band-structure mode (`&CBSMODE cbs=t`) the same default
writes these two files instead, so a CBS run of a bulk-like layer produces the
lead embedding potentials.  A side with vacuum embedding is left out of the
default.  The defaults are built in memory, `gf_io` itself is never modified.

Without a `gf_io` file, runs with `nlayers > 1` keep the layer T-matrices in
memory. A side with a lead from a file (`&LEADS ... ='file'`, or `addemb=t`
without `&LEADS`) reads `embpot11.hdf` (left) or `embpotN2.hdf` (right) when
there is no `gf_io`. A side with a lead computed by gfleur (`'bulk'`, see
below) or with vacuum embedding needs no handle.

The embedding potentials that the stack propagates from plane to plane are
kept in memory for the current k-point in serial runs (the size is printed to
`out`). MPI runs keep them in a shared memory window or in the temporary
files `_e_*.hdf`.

### Practical requirements for T-matrix embedding potentials

`gfleur` obtains an interface embedding potential by propagating a known lead
boundary potential through the T matrices of a stack of layers.  To produce
HDF5 embedding-potential files from such a calculation:

1. Use a multi-layer setup (`nlayers > 1`) so that layer T matrices are
   constructed.
2. Enable T-matrix work with `tmat=t` in `&MODE`.
3. Configure readable `mode='E'` `gf_io` handles for the initial left and
   right lead boundary potentials.
4. Configure writable `mode='E'` handles for every layer/interface and side
   where the propagated potential should be saved.
5. Run a calculation mode that reaches the embedding-potential propagation
   stage.

The saved embedding potential can only be reused with compatible
embedding-plane geometry, in-plane lattice, two-dimensional reciprocal-vector
basis, k-point mesh, spin treatment, and energy grid.

## Lead embedding potentials from a complex band structure

The embedding potentials of the left and right lead come from a complex band
structure (CBS) calculation of one lattice period of the lead, run as a
separate `gfleur` calculation with `nlayers=1` (one period = one layer, cut
with `gfprep ... planes_per_layer=<planes of the period>`):

```fortran
&MODE tmat=t, gmat=t /
&CBSMODE cbs=t /
&SC iter=1 /
```

together with a `gf_io` whose first line is `default`, and a `gf_en` with the
same energies as the later calculation.  The run writes `embpot11.hdf` (left
lead) and `embpotN2.hdf` (right lead), the CBS (`CBS_eigenvalues.<spin>`,
`CBS_bloch.<spin>`, or `CBS.hdf` with `hdfio=t`) and, in a serial run with
`gf_cdn.hdf` present, the `Boundary` group needed for charge calculations.
Notes:

* Use the *primitive* period as lead.  The transfer matrix of a thick period
  loses the evanescent states numerically and gives inaccurate embedding
  potentials (a four-plane Cu period gave wrong stacks, the two-plane
  period is exact).
* Layers thinner than the muffin-tin diameter (one Cu plane, 3.4 a.u.) are
  less accurate than thicker ones.
* The lead and the stack must be prepared with the same bulk calculation,
  Gmax scale and `kgrid`, and use the same `gf_en`.

## Leads computed from the outer layers: `&LEADS`

If the first (last) layer of the stack is one lattice period of the left
(right) lead, gfleur computes the embedding potential of the lead in the same
run from the T-matrix of this layer: the complex band structure of the
period, the states that decay or move away from the stack, and
`Sigma = 1/2 psi' psi^-1` at the outer plane, for every k-point and energy.
No CBS run and no lead files are needed:

```fortran
&LEADS left='bulk', right='bulk', shift_left=0.0,0.0, shift_right=0.0,0.0 /
```

| field | meaning |
|---|---|
| `left`, `right` | `'bulk'`: lead computed from layer 1 (`nlayers`); `'file'`: lead from a file (`gf_io`, or `embpot11.hdf`/`embpotN2.hdf` without `gf_io`); `'vacuum'`: vacuum embedding (`vacleft=t`/`surface=t`); `'none'`: no embedding potential on this side |
| `shift_left`, `shift_right` | in-plane translation of the period (fractional coordinates of the 2D lattice): atom positions of the period above the layer are those of the layer plus this shift. 0 for a period that repeats without shift (two planes of fcc(001)), `0.5,0.5` for one plane of fcc(001) |

Without `&LEADS` the switches of `&EMB` decide as before (`addemb=t`: leads
from files, `vacleft`/`surface`: vacuum). Both may be given if they agree.
`gfprep` with `lead_planes_left/right` cuts the lead layers and writes the
`&LEADS` line with the shifts into the `gf_inp` template, so the whole
workflow is one `gfprep` and one `gfleur` run.

Requirements and behaviour:

* `gmat=t` and `nohelpregion=t` (default). Not in CBS mode, not with
  `incomm_inp`. All layers must have the same 2D basis (same `rkmax`), which
  gfprep guarantees.
* The lead layer is computed with the same energies as the stack, so the
  "same `gf_en`" rule of the file workflow disappears. In transport
  (`curr`), the T-matrix of the stack uses the smoothed real-axis Green
  function (`real_energy`); the CBS of a separate run used `E+i eta`, the two
  differ by terms of order `eta` (for the Cu tests they agree to 1e-9).
* Charge mode: the lead layers are frozen. Their density stays the one of
  `gfprep` (zero residual in the mixing, not in the neutrality sum, its
  electron count is printed as a check: `Frozen lead layer ... electrons`).
  Their Coulomb potential is the one of `gfprep`; it gives the Coulomb
  boundary values of the active layers. Their total potential is generated
  by gfleur from this density in the first iteration and is identical in
  every iteration (it differs from the potential cut by `gfprep` by about
  1e-3, the same accuracy as the density). At least one active layer must
  remain, `totalmix` is not available.
* Lead layers of a single thin plane are less accurate than thicker ones
  (the embedding potential of a one-plane Cu(001) period differs by 2% from the
  two-plane period at the same plane, in both workflows).
* Mixed setups are possible, e.g. `left='bulk', right='file'` with a lead
  file from a CBS run of another material.

Checked on the Cu(001) supercell (`testing/gfleur/test_gfleur_leads.py`):
the embedding potential of a lead layer equals the one of a CBS run of the
same period to 1e-12 (with `shift` 0 for two planes and `0.5,0.5` for one
plane); the transmission is the number of open channels; the first charge
iteration of the device layers agrees with the file workflow to 3e-4 e per
layer.

## Transport

Transport needs `addemb=t`, `iter=1` and the leads: `&LEADS` (see above), or a `gf_io`
with two read handles for the leads, left at `region=1, side=1`, right at
`region=<nlayers>, side=2`:

```fortran
&MODE gmat=t, curr=3 /
&EMB addemb=t /
&SC iter=1 /
```

`curr=-1` (Landauer from the combined T matrix) is exact for `nlayers=1`; for
stacks it multiplies the raw layer T matrices, which loses accuracy, so use
`curr=3`, `4` or `16` (propagation of the embedding potential, `16` is the
cheapest) for `nlayers>1`.

`transcurrent` (`transcurrent.hdf` with `hdfio=t`) lists the transmission
for every k of the full 2D Brillouin zone, columns `spin, kx, ky, E, T...`.
Both edges of the grid (`k=-0.5` and `0.5`) are listed, so the conductance
`G(E)` in units of `e^2/h` is the average of `T` over the `k` points of one
energy with a weight of 1/2 for each coordinate that equals ±0.5 (a point
with both coordinates on the edge has weight 1/4).

For a perfect crystal, `T` at every k equals the number of right-moving Bloch
states of the CBS, which is a useful test.

## Vacuum embedding (films and surfaces)

A layer stack cut out of a FLEUR film by `gfprep` ends at vacuum embedding
planes. `&EMB surface=t` embeds the upper side of the last layer in the
vacuum, `vacleft=t` the lower side of layer 1. A side with vacuum embedding
needs no lead file: with the `default` `gf_io` only the remaining leads are
read, and without `gf_io` a free film (both sides vacuum) runs with
`addemb=t`. gfprep writes the `&EMB` line into the `gf_inp` template:

```fortran
&EMB addemb=T, surface=T, vacleft=T /
```

The embedding potential is diagonal in the 2D plane waves,
`Sigma_GG = 1/2 phi'/phi` at the plane, with `phi` the solution of the
planar-averaged potential beyond the plane that decays into the vacuum (or is
an outgoing wave above the vacuum level). The potential comes from
`gf_pot.hdf` (groups `vacemb_side1`, `vacemb_side2`, written by `gfprep`). The
warping of the potential beyond the plane is neglected; `zvac` in `gfprep`
moves the planes further out. With `simplevacuum=t` the potential beyond the
plane is the constant `vacuum_energy`.

The vacuum embedding is available in the `tmat`/`gmat`/`dos` modes, not in
`charge` (self-consistent surfaces) and `CBS` mode.

## Embedding potentials at the outer planes

Two write handles give the embedding potential of the whole stack at an outer
plane:

* `&IO mode='E', region=<nlayers+1>, side=1, rw='w', id=<n> /` with
  `&EMB surface=t`: the potential of the lead (or left vacuum) plus all
  layers at the top plane, seen from below. This is the substrate potential
  for an ad-layer starting at this plane. It is written for any number of
  layers (also a single layer); in charge mode it is rewritten in every
  iteration, the file then holds the last one.
* `&IO mode='E', region=0, side=2, rw='w', id=<n> /` with `&EMB writeup=t`:
  the potential of all layers plus the right lead (or vacuum, `surface=t`) at
  the plane below layer 1, seen from above (`Sigma_up` of the ad-layer
  region). `writeup` needs `gmat=t`.

A write handle at a plane between two layers (`region=r, side=1` with
`2 <= r <= nlayers`, or `side=2` with `r < nlayers`) is also read by the stack,
`rw='w'` is turned into `'b'`. Every write handle `region=r, side=1`
(`r >= 2`) also gets the Coulomb boundary data of layer `r-1`: the group
`Boundary` with its pseudo charge and its Coulomb potential at the upper plane
(serial runs with `gf_cdn.hdf`). A stack on top of this plane then runs in the
charge mode with the file as its left embedding potential
(`test_surface_split_at_a_plane`: the two top layers of a converged Cu(001)
surface, self-consistent on the potential of the lead and the layers below,
reproduce the muffin-tin charges of the full stack).

Conventions, checked on a free Cu(001) film (`test_writeup_film`):

* Both sides use the outward normal of the region they embed, so at a common
  plane `G_S^-1 = Sigma_L + Sigma_R` (no factor). The peaks of
  `-Im Tr (Sigma_L + Sigma_up)^-1` reproduce the film eigenvalues, and for a
  single layer the potential at the top plane equals the one below layer 1 of
  a mirror symmetric film (to 1e-13; split into three layers the composition
  of the T-matrices limits this to about 1e-2). The free-electron vacuum is `Sigma_GG = -1/2 sqrt(2(V-E)+|k+G|^2)`.
* The matrices are taken between normalized plane waves of the 2D cell, so
  they are intensive: a supercell description of the same plane has the same
  elements `<k+G|Sigma|k+G'>` without an area factor.
* The `kpts` dataset of every file carries the attributes `nsym`, `symop`
  (in-plane parts of `x -> symop x + symtau`, fractional), `symtau`,
  `nkmesh`/`kfull` (the Gamma-centered mesh of the k-list and whether the
  list is complete), `l_noco`, `l_soc`, `l_timerev` (time reversal holds for the
  data: always without SOC, with SOC if the k-set was reduced with it), `amat2d` (cartesian in-plane lattice vectors as columns,
  a.u.), `rkmax` (the 2D basis is `|k+G| <= rkmax`) and, for the outer planes,
  `zplane` (distance from the plane to the outermost atom plane of the region
  behind it) and, for runs with vacuum embedding, `vref` (the planar-averaged
  potential at the end of the vacuum, about the vacuum level, in the energy
  scale of the file). Files written before these attributes existed lack them.
* The energy zero is the one of the layer inputs. Substrate and ad-layer must
  share it (`gfprep vshift`, see "Charge mode"). With `vref` in both runs the
  transformation prints both and a note if they differ by more than 1 mHtr.

## Ad-layers with another lattice (`incomm_inp`)

The embedding potential of a substrate at the plane `S` is mapped onto layer 1
of a stack whose 2D lattice differs from the substrate lattice (an ad-layer
that is incommensurate, rotated or a supercell). The substrate couples the
plane wave `p` to `p+u`, `u` a substrate reciprocal vector, with the
amplitudes `sigma_u(p) = <p+u|Sigma|p>`. In the ad-layer basis `kappa+G`,

```
Sigma0(G_i,G_j) = exp(-i u.d) sigma_u((kappa+G_j) M)   if u = (G_i-G_j) M is integer, else 0,
```

with `M` the map of ad-layer to substrate fractional coordinates and `d` the
lateral shift of the substrate. For an incommensurate ad-layer only `u=0`
survives (`Sigma0` is diagonal: the registry average); for a supercell the
common vectors `Lambda_c` are exact. The remaining Umklapp couplings to
`kappa+u+G` can be folded back (Loewdin partitioning with
`G_S^-1 = Sigma_L + Sigma_R`):

```
Sigma_eff = Sigma0 - Delta_0Q [D_Q + Delta_QQ]^-1 Delta_Q0,   D_u = Sigma0(kappa+u) + Sigma_up(kappa+u),
```

`Sigma_up` the embedding potential of the ad-layer region at the Bloch vectors
`kappa+u`, `Delta` the substrate couplings between the blocks.

The transformation runs in `gf_init` of the ad-layer run when `incomm_inp`
exists (serial, rank 0). The amplitudes are tabulated on the substrate k-mesh,
unfolded with the symmetry operations and time reversal of the substrate file,
and interpolated in `p` (4x4 Lagrange; exact on mesh points). For a k-list
that is not a mesh (`write_ksub`) only exact lookups are done.

### Workflow

1. Substrate: lead CBS (`embpot11.hdf`), surface stack from `gfprep` of a
   film (`zmirror=f`, thin last layer, see `prep/README.md`), self-consistent
   with `charge=t, surface=t`. One more run with the converged potential and a
   write handle for `region=<nlayers+1>, side=1` writes the substrate file,
   e.g. `embpotS.hdf`. Use the energy grid of the ad-layer run and a k-mesh
   (symmetry-reduced or `kfull=t`).
2. Ad-layer region: `gfprep` of a film of the ad-layer (plus, if wanted,
   substrate planes with the ad-layer cell) so that the plane below layer 1
   is `S`. The printed `zplane` values of both files give the distance of the
   ad-layer atoms from the substrate atoms.
3. `incomm_inp` with `order='0'` and the default `gf_io` (`region=1, side=1`
   reads `outfile`) in the ad-layer directory: every gfleur run maps the
   substrate potential first, then uses it. `stop_after=t` only writes it.
4. Umklapp correction (incommensurate; collinear or noco):
   * `write_kaux=t` writes `kpts_aux` (the vectors `kappa+u` reduced to the
     ad-layer zone) and `kaux_map`, and stops;
   * auxiliary run: `gfprep` of the ad-layer with `kptsfile='kpts_aux'`, gfleur
     with `&EMB surface=t, vacleft=t, writeup=t` and a write handle for
     `region=0, side=2` (`upfile`);
   * `incomm_inp` with `order='2'`, `'3'` or `'full'` and `upfile`.
5. Self-consistency: charge iterations of the ad-layer with the transformed
   potential (the substrate run of step 1 writes the Coulomb boundary data,
   the transformation keeps their star `G=0`); `Sigma_up` changes slowly,
   repeat step 4 every few cycles until the DOS and the charge change less
   than the tolerance.

### `&INCOMM` in `incomm_inp`

| parameter | default | meaning |
|---|---|---|
| `subfile` | – | substrate embedding potential (base name, `.hdf` added) |
| `outfile` | `'embpot11'` | output, read as `region=1, side=1` |
| `theta` | 0 | rotation (degrees) of the substrate lattice in the cartesian frame of the ad-layer; a noco/SOC substrate is rotated in spin space as well |
| `asub` | from file | substrate `amat2d` (columns, a.u., before the rotation) for files without metadata |
| `shift` | 0,0 | lateral shift `d` of the substrate (cartesian, a.u.); only enters with common vectors `Lambda_c` |
| `order` | `'0'` | `'0'`: `Sigma0`; `'2'`, `'3'`: Umklapp correction to this order; `'full'`: the linear system |
| `nshell` | 1 | shells of substrate vectors `u` in the correction |
| `upfile` | – | `Sigma_up` at the points of `kpts_aux` (order > 0) |
| `interp` | `'cubic'` | `'cubic'`, `'linear'`, `'exact'` (error unless `p` is a stored point) |
| `extrap` | `'none'` | `'vac'`: amplitudes beyond the substrate cutoff from the free-electron form `-1/2 sqrt(p^2+2(vvac-E))` (`u=0`), 0 otherwise |
| `vvac` | 0 | vacuum level of `extrap='vac'` |
| `write_ksub` | F | write `kpts_sub`, the substrate k-points `[(kappa+G)M]` for exact lookups, and stop |
| `write_kaux` | F | write `kpts_aux` and `kaux_map` and stop |
| `eps_comm` | 1e-6 | tolerance of the test for common vectors |
| `eps_energy` | 1e-5 | tolerance of the energy match with the substrate file |
| `stop_after` | F | end the run after writing `outfile` |

The k-set of the ad-layer must not use operations that are no symmetry of
the substrate: every in-plane rotation of the ad-layer must be one of the
substrate (rotated by `theta`), with common vectors also the translations
(including `shift`). The run stops otherwise (`zmirror=f` and fewer operations
in the ad-layer `sym.xml`, or a full k-mesh). The Coulomb boundary data of the
substrate file (`Boundary`, `CoulBoundary`) are copied with the 2D star
`G=0` only.

### Checks on real data

* Unfolding: `Sigma_up` of a Cu(001) film from the symmetry-reduced 4x4 mesh
  (C4v and time reversal), unfolded onto the full mesh, equals a direct run on
  the full mesh (`test_unfold_film`).
* Supercell (manual check, 2026-11-26): the 1x1 `Sigma_up` of the Cu(001) film
  transformed into a sqrt2 x sqrt2 R45 cell (inpgen shifts the origin by
  `shift=0,-a/2`) compared with a direct run of the film converged in that
  cell (same k-points, folded): `||A-B||/||B||` is 1-3% for `|k+G| >= 2.5`
  and about 1% for `|k+G| >= 3.5`, 10-17% including the propagating
  channels. The diagonal ratio is 1 (no area factor). Both films are converged
  separately (their Fermi energies differ by 2 mHtr), which limits the
  comparison. With `shift=0` the symmetry check rejects the wrong registry.

* Noco (manual check, 2026-11-26): the tutorial example (Cu(001) film on a
  Cu(001) film rotated by 45 degrees) with `l_noco=T` films, once with a
  collinear and once with a noco substrate (`kfull=t`), gives the DOS peaks of
  the collinear calculation within 0.2 mHtr for `Sigma0` and with
  `order='full'` (the noco and collinear films differ by 0.1 mHtr in E_F).

* SOC (manual check, 2026-11-26): `Sigma_up` of the Cu(001) film with noco
  and SOC on the reduced 6x6 mesh (10 points, 8 operations) unfolded onto the
  full mesh equals a `kfull=t` run to 1e-13, including the spin off-diagonal
  components (size 2e-2). Time reversal is covered by `test_soc_unfolding`
  (C3v without C2z).

### Diagnostics in `out`

Per energy and spin: the numbers of exact, cubic, linear and extrapolated
evaluations; the interpolation estimate `max|cubic-linear|/max|sigma|` (a
note recommends a denser substrate mesh or exact mode above `1e-3`); for the
correction `max ||Delta_u0||/||Sigma0||`, `||Sigma~2||`, `||Sigma~ - Sigma~2||`
(orders 3 and full), the number of near-singular `D_u` (resonances, use
`'full'`) and of couplings dropped at the cutoff. The table setup reports the
deviation of symmetry images of the substrate amplitudes (a warning signals
inconsistent `symop`/`symtau`).

### Approximations and limits

* A0: `order='0'` neglects the Umklapp coupling (registry average); the
  correction treats it to the given order with the current `Sigma_up`.
* A1: the substrate-periodic part of the potential above `S` is not in the
  ad-layer region.
* A2: the substrate does not respond to the charge of the ad-layer beyond its
  surface run (the Coulomb boundary keeps the star `G=0`).
* The correction is implemented for incommensurate cases. A noco ad-layer
  uses 2x2 spin blocks (also with a collinear substrate, whose blocks are
  diagonal) and a noco `upfile` from a noco auxiliary run. A noco substrate
  with SOC is unfolded with the operations rotating the spin (SU(2) of the
  proper part, a mirror is a pi rotation about its normal) and, if the file has
  `l_timerev`, with `sigma_u(p) = s_y sigma_u(-p-u)^T s_y`. gfprep reduces a
  SOC k-mesh with time reversal only with `soc_timerev=t` (non-magnetic
  systems). A noco substrate without SOC needs a full k-mesh. The
  transformation is serial.
* The amplitudes are interpolated in `p` on the substrate mesh; for spectra on
  the real axis use `write_ksub` and `interp='exact'`.

The old `supercell_io` converter and the p(1x1) k-list (`gf_pot.kpts.hdf`)
were removed; a supercell is one case of `incomm_inp`.

## Non-collinear magnetism

Layers with `l_noco="T"` (from a noco bulk or film via `gfprep`) are treated
in one spinor pass. The CBS, the layer and embedded DOS, the transmission
and the vacuum embedding work as for collinear layers. In the DOS files the
third spin is the off-diagonal (up-down) part; the MT DOS is given in the
local spin frame of each atom type. The charge mode runs for noco layers
(density of the local spin frames and the interstitial off-diagonal part);
for a moment along z it equals the collinear charge mode, for other
directions the first iteration is not yet rotation invariant (the MT d
charge of sc Fe differs by 0.4 e between x and z). Not supported: spin
spirals.

Spin-orbit coupling is the first-variation SOC of the noco Hamiltonian of
FLEUR (`l_soc="T"` with `l_noco="T"` in the layer inputs, per-type
`socscale` and `spav` are taken from there). The spin axis follows the
moments. FLEUR requires the symmetry operations of the input to be
compatible with it. Collinear inputs with `l_soc="T"` (second-variation SOC)
are rejected by gfprep and gfleur: set `l_noco="T"` instead.

## Charge mode (self-consistency)

`&MODE tmat=t, gmat=t, charge=t /` iterates the charge density of the layers
between two leads, or between one lead and the vacuum of a surface (serial runs,
collinear layers):

1. Prepare the leads and the stack from the same converged bulk calculation
   with `gfprep` (same `kgrid` and Gmax scale). `gfprep` writes the Fermi
   energy of the bulk and the energy contour `gf_en.charge` (semicircle of 15
   points from 1 Htr below E_F to E_F); copy it to `gf_en`.
2. Run the CBS of the lead period (see above) with this `gf_en`, with
   `gf_cdn.hdf` present: it writes `embpot11.hdf`/`embpotN2.hdf` and the
   `Boundary` group with the Coulomb potential of the leads.
3. Run the stack with `&EMB addemb=t`, the `gf_io` of the transport runs and
   e.g. `&SC iter=14, imix=7, maxiter=14, alpha=0.02 /`. `gf_cdn.hdf`
   and `gf_pot.hdf` of `gfprep` are the start density and potential.

With leads computed from the outer layers, steps 1-3 shrink to one `gfprep`
run with `lead_planes_left/right` (e.g. `planes_per_layer=2 first_plane=1
last_plane=8 lead_planes_left=2 lead_planes_right=2` for two device layers
of Cu(001)) and one `gfleur` run of its `gf_inp` with `charge=t` (see
`&LEADS`).

Each iteration prints the total charge (`Total charge neutrality`), the
l-like MT charges and the distance and step size of the mixing. The Fermi
energy is fixed by the leads, the charge is not rescaled unless a file
`qfix` exists. The Hartree response of a metallic stack has a charge-sloshing
mode that makes plain mixing diverge for `alpha` above about 0.04; use
Broyden mixing (`imix=7`) with `alpha=0.02`. (The total-charge cap
`precond=4, g0max=<q>` of the preconditioner did not improve this for Cu.)
The contour and the cylinder basis converge quickly; the in-plane k-mesh
needs `kgrid` of at least 4x4 for Cu.

**Surface (semi-infinite, lead below and vacuum above).** Prepare the stack
from the top planes of a thick film (about seven planes of Cu(001)) with
`zmirror=f` in `&GFPREP` (the layers must not be mirror symmetric in z) and
the lead from the bulk with `vshift` set to the difference of the Fermi
energies of the film and the bulk. Use the `gf_en.charge` of the stack for
the lead CBS and the stack, and `&EMB addemb=t, surface=t, vacleft=f /`. The
vacuum beyond the last embedding plane is frozen: its potential (embedding
potential) and its charge are not updated. The Coulomb problem uses the
planar field of the vacuum at the plane stored by `gfprep` (`vcfield` in
`gf_pot.hdf`) and the decay `V' = -|G_par| V` for the other components. The
stack therefore converges to a net charge equal to the electrons of the film
beyond the plane (+0.2 e for Cu(001)). Broyden mixing with `imix=7` was
unstable here; `imix=5, alpha=0.02` converges in about 25 iterations, plain
linear mixing is stable. A vacuum on the left (free film) is not supported.

## MPI

`gfleur_MPI` distributes the k-points over the ranks; with enough ranks the
layers are distributed as well. The charge mode runs in parallel: the layer
owners (the ranks of the first k-group) sum the partial densities of all
k-groups, the interstitial Coulomb potential is generated on rank 0 and the
densities are mixed there (the files are exchanged through the shared file
system, serial HDF5 is sufficient). The CBS of the leads is a serial
preparation step (one rank). A charge run on two or three ranks reproduces
the serial one. The FLEUR kernels called per layer get a communicator of
their own (`gmpi%fself`), the PEs other than rank 0 discard the XML output of
these kernels.

## Not supported

* Charge mode with a vacuum on the left (free film, `vacleft=t`), and a self-consistent
  vacuum (potential and charge beyond the last plane are frozen).
* Charge mode of a surface with a single layer between the lead and the
  vacuum (also a lead layer computed on the fly plus one layer): gfleur stops.
  The planar (`G_par = 0`) Coulomb matching uses a correction function that is
  linear only on the grid points, its derivative at the planes is not
  reliable. Stacks of several layers converge to the charges of the film; a
  single layer with the field of the vacuum gives a wrong potential (issue
  #852). Use at least two layers.
* Noco: spin spirals; the `charge` mode only reliably for moments along z.
* MPI: the CBS (lead embedding potentials) and the vacuum embedding are serial; a free film is not supported.
* Second-variation SOC (`l_soc="T"` with `l_noco="F"`).
* LDA+U and Hubbard-1 are written into the layer inputs by `gfprep` but are
  not used by the Green's-function kernels.

## Running

Run the executable from the directory containing the files above:

```sh
/path/to/gfleur
```

For an MPI build, use the launcher appropriate to the local system:

```sh
mpirun -n 4 /path/to/gfleur_MPI
```

The setup writes its main log to `out`, reports `GF-SETUP done` when layer
initialization succeeds, and creates `gf_steps.hdf` for the analytical layer
step functions.  A setup-only run with `iter=0` is a useful first check before
running computational modes that require converged layer potentials.
