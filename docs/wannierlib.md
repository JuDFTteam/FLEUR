# wannierlib in FLEUR

`wannierlib` runs Wannier90 as a **library** inside FLEUR. There is no `seedname.win` and no
separate `wannier90.x` call: FLEUR builds the overlaps and projections, hands them to
Wannier90 through its module API, and post-processes the resulting gauge in the same
execution. Everything is driven from `inp.xml`.

Companion documents:
- `src/fleur/wannierlib/README.md` — how the pipeline is put together.
- `src/fleur/matrixelements/README.md` — how to add an operator.

## 0. Before you start

**Wannier90 with the module API.** Library mode needs the `w90_library` module API
(`CPP_WANNLIB_API`). Without it FLEUR still compiles, but `<wannierlib>` is unavailable.
If no suitable Wannier90 is found, `-wannier TRUE` builds the `external/wannier90`
submodule along with FLEUR:

```bash
./configure.sh -libxc TRUE -wannier TRUE -hdf5 TRUE -l wannlib
cd build.wannlib && make -j16
```

**The wannierisation mesh must cover the full zone**, gamma-centred and with symmetry off,
because the neighbour shell **b** is otherwise incomplete:

```bash
inpgen -inp.xml -kpt "wann8#gamma@grid=8,8,8" -noKsym
```

Then point `<kPointListSelection listName="wann8"/>` at that list. The SCF itself may keep
using the symmetry-reduced mesh.

**Choose a rank count that divides the number of k-points.** FLEUR prints the counts that
do (`Most efficient MPI parallelization for:`), and a count that does not is slower rather
than forbidden — but it has been measured to **hang** on one k-point instead of reporting
anything: with 16 ranks, 1000 and 2744 k-points hang while 512, 1728 and 4096 finish.

**Numbers in `inp.xml` are plain decimals.** FLEUR's expression parser reads digits, one
decimal point and a leading sign, and stops at anything else, so `1.0e-10` fails with
`Error in expression: Unknown character string found`. Write `0.0000000001`. (`10^-10` fails
too: the parser rejects an operator following an operator.)

**Working examples** live in `testing/inputfiles/wannier/` — fifteen cases covering
collinear, non-collinear, SOC, interpolation and the operator exports. Starting from one of
those and changing the structure is the shortest path in.

## 1. Where to put input in `inp.xml`

`wannierlib` is configured in two places:

1. Global workflow controls in `/fleurInput/output/wannierlib`
2. Projection descriptors per species in `/fleurInput/atomSpecies/species/wannierproj`

## 2. The `<wannierlib>` block

### 2.1 Structure

Only `<bands>` is required; every other sub-block is optional and independent.

```xml
<output>
  <wannierlib wannierize="T">
    <bands numBands="36" minBand="7" maxBand="42"/>

    <disentanglement disWinMin="0.097" disWinMax="2.670"
                     disFrozMin="0.097" disFrozMax="0.661"
                     disNumIter="3000" disConvTol="0.00001" disMixRatio="0.5"/>

    <wannierization numIter="3000" convTol="0.00001"/>

    <operators>
      <hamiltonian rs="T" ki="T"/>
      <spin        rs="T"/>
    </operators>

    <interpolation useWsDistance="F">
      <domain listName="path-2"/>
    </interpolation>

    <export>
      <wannier90 on="T"/>
    </export>

    <transport axis="z" energyMin="0.097" energyMax="0.317"/>
  </wannierlib>
</output>
```

### 2.2 `<wannierlib>` itself

| attribute | default | meaning |
|---|---|---|
| `wannierize` | `F` | run the wannierisation |

### 2.3 `<bands>` — which states enter

| attribute | default | |
|---|---|---|
| `numBands` | `0` | how many states are wannierised |
| `minBand` | `0` | first state |
| `maxBand` | `0` | last state |

Resolved in `init_wannierlib`:

- `minBand == 0` becomes `atoms%nlotot + 1` (collinear) or `2*atoms%nlotot + 1` (noco or SOC).
- `maxBand == 0` with `numBands > 0` gives `maxBand = minBand + numBands - 1`.
- `numBands == 0` with both bounds set gives `numBands = maxBand - minBand + 1`.
- All three set and inconsistent: FLEUR aborts.

`minBand` is worth measuring rather than guessing: it is the first band whose maximum over
the whole mesh enters the window, which is what excludes the semicore.

### 2.4 `<disentanglement>` — only when `numBands > num_wann`

| attribute | required | default | |
|---|---|---|---|
| `disFrozMax` | **yes** | | top of the frozen window |
| `disNumIter` | **yes** | | disentanglement iterations |
| `disConvTol` | **yes** | | convergence threshold |
| `disMixRatio` | **yes** | | mixing |
| `disConvWindow` | no | | iterations the change must stay below `disConvTol` |
| `disWinMin` | no | derived | bottom of the outer window |
| `disWinMax` | no | derived | top of the outer window |
| `disFrozMin` | no | `disWinMin` | bottom of the frozen window |
| `disFrozProj` | no | `F` | freeze by projectability instead of by energy |
| `disProjMin` | no | `0.01` | |
| `disProjMax` | no | `0.95` | |

All energies are in **Hartree**, like the rest of `inp.xml`.

> **Leaving the outer window out is supported.** `disWinMin`, `disWinMax` and `disFrozMin`
> are derived from the range the selected bands span on the wannierisation mesh, which is
> what Wannier90 itself falls back to and the only definition that cannot cut the manifold.
> Nothing is derived when `numBands` equals the number of Wannier functions: there is no
> subspace to choose and no window to state. If the range does come out empty the run stops
> and writes what it scanned into the `out` file.

Measure the outer window **on the wannierisation mesh**, not on the SCF one. The SCF mesh
need not contain Gamma, so its minimum comes out above the true one; states then fall
outside the window at some k and Wannier90 drops them without a word.

### 2.5 `<wannierization>` — the spread minimisation

| attribute | required | |
|---|---|---|
| `numIter` | **yes** | MLWF iterations |
| `convTol` | **yes** | convergence threshold |

`numIter="0"` skips the minimisation and keeps the projection gauge: the Wannier functions
are then the trial orbitals themselves, orthonormalised. That is a real choice, not a
degenerate case — the minimisation converges to maximally localised functions whatever it
starts from, so the initial projections only decide the gauge when it is switched off.

`kmeshTol` is the tolerance Wannier90 groups the b-vectors into shells with, and checks the
completeness relation with. Its own value is `1e-6`. A wannierisation runs on a uniform
full-zone mesh, so when the shells come out wrong the lattice is the first suspect rather
than the mesh: a slightly distorted cell splits one shell into several, or misses Eq. (B1),
and the run stops in `kmesh_get` with nothing left to turn. The mesh itself is checked
nowhere, so a selected k-list that is not the grid `mp_grid` describes lands here too.
Loosening this gets past that, and it is not free, because the weights are then solved over
b-vectors of unequal length.

### 2.6 `<operators>` — what to compute, and in which basis

One element per operator and, on it, one switch per basis. The switches are attributes
with a default, so turning one on or off is **editing a value** — never adding a line,
deleting one, or commenting one out. A generator that drives FLEUR can do that; commenting
out XML it did not write, it cannot.

```xml
<operators>
  <hamiltonian        rs="T" ki="T"/>
  <position           rs="T"/>
  <spin        ks="T" rs="T" ki="T"/>
  <orbital            rs="T"/>
  <spinOrbit          rs="T"/>
</operators>
```

| switch | default | what it asks for |
|---|---|---|
| `ks` | `F` | the matrix at one k in the **Bloch basis**, as the coarse pass built it, one step before the Fourier sum `rs` takes. No gauge exists yet, so this costs no wannierisation; with the finite-difference b-shells that travel in the same file it is what a consumer building its own Wannier functions needs. Goes to `WF<n>_operators_ks.hdf`. |
| `rs` | `F` | the **real-space** Wannier matrix `O(R)`, the third Fourier step, in the Wannier90/FLEUR standalone format an external transport code reads. No band interpolation. |
| `ki` | `F` | the **Wannier interpolation** onto the domains of `<interpolation>`, projected on the interpolated bands. This switch says *what*, `<interpolation>` says *where*, so the two go together: `ki="T"` with no `<interpolation>` has nowhere to land. |

The three are independent requests and **not stages of one pipeline**: asking for a
quantity in one basis does not oblige the others. A row with all three off is exactly the
same as no row at all, so a row can be left in place and switched off. A name may appear
at most once.

Not every operator exists in every basis, and a switch turned on for one that does not
offer it is refused when the input is read, naming the bases that do:

| name | ks | rs | ki | |
|---|:--:|:--:|:--:|---|
| `hamiltonian` | — | ✓ | ✓ | `WF<n>_hr.dat`. In the Bloch basis it **is** the eigenvalue list, which `out.xml` and the `.eig` already carry, so there is no matrix to write there |
| `position` | — | ✓ | — | `WF<n>_r.dat`, `A(R) = <0n|r|Rm>`. A finite difference over the b-shells rather than a matrix of its own; the shells travel in the `ks` file |
| `positionPw90` | — | ✓ | — | `WF<n>_rpw.dat`, the same connection in the postw90 convention (Eq. 44 of WYSV06 on the diagonal as well, hermitised). Both are needed at once: `position` carries the Wannier centres, while `berry.F90` refuses that form for the orbital magnetisation |
| `velocity` | — | — | ✓ | built from the algebra of the interpolated Hamiltonian and position; it has no coarse matrix of its own |
| `spin` | ✓ | ✓ | ✓ | `rspauli.1` |
| `orbital` | ✓ | ✓ | ✓ | `anglmomrs.1` |
| `spinOrbit` | ✓ | ✓ | ✓ | `rssocmat.1` |
| `exchangeTorque` | ✓ | ✓ | ✓ | collinearly `rs` writes the cross-spin block alone, the same object the classic route calls `updown.perpmag` |
| `exchangeField` | — | ✓ | — | the half of `<sigma B_xc>` the torque's cross product discards. Spinors only, and every site must share a moment direction |
| `bmn` | ✓ | ✓ | — | `WF<n>_bmn.dat`, `B(R) = <0n|H(r-R)|Rm>` |
| `cmn` | ✓ | ✓ | — | `WF<n>_cmn.dat`, `C(R) = <0n|r_a H r_b|Rm>` — needs `uHu` |
| `fmn` | ✓ | ✓ | — | `WF<n>_fmn.dat`, `F(R) = <0n|r_a r_b|Rm>` — needs the pair overlap (`uIu`) |

`bmn`, `cmn` and `fmn` are the exception to what `ks` means. They are contractions over
**pairs** of neighbours, and summing over b needs a band index that means the same state
at `k+b1` and at `k+b2`, which the Bloch index does not. They therefore carry the Wannier
gauge and go to `WF<n>_modern_k.hdf`; each file states in its own header which of the two
it holds.

`fmn` and `cmn` are refused on a film: they need the vacuum halves of the pair overlap and
of the momentum, which this layer does not reach. `spin` is refused on a film for the same
kind of reason — it sums muffin tins and interstitial, and a film has a third region
carrying spin density.

### 2.7 `<interpolation>` — where the interpolation lands

```xml
<interpolation useWsDistance="F">
  <domain listName="path-2"/>
  <domain listName="path-2" suffix="dense" refinementPoints="10"/>
</interpolation>
```

`<domain>` — one per set of output k-points, repeatable:

| attribute | required | |
|---|---|---|
| `listName` | **yes** | an existing kPointList, in `kpts.xml` or any included file |
| `suffix` | no | names this domain's group inside `WF<channel>_interp.hdf`; may be left off for at most one domain, which takes the group `default` |
| `refinementPoints` | no | subdivides each segment of an ordered list into `refinementPoints` pieces (`refinementPoints<=1` = list as-is) |

Whether a list is a line, a plane or a mesh is a property of the list, not of FLEUR.

`useWsDistance` (default `F`) picks the minimum-distance replica of each R vector. It
matters when the Wannier centres sit far from the origin. **Wannier90's own default is
`T`**; the default here is deliberately the other one.

**What** is interpolated is not said here: it is the `ki` switch of 2.6. What each
operator leaves in the domain's group:

| name | dataset in the domain's group | components | units |
|---|---|---|---|
| `hamiltonian` | — | | |
| `spin` | `spin` | 3 | hbar/2 |
| `orbital` | `orbital` | 3 | hbar |
| `spinOrbit` | `spinOrbit` | 1 | eV |
| `exchangeTorque` | `exchangeTorque` | 3 | eV |
| `velocity` | `velocity`, `berryCurvature` | 3, 3 | eV*Ang, Ang^2 |

Every domain carries `kdist` (1/Ang), `energy` (eV, `num_wann` x `npoints`) and a `kpts`
subgroup whatever operators are asked for, so **`hamiltonian` writes no dataset of its
own**: the bands are there either way and the name only notes them in `out`.

> A name means the same thing under all three switches — in particular it is `spinOrbit`
> everywhere. The three do not accept the same *set* of names, because not everything that
> has an O(R) has an interpolation driver and the other way round, but a name never means
> two different things.

### 2.8 `<export>` — hand out matrices the run already holds

One element per **consumer**, all off by default, all independent: they are not
alternatives, and asking for one never turns another off. An element writes everything its
consumer needs from this block, so what `wannier90` and `irrep`
write is a subset of what `wannierberri` writes.

```xml
<export>
  <wannier90 on="T"/>
  <orbitrans on="T"/>
</export>
```

| element | writes |
|---|---|
| `wannier90` | `WF<n>.amn`, `.mmn`, `.eig` — what a standalone `wannier90.x` needs to repeat the same wannierisation. The `.mmn` of a 512-point mesh with 36 bands is a few hundred megabytes of text, which is why it is opt-in. |
| `irrep` | `WF<n>_basis.hdf` -- the plane-wave index list and the eigenvector coefficients over the interstitial, which is what irrep reads to do the symmetry analysis. That region is invariant under the space group, so the characters taken over it are exact and the muffin-tin parts are not needed: that is what lets the analysis live outside this code. FLEUR dumps and describes -- the cell, the k-list, the eigenvalues and the spin angles are not repeated, they stay in `inp.xml`, `kpts.xml` and `out.xml` for the reader to derive, and the file declares its own layout, so a consumer never has to know how FLEUR stacks spinors. Needs a full-zone mesh and a build with HDF5. **Films are written too**: what makes a character over a region exact is that the group maps the region to itself, which the interstitial of a film does, so the charge in the vacuum never enters. A film describes its cell with `bravaisMatrixFilm` and `filmPos`, so the reader must understand those. |
| `wannierberri` | everything the two rows above write: the Wannier90 set **and** `WF<n>_basis.hdf`. A superset rather than a third artefact -- WannierBerri computes no electronic structure of its own, its site-symmetric wannierisation consumes the `.amn/.mmn/.eig` and takes its symmetry table from what irrep builds out of the interstitial, so one flag asks for everything that route needs. It wannierises on the irreducible points alone, projects onto the symmetric subspace at every iteration and rotates the result over the full zone, so the symmetry constrains the gauge rather than being imposed afterwards. |
| `plotWF` | `WF<n>_<nnn>.xsf` and `WF<n>_<nnn>.vts`, one pair per Wannier function: the real part and the modulus on a real-space grid. XSF is what XCrySDen and VESTA read, `.vts` what ParaView reads. `grid="nx ny nz"` sets the resolution (`40 40 40` by default, at least 2 per direction) and is the whole price of the plot: one state evaluated per grid point, band and k-point, so `40^3` is 500x the work of `8^3`. Costs a second pass over the k-points. Spinors are drawn too: each component is evaluated separately and the pair is written as the modulus `sqrt(|up|^2+|dn|^2)` and the spin density `|up|^2-|dn|^2`, where a scalar function gives `Re psi` and `|psi|`. |
| `orbitrans` | `input/` — the directory the orbitrans transport code opens, holding both halves of what it reads. `lattice`, `atom_centers`, `wann_centers` and `N_wann_atom` are written here: orbitrans otherwise recovers them with regular expressions from a `.wout`, which library mode never writes. Beside them go the operator matrices `rs="T"` produced, **moved and renamed, not copied** — `rspauli.1` is written as `spin`, `anglmomrs.1` as `orbital`, `rssocmat.1` as `spin_orbit`, `WF1_hr.dat` as `hoppings`, `wig_vectors` as `rpts`. Only the operators that were asked for: nothing stands in for one that was not. A second spin channel keeps its own name, since orbitrans wants one 2N basis and that is a combination, not a name. |
| `juwip` | `w90files/` — the directory JuWIP opens, with the same files under OUR names, which is what it reads. Moved, not copied, like the row above; the two therefore cannot be asked for at once, and saying so is an error rather than a silent choice. |

What the `rs` and `ki` switches of `<operators>` ask for is deliberately not here: those
compute something first and writing it is the last step, while `<export>` only copies out.

What WannierBerri does with the symmetry table is worth knowing before choosing the mesh:
it wannierises on the irreducible points alone, projects onto the symmetric subspace at
every iteration, and rotates the result over the full zone with those matrices. The symmetry
constrains the gauge throughout rather than being imposed at the end, and the cost follows
the number of star representatives instead of the number of k-points.

`plotWF` is the one flag here not named after a consumer: those two files are read by
several programs. It is also the only one whose output is a picture rather than an input to
another code, which is why it is the only one with no case in the test suite -- on the
default grid it takes a case from twenty seconds to over nine minutes. The grid is spanned
by the lattice vectors, so the `.vts` carries every point's cartesian coordinate: an image
dataset (`.vti`), which stores one spacing per cartesian axis, draws a hexagonal or fcc cell
sheared into a box it does not live in, and the picture looks perfectly fine.

### 2.9 `<transport>` — ballistic conductance along one axis

Hands the wannierised Hamiltonian to Wannier90's own transport module and gets back the
Landauer conductance of the perfect crystal: how many bands propagate along the chosen
direction at each energy. The calculation is the one `wannier90.x` does with
`transport = .true.`, driven here from `inp.xml` and from the matrices the run already
holds, so nothing is written out and read back.

| attribute | default | meaning |
|---|---|---|
| `axis` | — | `x`, `y` or `z`: the cartesian direction the current flows along. Required. |
| `energyMin` | −3 eV | bottom of the energy window, in Hartree, **absolute** — the same convention as the disentanglement windows. |
| `energyMax` | +3 eV | top of the window. Given together with `energyMin`; leaving both out keeps Wannier90's default. |
| `energyStep` | 0.01 eV | spacing of the energy grid. |
| `hrCutoff` | none | hoppings smaller than this, in Hartree, are dropped before the Hamiltonian is cut into layers. |
| `distCutoff` | no cutoff | hoppings reaching further than this, in Bohr, are dropped. Applied first. |

Two files come out, both two columns with the energy in eV: `<seed>_qc.dat` is the
transmission in units of the conductance quantum, `<seed>_dos.dat` the density of states of
the same Hamiltonian.

**The window default is not useful for a metal.** Wannier90's −3…3 eV is absolute, not
relative to the Fermi level, so for anything whose `E_F` sits near 10 eV it covers a region
with no bands and the transmission comes out identically zero. Give the window.

**The axis needs a lattice vector parallel to it.** Wannier90 cuts the Hamiltonian into
principal layers stacked along the axis, and it builds that stack out of one lattice vector,
so a primitive bcc or fcc cell — whose vectors all point between axes — aborts with
`1-D LATTICE VECTOR NOT DEFINED` whichever axis is asked for. A cell with `a3 ∥ z` works.

**The Hamiltonian is not the one `rs="T"` writes.** The transport module builds its
own `H(R)` from the gauge matrices, with Wannier90's Wigner-Seitz convention; asking for
`<hamiltonian rs="T"/>` as well gives a second `H(R)` that is ours. They answer
different questions and neither is a check on the other.

**Only bulk mode is reachable.** Wannier90 also does lead–conductor–lead, which needs a
device geometry built from separate calculations; nothing here describes one, so the block
asks for the periodic case and says so by not offering the choice.

`hrCutoff` and `distCutoff` decide how thick a principal layer is: the largest lattice
vector along the axis still carrying a hopping becomes the layer. They are an affordability
knob and not a tuning one, and they are expensive in accuracy. On AlN the layer is two cells,
and either cutoff reduces it to one — with that, the transmission summed over the window
falls from 95.7 to 43.0 (`distCutoff="5.0"`) or to 34.0 (`hrCutoff="0.00367"`). The
untruncated run is the right answer, and a truncated one can even look tidier: a Hamiltonian
cut short gives a cleaner staircase at the wrong height.

The check that costs nothing: a crystal with no scatterer transmits whole channels, so
`T(E)` is an integer staircase whatever the energy mesh is. A curve that is smooth, or that
sits at zero everywhere, is a broken run rather than a material with no conductance.

## 3. Species projections: `<wannierproj .../>`

Each projection is attached to one species entry:

```xml
<atomSpecies>
  <species name="Fe-1" element="Fe" atomicNumber="26">
    ...
    <wannierproj l="2" m="0" spin="u" rwf="1" zona="1.0"/>
    <wannierproj l="1" m="3" spin="d" theta="0.0" phi="0.0"/>
  </species>
</atomSpecies>
```

### 3.1 XML attributes (schema + parser defaults)

Required:
- `l` (integer)

Optional:
- `m` (integer)
- `spin` (string)
- `theta`, `phi` (aliases for `beta`, `alpha` in parser)
- `alpha`, `beta`, `gamma`
- `rwf` (integer)
- `zona`, `regio`
- `j`, `mj`
- `weight`
- `shiftX`, `shiftY`, `shiftZ`

Internal defaults when optional attributes are missing (from parser):
- `m = 0` 
- `rwf = 0`
- `alpha = 0.0`, `beta = 0.0`, `gamma = 0.0`
- `zona = 0.0`
- `regio = 1.0`
- `j = -1.0`, `mj = 0.0`
- `weight = 1.0`
- `shift = (0.0, 0.0, 0.0)`
- `spin`: interpreted as
  - starts with `u`/`U` -> `+1`
  - starts with `d`/`D` -> `-1`
  - otherwise -> `0` (auto/unspecified)

Note on angle aliases:
- `alpha` can be given as `phi`
- `beta` can be given as `theta`

## 4. Projection expansion rules in FLEUR

After XML read-in, projections are expanded in `init_wannierlib`:

1. Species expansion:
- A projection declared on one species is replicated to all atoms of that species.

2. `m` expansion:
- If `m == 0`, FLEUR expands to all allowed `m` channels for the chosen `l`.
- If `m != 0`, only that specific channel is used.

3. Spin expansion:
- In noncollinear (`l_noco`) or SOC (`l_soc`) mode:
  - if spin is unspecified (`spin -> 0`), projection is duplicated to up and down.
- Otherwise spin is kept as specified.

4. Shift handling:
- The final per-atom shift is
  `proj_shift + atoms%pos(:, atom_index)`.
   !Attention! As the shift is on a 'per species' basis, this only makes sense if you do not have symmetry equivalent atoms with the same species.

The resulting expanded number of Wannier projections is stored as `num_wann`.

## 5. Allowed `l` values and number of channels

FLEUR uses the following `l` -> number of channels mapping for expansion (`m=0`):

- `l = 0` -> 1 channel
- `l = 1` -> 3 channels
- `l = 2` -> 5 channels
- `l = 3` -> 7 channels
- `l = -1` -> 2 channels  (sp)
- `l = -2` -> 3 channels  (sp2)
- `l = -3` -> 4 channels  (sp3)
- `l = -4` -> 5 channels  (sp3d)
- `l = -5` -> 6 channels  (sp3d2)

Any other value is rejected when expansion is needed.

## 6. Projection names from Wannier90 angular functions

Wannier90 defines real angular-function labels for `(l, mr)` that are useful when
choosing `l` and `m` in FLEUR.

### 6.1 `l >= 0` angular functions

- `l=0`: `m=1 -> s`
- `l=1`: `m=1 -> pz`, `m=2 -> px`, `m=3 -> py`
- `l=2`: `m=1 -> dz2`, `m=2 -> dxz`, `m=3 -> dyz`, `m=4 -> dx2-y2`, `m=5 -> dxy`
- `l=3`:
  - `m=1 -> fz3`
  - `m=2 -> fxz2`
  - `m=3 -> fyz2`
  - `m=4 -> fz(x2-y2)`
  - `m=5 -> fxyz`
  - `m=6 -> fx(x2-3y2)`
  - `m=7 -> fy(3x2-y2)`

### 6.2 Hybrid sets (`l < 0`)

- `l=-1` (`sp`): `m=1..2`
- `l=-2` (`sp2`): `m=1..3`
- `l=-3` (`sp3`): `m=1..4`
- `l=-4` (`sp3d`): `m=1..5`
- `l=-5` (`sp3d2`): `m=1..6`

This matches the internal FLEUR expansion counts used in `projection_m_count`.

For full mathematical expressions of each angular function and hybrid combination,
see Wannier90 documentation:
https://wannier90.readthedocs.io/en/latest/user_guide/wannier90/projections/#angular-functions

## 7. Complete minimal example

```xml
<fleurInput>
  ...
  <atomSpecies>
    <species name="Fe-1" element="Fe" atomicNumber="26">
      ...
      <!-- m="0" expands every m, so s+p+d is 1+3+5 = 9;
           with spinors these double on their own, 9 -> 18 -->
      <wannierproj l="0" m="0" spin=""/>
      <wannierproj l="1" m="0" spin=""/>
      <wannierproj l="2" m="0" spin=""/>
    </species>
  </atomSpecies>

  <output>
    <wannierlib wannierize="T">
      <bands numBands="36" minBand="9" maxBand="44"/>
      <disentanglement
        disWinMin="0.020" disWinMax="3.000"
        disFrozMin="0.020" disFrozMax="0.562"
        disNumIter="3000" disConvTol="0.00001" disMixRatio="0.5"/>
      <wannierization numIter="3000" convTol="0.00001"/>
      <operators>
        <hamiltonian rs="T"/>
        <spin        rs="T"/>
      </operators>
    </wannierlib>
  </output>
  ...
</fleurInput>
```

Energies in Hartree; `convTol` as a plain decimal, never `1.0e-5`.

## 8. Practical notes

- **Give `disWinMin` and `disWinMax`**, and measure them on the wannierisation mesh. See 2.4.
- **Plain decimals only.** `1.0e-10` is not a number to FLEUR's parser.
- **Pick MPI ranks that divide `n_k`**, or the run can hang on one k-point without saying so.
- **The wannierisation mesh is full-zone and gamma-centred** (`inpgen ... -noKsym`).
- With `jspins=2` and no SOC the two spin channels wannierise **separately**, and the whole
  pipeline runs once per channel; with noco or SOC the states are spinors and there is one
  pass over a basis of twice the size.
- If you use `m=0`, check that `l` is one of the values in section 5.
- Keep `numBands`, `minBand` and `maxBand` consistent if you set all three.
- `Omega_I` is not a quality measure. It says how localised the subspace is, not how
  faithful: a narrower frozen window can give a better `Omega_I` and worse bands.
- The Fermi level of the Wannier Hamiltonian is **not** the Fermi level of the SCF — up to
  1 eV apart in Cu and Pt, with no warning. Shift the axis when reading the output; do not
  re-run.

## 9. Where to start

| you want | copy |
|---|---|
| collinear, no SOC | `testing/inputfiles/wannier/WannFeFM` |
| collinear, two channels, SOC as an operator | `WannFeAFMColSOC` |
| spinors with SOC | `WannPtSOC` |
| band interpolation | `WannFeBccInterp` |
| the operator exports | `WannPtSOCOps`, `WannFeAFMSOCOps` |

Each directory holds a complete `inp.xml` with its `kpts.xml` and `sym.xml`.
