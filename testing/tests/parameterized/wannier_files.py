"""Readers for the files a wannierlib run writes.

The operator exports and the interpolation output are FLEUR's own formats, not XML, so the
testset has to parse them itself. They live here rather than in the test module so that
test_wannier.py reads as what it is -- the run plus the claims made about it.
"""
import os
import re
import shutil
import subprocess


def gauge_unitarity(path):
    """The deviations wannierlib_store_gauge reports, one entry per spin channel.

    V(k) = u_opt(k) . u_mlwf(k) has orthonormal columns, so V^H V is the num_wann identity
    at every k of the full mesh; the routine prints the worst departure as it hands the
    gauge to results. Returns [(spin, deviation), ...] in the order they were written --
    a collinear jspins=2 run wannierises each channel on its own and so reports twice.
    """
    pat = re.compile(r"wannierlib gauge: spin (\d+), "
                     r"max \|V\^H V - 1\| over the mesh =\s*(\S+)")
    out = []
    for line in open(path, errors="ignore"):
        m = pat.search(line)
        if m:
            out.append((int(m.group(1)), float(m.group(2))))
    return out


def spin_sumrule_values(path):
    """The |<s>| column of every 'spin sum-rule check' block FLEUR prints."""
    txt = open(path, errors="ignore").read()
    out = []
    for blk in re.findall(r"wannierlib spin sum-rule check, k = \d+\n.*?\n"
                          r"((?:\s+\d+\s+[-\d.]+.*\n)+)", txt):
        for line in blk.strip().split("\n"):
            p = line.split()
            if len(p) == 6:
                out.append(float(p[5]))
    return out


def outxml_eigenvalues(path):
    """{(spin, ikpt): [eigenvalues, Htr]} from the <eigenvaluesAt> blocks of out.xml."""
    import re
    out = {}
    for m in re.finditer(
            r'<eigenvaluesAt spin="(\d+)" ikpt="(\d+)"[^>]*>(.*?)</eigenvaluesAt>',
            open(path).read(), re.S):
        out[(int(m.group(1)), int(m.group(2)))] = [float(x) for x in m.group(3).split()]
    return out


def dat_rows(path):
    """Numeric rows of an O(R) .dat: the leading column first, then the per-band payload."""
    rows = []
    for line in open(path):
        if line.lstrip().startswith("#"):
            continue
        f = line.split()
        if len(f) > 1:
            rows.append([float(x) for x in f])
    return rows


def rspauli_r0_diagonal_sums(path):
    """Per-component sum of Re O_nn over the R=0 diagonal of a 'generic'-format O(R) file."""
    tot = {}
    with open(path) as fh:
        for line in fh:
            f = line.split()
            if len(f) < 8:
                continue
            if f[0] == f[1] == f[2] == "0" and f[3] == f[4]:
                tot[f[5]] = tot.get(f[5], 0.0) + float(f[6])
    return tot


def anglmom_r0(path):
    """R=0 block of a 'generic'-format O(R) file as {comp: {(i,j): complex}}."""
    blocks = {}
    with open(path) as fh:
        for line in fh:
            f = line.split()
            if len(f) < 8 or not (f[0] == f[1] == f[2] == "0"):
                continue
            blocks.setdefault(f[5], {})[(int(f[3]), int(f[4]))] = complex(
                float(f[6]), float(f[7]))
    return blocks


def anglmom_r0_traces(path):
    """Per-component trace of the R=0 block: sum_n <w_0n|L|w_0n>."""
    return {c: sum(v.real for (i, j), v in b.items() if i == j)
            for c, b in anglmom_r0(path).items()}


def anglmom_r0_hermiticity(path):
    """Largest |L_ij - conj(L_ji)| over the R=0 block, worst component."""
    worst = 0.0
    for b in anglmom_r0(path).values():
        for (i, j), v in b.items():
            w = b.get((j, i))
            if w is not None:
                worst = max(worst, abs(v - w.conjugate()))
    return worst


def rspauli_r0_diagonal_max(path):
    """Largest |Re O_nn| over the R=0 diagonal of a 'generic'-format O(R) file.
    Layout (see m_matrixelement_io): R1 R2 R3  i j comp  Re Im."""
    worst = 0.0
    with open(path) as fh:
        for line in fh:
            f = line.split()
            if len(f) < 8:
                continue
            if f[0] == f[1] == f[2] == "0" and f[3] == f[4]:
                worst = max(worst, abs(float(f[6])))
    return worst


def as_tuple(v):
    """A reference is either one number or one per wannierised spin channel."""
    return v if isinstance(v, tuple) else (v,)


def last_n(values, n):
    """The last n matches, so a per-iteration echo of the same label cannot shift them."""
    vals = values if isinstance(values, list) else [values]
    assert len(vals) >= n, f"expected {n} values in the output, found {len(vals)}"
    return vals[-n:]


def onsite_weight(path):
    """Share of |O(R)|^2 that sits at R = 0, in per cent.

    The export has one row per (R, i, j, component) ending in Re and Im, so the weight is
    read off the file without knowing which operator wrote it."""
    total = onsite = 0.0
    with open(path) as fh:
        for line in fh:
            f = line.split()
            if len(f) < 7:
                continue
            a = float(f[-2])**2 + float(f[-1])**2
            total += a
            if f[0] == f[1] == f[2] == "0":
                onsite += a
    return 100.0 * onsite / total if total > 0.0 else 0.0


def nonzero_entries(path):
    """Number of entries of an O(R) file that are not exactly zero.

    Reads the real and imaginary parts as the last two fields rather than at a fixed
    column: the number of index columns before them is not the same in every file, since
    a spinor operator is indexed by two spin labels where a vector operator carries one
    component label, and an operator with a single component carries none -- which is five
    index columns and seven fields, the same width onsite_weight already accepts."""
    n = 0
    with open(path) as fh:
        for line in fh:
            f = line.split()
            if len(f) < 7:
                continue
            if float(f[-2]) != 0.0 or float(f[-1]) != 0.0:
                n += 1
    return n


def torque_perp_residual(path, axis):
    """max |T(R).m_hat| / max |T(R)| over every entry of a three-component O(R) file.

    T = -(s x m_hat), so this vanishes identically. The floor is set by the file, not
    by the physics: the operator is written with eight decimals, so an entry whose
    largest component is |T|max carries a rounding error of 1e-8 and the ratio cannot
    go below 1e-8 / |T|max.
    """
    comps = {}
    for line in open(path):
        c = line.split()
        if len(c) != 8:
            continue
        comps.setdefault(tuple(c[:5]), {})[int(c[5])] = complex(float(c[6]), float(c[7]))
    if not comps:
        raise AssertionError("%s has no data rows" % path)
    scale = max(abs(v) for entry in comps.values() for v in entry.values())
    if scale == 0.0:
        raise AssertionError("%s is identically zero" % path)
    worst = max(abs(sum(entry.get(i + 1, 0.0) * axis[i] for i in range(3)))
                for entry in comps.values())
    return worst / scale


def perpmag_census(path):
    """(nbnd, nkpts, nwfs, rows, complete, trace, peak) of an updown.perpmag file.

    `trace` is sum_k Tr(M M+). It is invariant under a unitary rotation within either
    spin's degenerate multiplets, but that is not the only freedom a run has: the reduction
    order reaches the density, so the value moves by about 1e-3 relative with the compiler,
    the rank count and the thread count alike. Its caller pins it loosely for that reason.
    """
    with open(path) as fh:
        fh.readline()
        nb, nk, nw = (int(x) for x in fh.readline().split())
        seen = set()
        trace = 0.0
        peak = 0.0
        rows = 0
        for line in fh:
            c = line.split()
            if len(c) != 5:
                continue
            i, j, k = int(c[0]), int(c[1]), int(c[2])
            v = complex(float(c[3]), float(c[4]))
            seen.add((i, j, k))
            trace += abs(v) ** 2
            peak = max(peak, abs(v))
            rows += 1
    return nb, nk, nw, rows, len(seen) == nb * nk * nw, trace, peak


def _h5dump():
    """Where h5dump is, or None.

    h5dump and not h5py, for the interpolation output: testing/requirements.txt installs
    pytest alone, so neither numpy nor h5py is present in CI, and a reader built on them
    would turn every check below into a skip exactly where it matters most. h5dump ships
    with HDF5, so it is available precisely when the output it reads exists at all --
    without an HDF5 build the interpolation refuses to run and there is nothing to check.
    """
    w = shutil.which("h5dump")
    if w:
        return w
    #> The build tree's own copy, for a Fleur that built HDF5 itself.
    for root in (os.environ.get("FLEUR_BUILD_DIR", ""), os.getcwd(), ".."):
        if not root:
            continue
        p = os.path.join(root, "external", "hdf5-git", "bin", "h5dump")
        if os.path.exists(p):
            return p
    return None


def interp_datasets(path):
    """Every dataset in an interpolation file, by its full path inside it.

    Presence is a check in its own right: one file now holds what used to be one .dat per
    quantity per domain, so a driver that silently stops writing would be invisible unless
    the datasets themselves are counted.
    """
    h5 = _h5dump()
    if h5 is None:
        return None
    out = subprocess.run([h5, "-n", path], capture_output=True, text=True).stdout
    return [m.group(1) for m in re.finditer(r"^\s*dataset\s+(\S+)\s*$", out, re.M)]


def interp_hdf(path, dataset):
    """One dataset of an interpolation file, as (shape, flat values).

    The shape comes back in C order, which is the reverse of what Fortran wrote: a Fortran
    (ncomp, num_wann, npoints) reads here as (npoints, num_wann, ncomp), and the flat list
    runs with the LAST axis of that shape fastest.

    %.17g and not h5dump's default: the default prints six significant digits, which is
    coarser than every tolerance these checks use -- a test reading it would pass or fail
    on the rounding rather than on the physics.
    """
    h5 = _h5dump()
    if h5 is None:
        return None, None
    #> -A 0 leaves the attributes out. Every dataset here carries a units attribute, and
    #> h5dump prints it as a block of its own after the data, so without this the values
    #> and the word 'eV' arrive in the same text.
    r = subprocess.run([h5, "-A", "0", "-d", dataset, "-y", "-w", "0", "-m", "%.17g", path],
                       capture_output=True, text=True)
    if r.returncode != 0:
        return None, None
    m = re.search(r"DATASPACE\s+SIMPLE\s*\{\s*\(([^)]*)\)", r.stdout)
    if not m:
        return None, None
    shape = [int(x) for x in m.group(1).split(",")]
    #> The brace that CLOSES the data block, found by counting rather than by taking the
    #> last one in the file: h5dump nests DATASET inside the file and may nest more inside
    #> DATASET, so the last brace is never the right one.
    body = r.stdout[r.stdout.index("DATA {") + 6:]
    depth, end = 1, None
    for i, c in enumerate(body):
        if c == "{":
            depth += 1
        elif c == "}":
            depth -= 1
            if depth == 0:
                end = i
                break
    if end is None:
        raise AssertionError("%s:%s has no closing brace on its data block" % (path, dataset))
    body = body[:end]
    vals = [float(x) for x in re.split(r"[,\s]+", body.strip()) if x]
    n = 1
    for s in shape:
        n *= s
    if len(vals) != n:
        raise AssertionError("%s:%s has %d values for shape %s"
                             % (path, dataset, len(vals), shape))
    return shape, vals


def interp_band(shape, vals, ip, comp=None):
    """The num_wann values of one point of the domain.

    With comp it is one Cartesian component of a (npoints, num_wann, ncomp) quantity; with
    comp None it is a (npoints, num_wann) one, which is what energy is.
    """
    if comp is None:
        np_, nw = shape
        return [vals[ip * nw + m] for m in range(nw)]
    np_, nw, nc = shape
    return [vals[(ip * nw + m) * nc + comp] for m in range(nw)]


def or_matrix(path, ncomp):
    """An O(R) file as {(R, i, j): [v1, ... v2*ncomp]}, with R a 3-tuple.

    The layout is `5i5` -- three R components and the band pair -- followed by ncomp
    complex numbers as `f12.6` pairs. Every non-blank line has to be such a row: the
    caller passes a file a consumer reads with list-directed input from line one, so a
    line that is not data is itself the finding. A header is NOT skipped here, because
    skipping it would mean guessing how wide the degeneracy block is, and guessing wrong
    is right for one N_R and silently wrong for the next.

    Nor is a header recognisable by its width: the A(R) header
    ` written by FLEUR wannierlib : A(R)=<0n|r|Rm> in Ang, W90 r format` splits into
    EXACTLY ELEVEN fields, which is what a three-component row holds, so a filter that
    keeps lines by field count lets it through and reads its words as an R vector. Hence
    the assertion below is on the count, and the caller checks that the leading columns
    are integers.
    """
    want = 5 + 2 * ncomp
    out = {}
    for n, line in enumerate(open(path), start=1):
        f = line.split()
        if not f:
            continue
        assert len(f) == want, (
            "%s line %d holds %d fields, not the %d of a %d-component O(R) row: %r"
            % (os.path.basename(path), n, len(f), want, ncomp, line.rstrip()))
        key = (tuple(int(v) for v in f[:3]), int(f[3]), int(f[4]))
        out[key] = [float(v) for v in f[5:]]
    return out


def tb_file(path):
    """Wannier90's _tb.dat, whole: (lattice, nw, nrpts, ndegen, ham, pos).

    The format carries its own structure and is read by token rather than by line: the
    writer emits the lattice, nw and nrpts with list-directed output, whose line breaks
    are the compiler's business, and it separates each R block with a blank line. What
    fixes the parse is the counts -- nine reals, nw, nrpts, nrpts degeneracies, then
    nrpts blocks of nw*nw rows twice over -- so nothing here depends on where a line ends.

    `ham` and `pos` come back keyed exactly like or_matrix's, so the two are comparable
    entry by entry: that comparison is the only check that can see a unit factor applied
    to one rendering of an operator and not to the other.
    """
    lines = open(path).read().splitlines()
    assert lines, "%s is empty" % os.path.basename(path)
    #> The first line is the comment Wannier90 opens with; everything after it is numbers.
    tok = " ".join(lines[1:]).split()
    at = [0]

    def take(n, cast):
        lo = at[0]
        assert lo + n <= len(tok), (
            "%s ends after %d of the numbers its own header declares"
            % (os.path.basename(path), lo))
        at[0] += n
        return [cast(v) for v in tok[lo:lo + n]]

    lattice = [take(3, float) for _ in range(3)]
    nw = take(1, int)[0]
    nrpts = take(1, int)[0]
    assert nw > 0 and nrpts > 0, "%s declares nw=%d nrpts=%d" % (
        os.path.basename(path), nw, nrpts)
    ndegen = take(nrpts, int)
    blocks = []
    for ncomp in (1, 3):
        block = {}
        for _ in range(nrpts):
            r = tuple(take(3, int))
            for _ in range(nw * nw):
                j, i = take(2, int)
                block[(r, j, i)] = take(2 * ncomp, float)
        blocks.append(block)
    assert at[0] == len(tok), (
        "%s holds %d numbers beyond the %d its header accounts for"
        % (os.path.basename(path), len(tok) - at[0], at[0]))
    return lattice, nw, nrpts, ndegen, blocks[0], blocks[1]


def xyz_rows(path):
    """An .xyz file as (declared count, [(symbol, x, y, z), ...])."""
    lines = [l for l in open(path).read().splitlines() if l.strip()]
    assert len(lines) >= 2, "%s is shorter than an .xyz header" % os.path.basename(path)
    declared = int(lines[0].split()[0])
    rows = []
    for line in lines[2:]:
        f = line.split()
        assert len(f) == 4, "%s: %r is not a symbol and three coordinates" % (
            os.path.basename(path), line.rstrip())
        rows.append((f[0], float(f[1]), float(f[2]), float(f[3])))
    return declared, rows


def w90_centres(path):
    """The Wannier centres of the FINAL state Wannier90 printed, in Angstrom, per channel.

    The source the .xyz is written from, read back from the one place it also appears in
    human-readable form -- so the file can be checked against Wannier90's own number
    rather than against another file of ours.

    ANCHORED TO `Final State`, and that is the whole difficulty: Wannier90 prints the
    same table after every iteration of the minimisation, so a pattern that just collects
    `WF centre and spread` lines and splits them where the index restarts returns one
    block per ITERATION -- 402 of them on a 4^3 mesh -- and the caller has no way to tell
    which it got. Only the block under `Final State` is the gauge the operators were
    written in. A collinear jspins=2 run prints one such block per channel, in order.

    The spelling carries a second trap: the line is `WF centre and spread  1  ( x, y, z )
    s`, with no equals sign anywhere, so a pattern built around `spread =` matches nothing
    and reports an empty verdict as a pass.
    """
    pat = re.compile(r"WF centre and spread\s+(\d+)\s*\(([^)]*)\)")
    runs = []
    for section in open(path, errors="ignore").read().split("Final State")[1:]:
        cur = []
        for line in section.splitlines():
            m = pat.search(line)
            if m:
                cur.append(tuple(float(v) for v in m.group(2).split(",")))
            elif cur:
                #> The table is contiguous: the first line after it that is not a centre
                #> ends the block, so a later iteration of another channel cannot join on.
                break
        if cur:
            runs.append(cur)
    return runs


def cart2_pair_hermiticity(path):
    """Worst |O_ab(R) - O_ba(-R)^dagger| over a 'cart2' file, relative to max|O|.

    F(R) = <0n|r_a r_b|Rm> and C(R) = <0n|r_a H r_b|Rm> are built from hermitian
    operators, so conjugating one entry swaps the two Cartesian indices, swaps the two
    band indices and sends R to -R:

        O_ab(R)_nm = conj( O_ba(-R)_mn )

    m_wgauge_coeff_tensor names this identity as one of the two that back F, and asks
    nothing of C. Measured on WannFeBccInterp it separates them: F satisfies it exactly
    and C lands between 1.3e-3 and 1.7e-3 of max|C|, which is why the tolerances differ.

    Layout (m_wgauge_io, 'cart2' and 'cart2e'): R1 R2 R3 i j, then the nine (a, b)
    components row-major, each as Re and Im, and no header. num_wann and the R set are
    read off the file instead of being passed in, because a count repeated by hand
    agrees with the file it describes only as long as both are right.

    Returns (worst_relative, median_absolute, nrpts, num_wann), or None when the R set
    is not closed under R -> -R, where the identity says nothing.
    """
    data, rset = {}, set()
    with open(path) as handle:
        for line in handle:
            tok = line.split()
            if len(tok) != 23:                      # 5 integers + 9 complex numbers
                continue
            try:
                head = [int(x) for x in tok[:5]]
            except ValueError:                      # a header that splits into 23 words
                continue
            rvec = (head[0], head[1], head[2])
            rset.add(rvec)
            for comp in range(9):
                data[(rvec, head[3] - 1, head[4] - 1, comp // 3, comp % 3)] = complex(
                    float(tok[5 + 2 * comp]), float(tok[6 + 2 * comp]))
    if not data:
        return None
    if any((-r[0], -r[1], -r[2]) not in rset for r in rset):
        return None

    scale = max(abs(v) for v in data.values())
    if scale == 0.0:
        return None
    worst, diffs = 0.0, []
    for (rvec, i, j, a, b), val in data.items():
        partner = data.get(((-rvec[0], -rvec[1], -rvec[2]), j, i, b, a))
        if partner is None:
            continue
        gap = abs(val - partner.conjugate())
        diffs.append(gap)
        worst = max(worst, gap)
    if not diffs:
        return None
    diffs.sort()
    return (worst / scale, diffs[len(diffs) // 2], len(rset),
            max(key[1] for key in data) + 1)


def pair_hermiticity_r(path):
    """Worst |O_ab(R) - O_ba(-R)^dagger| over an O(R) file, relative to max|O|.

    Any operator written in real space from a hermitian Bloch matrix obeys this: the
    Fourier sum carries O(k) = O(k)^dagger into O_ij(R) = conj(O_ji(-R)), so a conjugation
    dropped on the gauge rotation, a transposed write or an index pair swapped between the
    two halves all break it. Reads the layout from the row width, so it serves the files
    with one value per (R, i, j) and those that carry a component column as well.

    Returns (worst_relative, median_absolute, nrpts, num_wann), or None when the R set is
    not closed under R -> -R, where the identity says nothing."""
    data, rset, nhead = {}, set(), None
    with open(path) as fh:
        for line in fh:
            tok = line.split()
            if len(tok) not in (7, 8):          # 5 or 6 integers, then Re and Im
                continue
            width = len(tok) - 2
            try:
                head = [int(x) for x in tok[:width]]
            except ValueError:                  # a header that splits into as many words
                continue
            if nhead is None:
                nhead = width
            elif width != nhead:                # two layouts in one file: read nothing
                return None
            rvec = (head[0], head[1], head[2])
            rset.add(rvec)
            comp = head[5] - 1 if width == 6 else 0
            data[(rvec, head[3] - 1, head[4] - 1, comp)] = complex(float(tok[-2]),
                                                                   float(tok[-1]))
    if not data:
        return None
    if any((-r[0], -r[1], -r[2]) not in rset for r in rset):
        return None
    scale = max(abs(v) for v in data.values())
    if scale == 0.0:
        return None
    worst, diffs = 0.0, []
    for (rvec, i, j, comp), val in data.items():
        partner = data.get(((-rvec[0], -rvec[1], -rvec[2]), j, i, comp))
        if partner is None:
            continue
        gap = abs(val - partner.conjugate())
        diffs.append(gap)
        worst = max(worst, gap)
    if not diffs:
        return None
    diffs.sort()
    return (worst / scale, diffs[len(diffs) // 2], len(rset),
            max(key[1] for key in data) + 1)


def _read_ar(path):
    """{R: {(i, j): (ax, ay, az)}} and num_wann from a Wannier90 'r' file.

    Layout: R1 R2 R3 i j, then the three Cartesian components as Re and Im, eleven
    fields in all. WF*_r.dat carries a three-line header and the orbitrans 'position'
    copy carries none, so the header is skipped by field count rather than by line
    number. num_wann is read off the file: a count passed in by hand agrees with the
    file it describes only as long as both are right."""
    dat, nw = {}, 0
    with open(path) as fh:
        for line in fh:
            tok = line.split()
            if len(tok) != 11:
                continue
            try:
                R = (int(tok[0]), int(tok[1]), int(tok[2]))
                i, j = int(tok[3]), int(tok[4])
                v = [float(x) for x in tok[5:]]
            except ValueError:                 # the header splits into eleven words
                continue
            nw = max(nw, i, j)
            dat.setdefault(R, {})[(i, j)] = (complex(v[0], v[1]),
                                             complex(v[2], v[3]),
                                             complex(v[4], v[5]))
    return dat, nw


def ar_pair_hermiticity(path):
    """Worst |A_a,ij(R) - conj(A_a,ji(-R))| over an A(R) file, relative to max|A|.

    positionPw90 symmetrises A <- (A + A^dagger)/2 at every k, so for that file the
    identity is exact and not approximate. That is the measurable difference between the
    two position variants: on WannSiDiamond, WF1_rpw.dat gives 0.0 and the plain position
    gives 1.04e-1 of max|A|, so this separates them by nine orders of magnitude.

    Returns (worst_relative, nrpts, num_wann), or None when the R set is not closed under
    R -> -R, a partner entry is missing, or every entry is zero -- cases where the
    identity says nothing."""
    dat, nw = _read_ar(path)
    if not dat:
        return None
    mx = max(abs(c) for d in dat.values() for v in d.values() for c in v)
    if mx == 0.0:
        return None
    worst, paired = 0.0, 0
    for R, d in dat.items():
        mR = (-R[0], -R[1], -R[2])
        if mR not in dat:
            continue
        paired += 1
        for (i, j), v in d.items():
            partner = dat[mR].get((j, i))
            if partner is None:
                return None
            for a in range(3):
                worst = max(worst, abs(v[a] - partner[a].conjugate()))
    if paired != len(dat):
        return None
    return worst / mx, len(dat), nw


def ar_relative_distance(path_a, path_b):
    """sum |A - B| / sum |B| over the R the two A(R) files share.

    Reads both with the same parser, so a layout change cannot move one without moving
    the other. Returns (distance, nrpts_common), or None when they share no R, disagree
    on num_wann, or B is all zeros."""
    a, nwa = _read_ar(path_a)
    b, nwb = _read_ar(path_b)
    if not a or not b or nwa != nwb:
        return None
    common = set(a) & set(b)
    if not common:
        return None
    num = den = 0.0
    for R in common:
        for (i, j), vb in b[R].items():
            va = a[R].get((i, j), (0j, 0j, 0j))
            for k in range(3):
                num += abs(va[k] - vb[k])
                den += abs(vb[k])
    if den == 0.0:
        return None
    return num / den, len(common)
