"""
Regression test for the centre-orbit detector, the one signal we have that an outer
window reached past what the trial functions can pin.

Nothing asserted anything about it until now. The module ran on every wannierisation in
the testset and printed a verdict each time, and the suite stayed green whatever that
verdict said -- so a detector that had quietly stopped measuring, or one that had become
unable to say anything but "off orbit", would both have gone through.

The detector is worth pinning because Omega does not see what it sees: on fcc Pt with
num_wann 9 and the frozen window fixed, the centres sit on their orbit at 18 and 28
bands and leave it at 38, while Omega_I falls the whole way.

WHAT MAKES THIS A TEST AND NOT A RUBBER STAMP. Both verdicts are exercised. Measured on
the fixtures as they stand, the two groups are three orders of magnitude apart:

    WannPt            on orbit    worst distance   1.0e-15
    WannSiDiamond     on orbit    worst distance   1.5e-05
    WannFeBcc         off orbit   worst distance   7.1e-01      tolerance 1.0e-02

So a detector rewired to answer the same thing everywhere fails here whichever answer it
picks. The negative is a deliberate pin on a known-bad case: WannFeBcc runs itmax=1 on
eight k points and its disentanglement leaves one function with a spread near 7 Ang^2,
which is what drags the centres off. If that fixture is ever given a window that cleans
it up, THIS is the assertion to revisit -- it is pinning the fixture's defect on purpose,
because without a negative the positives cannot fail.

HOW FAR OFF THE NEGATIVE LANDS IS COMPILER-DEPENDENT, so the figure is not a constant to
pin. The same fixture at the same commit measures

    gfortran    worst 4.699e-02, 112 of 288 pairs off, and on spin 1 only
    ifx + MKL   worst 7.1e-01

because the disentanglement of an itmax=1 run settles in a different basin when the
rounding changes. The verdict is off orbit either way and the separation from the
on-orbit fixtures stays three orders wide; only the margin moves. So the assertion asks
for twice the detector's own threshold, not for the number one compiler happened to give.

The tolerance is read from the run rather than written down here, so tightening
TOL_SITE in the module does not silently turn this into a weaker test.

Needs neither numpy nor h5py, so it runs in CI like any other test.
"""

import re

import pytest

#> Every way out of the module writes this line first, including the ones that give no
#> verdict, which is what makes "no block at all" distinguishable from "did not run".
HEADER = "do the Wannier centres sit on an orbit of the space group?"
#> "    contractions measured: amat 1, bmat 2"
CONTRACTIONS = re.compile(r"contractions measured:\s*amat\s+(\d+),\s*bmat\s+(\d+)")
#> "    control on the atoms : 0 of 48 pairs off their orbit, worst distance   0.000E+00"
CONTROL = re.compile(r"control on the atoms\s*:\s*(\d+)\s+of\s+(\d+)\s+pairs off their "
                     r"orbit, worst distance\s+([-\d.ED+]+)", re.I)
#> "    worst distance to an orbit partner :   7.070E-01"
WORST = re.compile(r"worst distance to an orbit partner\s*:\s*([-\d.ED+]+)", re.I)
#> "    counted as off orbit above         :   1.000E-02"
TOL = re.compile(r"counted as off orbit above\s*:\s*([-\d.ED+]+)", re.I)
#> "    pairs off their orbit              : 218"
BAD = re.compile(r"pairs off their orbit\s*:\s*(\d+)\s*$", re.M)
ON = "the centres sit on an orbit of the group"
OFF = "THE CENTRES ARE OFF THEIR ORBIT"
#> Every branch that declines to give a verdict says so with this prefix.
NOTRUN = re.compile(r"^\s*not run:", re.M)


def _bloques(out):
    """The detector runs once per spin channel, so a collinear case writes two blocks."""
    trozos = out.split(HEADER)
    return trozos[1:]


def _f(s):
    """Fortran writes 1.110E-16; python wants that too, but D exponents turn up."""
    return float(s.replace("D", "E").replace("d", "e"))


def _revisa(out, caso):
    """The part that has to hold whatever the verdict is."""
    bloques = _bloques(out)
    assert bloques, (
        f"{caso}: the run wrote no centre-orbit block at all. The module writes its "
        f"header before every way out, so this means it was never called and the "
        f"verdict below would be measuring nothing")

    for i, b in enumerate(bloques):
        assert not NOTRUN.search(b), (
            f"{caso}: block {i + 1} gave no verdict:\n{b.strip()[:400]}\n"
            f"Every 'not run' is a case where the detector declined, and on these "
            f"fixtures it has no reason to")
        assert CONTRACTIONS.search(b), (
            f"{caso}: block {i + 1} did not report which way amat and bmat contract. "
            f"Those are measured from the data and not assumed, and without them the "
            f"coordinates the test compares are undefined")
        ctl = CONTROL.search(b)
        assert ctl, f"{caso}: block {i + 1} ran no control on the atom positions"
        n_bad_at, n_pair_at = int(ctl.group(1)), int(ctl.group(2))
        assert n_pair_at > 0, (
            f"{caso}: the atom control checked {n_pair_at} pairs, so it cannot fail and "
            f"says nothing about the conventions")
        assert n_bad_at == 0, (
            f"{caso}: {n_bad_at} of {n_pair_at} ATOM pairs are off their orbit, worst "
            f"{ctl.group(3)}. The atoms are an orbit of the group by construction, so "
            f"this is the coordinate conventions being wrong, not the crystal")
    return bloques


def _veredicto(b, caso, i):
    """The verdict of one block, with the numbers that have to agree with it."""
    hay_on, hay_off = ON in b, OFF in b
    assert hay_on != hay_off, (
        f"{caso}: block {i + 1} states {'both' if hay_on else 'neither'} verdict")
    worst, tol, bad = WORST.search(b), TOL.search(b), BAD.search(b)
    assert worst and tol and bad, (
        f"{caso}: block {i + 1} gave a verdict without the numbers behind it")
    w, t, n = _f(worst.group(1)), _f(tol.group(1)), int(bad.group(1))
    assert t > 0.0, f"{caso}: a tolerance of {t} cannot separate anything"
    #> The verdict is not an independent statement: it is n > 0, and if the two ever
    #> disagree the text is lying about the measurement.
    assert hay_off == (n > 0), (
        f"{caso}: block {i + 1} says '{'off' if hay_off else 'on'} orbit' with {n} "
        f"pairs off their orbit, which is the opposite of what that count means")
    return w, t, n


@pytest.mark.wannierlib
@pytest.mark.bulk
@pytest.mark.parametrize("caso", ["WannPt", "WannSiDiamond"])
def test_centres_sit_on_their_orbit(execute_fleur, caso):
    """A clean wannierisation must come out ON its orbit, and by a wide margin."""
    res = execute_fleur(f"./inputfiles/wannier/{caso}", rm_files=["."], mpi_procs=2)
    assert "out" in res, f"{caso}: the run wrote no out file; there is nothing to read"
    out = open(res["out"]).read()

    for i, b in enumerate(_revisa(out, caso)):
        w, t, n = _veredicto(b, caso, i)
        assert n == 0, (
            f"{caso}: {n} centre pairs are off their orbit, worst {w:.3e} against a "
            f"tolerance of {t:.3e}. This case wannierises a manifold its trial "
            f"functions span, so the centres have to close under the group")
        #> Not just under the tolerance: an order below it. A margin this wide is what
        #> lets the same tolerance separate these from the broken cases, and a verdict
        #> that only just scraped in would mean the detector had stopped discriminating.
        assert w < t / 10.0, (
            f"{caso}: the centres pass at {w:.3e} against a tolerance of {t:.3e}, which "
            f"is inside the same order of magnitude. Measured, this case leaves 1.5e-05 "
            f"or less, so the margin has collapsed even though the verdict still reads "
            f"as a pass")


@pytest.mark.wannierlib
@pytest.mark.bulk
def test_centres_can_be_found_off_their_orbit(execute_fleur):
    """And the detector must still be able to say no.

    Without this the two tests above pass on a module that answers "on orbit" to
    everything, which is the failure mode a detector actually has: it does not break
    loudly, it stops discriminating. See the docstring on why this pins a known-bad
    fixture on purpose.
    """
    caso = "WannFeBcc"
    res = execute_fleur(f"./inputfiles/wannier/{caso}", rm_files=["."], mpi_procs=2)
    assert "out" in res, f"{caso}: the run wrote no out file; there is nothing to read"
    out = open(res["out"]).read()

    bloques = _revisa(out, caso)
    peor = 0.0
    n_off = 0
    for i, b in enumerate(bloques):
        w, t, n = _veredicto(b, caso, i)
        peor = max(peor, w / t)
        n_off += 1 if OFF in b else 0
    #> The verdict itself, not just the distance behind it. Forcing the count of bad
    #> pairs to zero leaves every distance exactly as it was and flips every verdict to
    #> "on orbit", and the margin below would not notice: this is the line that does.
    assert n_off > 0, (
        f"{caso}: not one of the {len(bloques)} block(s) reached the off-orbit verdict, "
        f"yet the worst centre is {peor:.1f} tolerances from its orbit partner. The "
        f"distances and the verdict are measuring different things, which means the "
        f"count of bad pairs no longer follows from them")
    assert peor > 2.0, (
        f"{caso}: the worst centre is only {peor:.1f} tolerances from its orbit partner, "
        f"so the negative has gone marginal. This fixture measures 4.7 with gfortran and "
        f"71 with ifx -- which basin an itmax=1 disentanglement settles in moves the "
        f"margin but not the verdict -- and both sit far above the 1.5e-3 tolerances the "
        f"on-orbit fixtures reach. That separation is what the suite relies on. Below 2 "
        f"the two groups are no longer apart: either the detector has stopped "
        f"discriminating, or the fixture was given a better window, and if it was, this "
        f"test is the one to revisit, because the suite then has no negative left")
