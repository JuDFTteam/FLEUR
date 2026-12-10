"""
Regression test for <projections from="rho"/> on a case with no <disentanglement> at all.

Deriving the count needs a frozen window to measure a floor against, and a case that
states no <disentanglement> has none. That used to abort, which left the one mode in
which nobody states the chemistry unable to run the simplest kind of case there is --
as many Wannier functions as bands, nothing to disentangle.

There is nothing to derive there, and that is the point: with no disentanglement every
band in the band window becomes one Wannier function, so the band window already states
the count. The shells of rho are not asked, and must not be: two other answers were tried
and measured wrong. A floor of zero lets the ladder stop at the single heaviest shell --
five on WannFeBcc, which asks for six. A floor of num_bands would make the ladder derive
the same number the band window already states, which hides which of the two decided it.

The ladder still runs here as a diagnostic, and it must agree. It used to read eight on
WannFeBcc while six functions were wannierised, and nothing said so, because it stopped
at the first cumulative size reaching the floor and could only land on a prefix of the
weight-ordered shells -- five (d), eight (d and p), nine, sixteen. Six is not among them.
A shell too big for the room left is discarded now, so the ladder reads d, discards p,
takes s and lands on six.

The two cases differ in one thing only, and it is the thing that used to break. Telling
"there is no frozen window" from "there is one" cannot be done by comparing the two
bounds to each other, because 0.0 Hartree is a legal energy: an absent dis_froz_max
sitting above a filled-in, negative dis_froz_min reads exactly like a window that ends at
zero. WannFeBccRho keeps its whole band window above zero Hartree and never shows this.
WannFeBccRhoSemicore reaches down to the semicore, so its window straddles zero -- and on
that case the old test picked an accidental frozen window of "everything below zero",
derived a count from it and wannierised four functions instead of ten, with rc=0.

rho still decides WHICH channels the functions are built from, which is the half of the
question that stays open, and these cases exercise that half on its own.
"""
import glob
import os
import re

import pytest

#> The same material and the same mesh; only the band window differs, and only in whether
#> it reaches below zero Hartree.
CASES = [
    "./inputfiles/wannier/WannFeBccRho",           # window entirely above 0 Htr
    "./inputfiles/wannier/WannFeBccRhoSemicore",   # window straddles 0 Htr
]

#> "  wannierlib: no frozen window, so no disentanglement"
NO_WINDOW = re.compile(r"no frozen window, so no disentanglement")
#> "    the band window states the count : 6 bands, so that many functions"
STATED = re.compile(r"the band window states the count\s*:\s*(\d+)\s*bands")
#> "    num_wann                                 : 6" -- must NOT appear here
DECIDED = re.compile(r"^\s*num_wann\s+:\s*(\d+)\s*$", re.M)
#> "    per atom                 :    6"
PER_ATOM = re.compile(r"per atom\s+:((?:\s+\d+)+)")
#> The ladder's own answer, in either of the two forms it takes:
#>   "      the shells ask for: 6"
#>   "      no shell closure reaches it, so they ask for no more than the floor: 10"
#> The second is not a failure. WannFeBccRhoSemicore has ten bands and one iron atom, and
#> whole shells give 5 (d) + 3 (p) + 1 (s) = 9, with the f of seven too big for the one
#> band left: the semicore 3p and the valence 4p are the SAME (atom, l) shell here, so ten
#> is not a sum of whole shells at all. Either way the number printed is the count.
ASK = re.compile(r"(?:the shells|they) ask for(?: no more than the floor)?:\s*(\d+)")
#> Any line that puts a number next to num_wann. Nothing on this path derives one, so
#> there must be none. The report inside count_shells used to: it said "num_wann derived
#> from rho: 13" on a run that wannierised four, because that function has two callers and
#> only one of them sets the count.
CLAIMS = re.compile(r"^.*\bnum_wann\b[^\d\n]*[:=][^\d\n]*\d+.*$", re.M | re.I)


@pytest.mark.wannierlib
@pytest.mark.bulk
@pytest.mark.parametrize("base", CASES)
def test_no_frozen_window_takes_the_count_from_the_band_window(execute_fleur, base):
    """With no <disentanglement>, the band window states the count and rho picks channels."""
    res = execute_fleur(base, rm_files=["."], mpi_procs=2)
    assert "out" in res, "the run wrote no out file; there is nothing to read"
    out = open(res["out"]).read()

    assert NO_WINDOW.search(out), (
        f"{base} did not report the no-frozen-window path. Either this case grew a "
        f"<disentanglement> block, or a frozen window was invented for it -- which is "
        f"what happens when the test for 'no window' compares the two bounds to each "
        f"other and the band window reaches below zero Hartree")

    stated = STATED.search(out)
    assert stated, "the run did not say how many functions the band window states"
    n_bands = int(stated.group(1))
    assert n_bands > 0, f"a band window of {n_bands} bands states no functions"

    #> The shells must stay out of it. A decided-num_wann line here would mean the ladder
    #> was consulted after all, and the two measurements above say what that costs.
    assert not DECIDED.findall(out), (
        f"the shells of rho decided a count ({DECIDED.findall(out)}) on a case with no "
        f"frozen window. There is no floor to clear, so the ladder either stops at the "
        f"heaviest shell or overshoots on a shell boundary; the band window is the answer")

    #> No line may claim a num_wann here: the band window stated the count and the shells
    #> were not asked, so a number announced under that name is one nobody used.
    claims = [m.group(0).strip() for m in CLAIMS.finditer(out)]
    assert not claims, (
        f"{base} announced a num_wann on a path that derives none: {claims}. A reader takes "
        f"that for the count, and the band window said {n_bands}")

    #> The ladder is a diagnostic here, but a diagnostic that disagrees with the run is a
    #> trap: it read eight on this case while six functions were wannierised, and said
    #> nothing. One answer per spin channel, and every one of them has to be the count.
    asks = [int(m.group(1)) for m in ASK.finditer(out)]
    assert asks, (
        "the ladder printed no answer, so there is nothing to check it against -- either "
        "rho was never summed or the report moved")
    assert all(a == n_bands for a in asks), (
        f"the shells ask for {asks} and the band window states {n_bands}. The count the "
        f"run used is the band window's, so a ladder that disagrees with it is printing a "
        f"number nobody used, next to the one that was")

    #> And the count that was actually used, read off the per-atom breakdown rather than
    #> the line that announced it: one block per spin channel, each summing to the count.
    bloques = PER_ATOM.findall(out)
    assert bloques, (
        "the run printed no per-atom breakdown, so rho did not build the projections and "
        "the half of the question that stays open was not exercised")
    for i, b in enumerate(bloques, start=1):
        c = [int(v) for v in b.split()]
        assert sum(c) == n_bands, (
            f"spin channel {i} puts {sum(c)} functions on the atoms ({c}) and the band "
            f"window states {n_bands}. With no disentanglement every band is one function, "
            f"so these cannot disagree")

    #> The file orbitrans reads, summed over the channels it ran.
    work = os.path.dirname(os.path.abspath(res["out"]))
    hits = glob.glob(os.path.join(work, "**", "N_wann_atom"), recursive=True)
    assert hits, f'<export orbitrans="T"> wrote no N_wann_atom under {work}'
    wrote = [int(v) for v in open(hits[0]).read().split()]
    assert sum(wrote) == len(bloques) * n_bands, (
        f"N_wann_atom sums to {sum(wrote)} over {len(bloques)} spin channel(s) of "
        f"{n_bands} functions each")
