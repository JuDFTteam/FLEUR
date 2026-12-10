"""
Regression test for <projections from="rho"/> with no <wannierproj> list, the mode in
which nobody states the chemistry: the channel set is s, p, d and f on every atom and
both the shape of the trial functions AND how many there are come out of the channel
density matrix.

How many there are used to come from somewhere else. The frozen window's floor -- the
most states it holds at any one k -- was the count, and the shells of rho were computed,
printed and thrown away: wannierlib_band_window held the only assignment of num_wann in
the tree and it assigned the floor. On fcc Pt that run printed nine, nine, nine and nine
from four independent estimates and wannierised seven. The floor cuts wherever the
window happens to fall, so it splits shells, and a split shell shows up as more Wannier
functions giving a LOWER spread: on silicon 7 -> 8 takes Omega from 23.923 to 15.733.

The shells cannot be asked late. rho is a sum over k, and by the time the k loop in
build_amn_mmn has run, the manifold, the matrix elements and Wannier90 all hold the
count -- and Wannier90 takes it once, through w90_input_setopt, and will not be told
again. So the count is now derived before any of them, from a rho summed over a stride
of the mesh rather than over all of it.

That stride is the thing worth testing, because it is the one approximation in the
chain. Only the shell WEIGHTS come from the coarse sum; the floor the ladder has to
clear is measured over every k. The full rho is built later anyway, for the trial
functions, and wannierlib_build_amn_mmn asks it the same question there and says so when
the answers differ. This test asserts that it does not say so -- that the short sum and
the whole mesh land on the same count -- which is a statement about the run and not
about any stored number.

Needs neither numpy nor h5py, so it runs in CI like any other test.
"""

import glob
import os
import re

import pytest

#> Silicon, 8 k-points and itmax=1: the cheapest case in the house. Twelve bands against
#> whatever rho asks for, so there is room to disentangle -- a case whose count comes out
#> equal to its band count takes the no-disentanglement path instead and would not
#> exercise the same code.
BASE = "./inputfiles/wannier/WannSiDiamondRho"

#> "  wannierlib: num_wann from the shells of rho", then the lines below it.
BLOCK = re.compile(r"wannierlib: num_wann from the shells of rho")
#> "    rho summed over 8 of 8 k points"
SUMMED = re.compile(r"rho summed over\s+(\d+)\s+of\s+(\d+)\s+k points")
#> "    floor of the frozen window, over every k : 6"
FLOOR = re.compile(r"floor of the frozen window, over every k\s*:\s*(\d+)")
#> The one line in the whole run that states the count being used. Anything else that
#> mentions num_wann is a diagnostic and says so in its own words; this pattern is
#> anchored to end of line so that the floor's own "floor : N of M bands" cannot match.
DECIDED = re.compile(r"^\s*num_wann\s+:\s*(\d+)\s*$", re.M)
#> What build_amn_mmn prints when the full rho disagrees with the coarse sum.
WARN = re.compile(r"WARNING the full rho asks for\s+(\d+)\s+functions and the run is "
                  r"using\s+(\d+)")


@pytest.mark.wannierlib
@pytest.mark.bulk
def test_num_wann_comes_from_the_shells_of_rho(execute_fleur):
    """num_wann must come from the shells, be at least the floor, and survive the mesh."""
    res = execute_fleur(BASE, rm_files=["."], mpi_procs=2)
    assert "out" in res, "the run wrote no out file; there is nothing to read"
    out = open(res["out"]).read()

    #> Without this the rest of the test passes on a run that never derived anything.
    assert BLOCK.search(out), (
        'the run printed no derivation block, so <projections from="rho"/> with no '
        "list did not reach the code that derives the count and this test measures "
        "nothing")

    summed = SUMMED.search(out)
    assert summed, "the derivation block did not say how many k points it summed"
    n_used, n_total = int(summed.group(1)), int(summed.group(2))
    assert 1 <= n_used <= n_total, (
        f"the coarse sum claims {n_used} of {n_total} k points, which is not a stride "
        f"of the mesh")

    floor = FLOOR.search(out)
    assert floor, "the derivation block did not report the floor it started from"
    n_floor = int(floor.group(1))

    decided = DECIDED.findall(out)
    assert len(decided) == 1, (
        f"{len(decided)} lines in the run state a num_wann being used, and there can "
        f"only be one: {decided}. Printing several counts and using one of them is the "
        f"defect this whole path came out of")
    n_wann = int(decided[0])

    #> Wannier90 hangs rather than complains when there are fewer Wannier functions than
    #> frozen states at some k, so the floor is a hard lower bound and not a preference.
    assert n_wann >= n_floor, (
        f"the run is using {n_wann} Wannier functions with a frozen-window floor of "
        f"{n_floor}. Fewer functions than frozen states is a constraint with no "
        f"solution and Wannier90 answers it by hanging")

    #> The claim the coarse sum rests on: a stride of the mesh orders the shells the same
    #> way the whole mesh does. build_amn_mmn checks it against the full rho and prints
    #> this when it fails, so a silent run is the pass.
    warn = WARN.search(out)
    assert not warn, (
        f"the full rho asks for {warn.group(1)} functions and the run used "
        f"{warn.group(2)}: the coarse sum over {n_used} of {n_total} k points did not "
        f"order the shells the way the whole mesh does, so the count was derived from "
        f"too few k points" if warn else "")


#> "    per atom                 :   4   4"
PER_ATOM = re.compile(r"per atom\s+:((?:\s+\d+)+)")
#> "    weakest atom assignment  :   0.998"
SHARE = re.compile(r"weakest atom assignment\s*:\s*([-\d.]+)")


@pytest.mark.wannierlib
@pytest.mark.bulk
def test_orbitrans_takes_the_atoms_from_rho(execute_fleur):
    """<export orbitrans="T"> must work with no <wannierproj> list to count atoms from.

    The export used to read SIZE(this%proj) and stop with "found no projections", so the
    one mode in which nobody states the chemistry was also the one mode that could not
    feed orbitrans -- which is what the Wannier functions are built for. The per-atom
    breakdown it needs is now measured off the eigenvectors of rho instead: a column of
    the eigenvector matrix spans the channels of the whole cell, and the channel index
    carries the atom, so the atom a function belongs to is the one holding most of its
    weight.

    That is strictly more than the list could say. The list is split uniformly --
    num_wann over the entries -- which is an assumption about the functions; the
    measurement is per function, and it also reports how firmly each assignment holds.
    """
    res = execute_fleur(BASE, rm_files=["."], mpi_procs=2)
    assert "out" in res, "the run wrote no out file; there is nothing to read"
    out = open(res["out"]).read()

    bloques = PER_ATOM.findall(out)
    assert bloques, (
        "the run printed no per-atom breakdown, so either the projections did not come "
        "from rho or the measurement did not run, and this test measures nothing")
    #> One block per spin channel, and they need not agree: a collinear jspins=2 run
    #> wannierises each channel against the same num_wann and the channels can put the
    #> functions on different atoms. The per-atom total is their SUM, which is why every
    #> block is read and not just the last one -- reading one was the defect.
    porbloque = [[int(v) for v in b.split()] for b in bloques]
    assert len({len(c) for c in porbloque}) == 1, (
        f"the blocks report different numbers of atoms: {porbloque}")
    counts = [sum(col) for col in zip(*porbloque)]
    assert counts and all(c >= 0 for c in counts), f"unreadable per-atom counts: {counts}"

    decided = DECIDED.findall(out)
    assert len(decided) == 1, f"expected one num_wann in use, found {decided}"
    assert sum(counts) == len(bloques) * int(decided[0]), (
        f"the per-atom counts {counts} sum to {sum(counts)} over {len(bloques)} spin "
        f"channel(s) of {decided[0]} Wannier functions each. Every function sits on "
        f"exactly one atom, so these cannot disagree")

    share = SHARE.search(out)
    assert share, "the run did not report how firmly the atoms were assigned"
    worst = float(share.group(1))
    assert 0.0 < worst <= 1.0, f"a share of {worst} is not a fraction"

    #> And the file orbitrans actually reads. Its entries are the counts above times the
    #> channel multiplicity, so the ratio has to be one whole number for every atom --
    #> which is checked without this test needing to know what that multiplicity is.
    work = os.path.dirname(os.path.abspath(res["out"]))
    hits = glob.glob(os.path.join(work, "**", "N_wann_atom"), recursive=True)
    assert hits, (
        f'<export orbitrans="T"> wrote no N_wann_atom under {work}. That is the old '
        f"defect: the export needed a <wannierproj> list to count atoms from and "
        f"stopped without one")
    wrote = [int(line) for line in open(hits[0]).read().split()]
    assert len(wrote) == len(counts), (
        f"N_wann_atom has {len(wrote)} entries for {len(counts)} atoms")
    assert wrote == counts, (
        f"N_wann_atom says {wrote} and the run measured {counts} summed over its "
        f"{len(bloques)} spin channel(s). Taking one channel and scaling it to fit was "
        f"the defect: the channels disagree, so only the sum is the answer")
