"""
Regression test for <bands> that states only minBand.

numBands is the user's, and it has to be: four local criteria for choosing it were tried
and all four were measured wrong, so nothing in the code can pick the cut for you. But
when a <wannierproj> list is present it states num_wann, and from num_wann there is one
number that follows -- twice it, which is what inpgen already writes into the file it
generates. A window as narrow as num_wann is a one-shot projection with no subspace left
for the disentanglement to choose.

So a hand-written file that gives only minBand now gets that default instead of aborting.
It used to abort blaming minBand and maxBand for being the wrong way round, which they
were not: one of them had simply never been written.

Where the window STARTS is deliberately not defaulted from the list. minBand asks which
bands are yours and only the band structure answers that; the fallback, the first band
past the local orbitals, is a guess at the top of the semicore. Both ends are therefore
printed, and this test reads the count back from that report rather than assuming it.
"""
import re

import pytest

BASE = "./inputfiles/wannier/WannFeBccNoNumBands"

#> "  num_wann, from the projection list : 6"
NUM_WANN = re.compile(r"num_wann, from the projection list\s*:\s*(\d+)")
#> "  numBands defaulted to twice it     : 12"
NUM_BANDS = re.compile(r"numBands defaulted to twice it\s*:\s*(\d+)")
#> "  so the window runs over bands      : 5 .. 16"
WINDOW = re.compile(r"so the window runs over bands\s*:\s*(\d+)\s*\.\.\s*(\d+)")


@pytest.mark.wannierlib
@pytest.mark.bulk
def test_numbands_defaults_to_twice_num_wann(execute_fleur):
    """<bands minBand="5"/> with a projection list: numBands comes out as 2*num_wann."""
    res = execute_fleur(BASE, rm_files=["."], mpi_procs=2)
    assert "out" in res, "the run wrote no out file; there is nothing to read"
    out = open(res["out"]).read()

    nw = NUM_WANN.search(out)
    nb = NUM_BANDS.search(out)
    assert nw and nb, (
        "the run did not report a defaulted numBands. Either <bands> in this case grew a "
        "numBands of its own, or the default was dropped -- and without it this input "
        "aborts, because minBand alone leaves the window open at the top")
    num_wann, num_bands = int(nw.group(1)), int(nb.group(1))
    assert num_bands == 2 * num_wann, (
        f"numBands came out {num_bands} for {num_wann} Wannier functions; the recipe, and "
        f"what inpgen writes, is twice num_wann")

    win = WINDOW.search(out)
    assert win, "the run did not say which bands the window ended up covering"
    lo, hi = int(win.group(1)), int(win.group(2))
    assert hi - lo + 1 == num_bands, (
        f"the window {lo}..{hi} spans {hi - lo + 1} bands and numBands says {num_bands}")

    #> And the count the run actually used: the list states it, so the default must not
    #> have moved it. One Final State block per spin channel, each of num_wann functions.
    bloques = out.split("Final State")[1:]
    assert bloques, "the run reached no Final State: Wannier90 did not finish"
    for i, b in enumerate(bloques, start=1):
        n = len(re.findall(r"WF centre and spread\s+\d+", b.split("Spreads (Ang^2)")[0]))
        assert n == num_wann, (
            f"spin channel {i} produced {n} Wannier functions and the projection list "
            f"asks for {num_wann}. numBands sets how much there is to disentangle, not "
            f"how many functions come out")
