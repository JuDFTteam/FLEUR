"""
Regression test for the completeness of the shell ladder that <projections from="rho"/>
ranks to decide num_wann.

The ladder walks the orbits of the space group in order, and for each one appends its
live s, p, d and f shells. Its arrays used to be sized for four orbits times four l,
sixteen shells, with a bare EXIT at the bound: every case the selector had met fitted,
iron having two orbits, silicon one and platinum one, so anything larger lost whole
orbits off the end of the census without a word. What is lost is not a tail of light
shells -- the ladder is filled orbit by orbit and sorted afterwards -- but every shell
of every orbit past the fourth, however heavy.

The fixture is silicon's conventional cell run with the symmetry switched off, so its
eight atoms are physically equivalent and are declared as eight separate orbits. That
makes the census thirty-two shells, twice the old bound, and it makes the answer
checkable without trusting any one number: shells that differ only by which equivalent
atom carries them must come out with the same weight, and all eight must be there.

Truncated at sixteen the run still finishes, reports no error and asks for 16 Wannier
functions instead of 24, because the four surviving p shells plus the four surviving s
shells happen to clear the floor on their own.

Needs neither numpy nor h5py, so it runs in CI like any other test.
"""

import os
import re

import pytest

#> Eight atoms, eight k points, one iteration: a few seconds on two ranks.
BASE = "./inputfiles/wannier/WannSiNoSymRho"

#> The ladder is printed once per call, and proj_select_count_shells is called twice --
#> once on the strided rho that decides the count and once on the full rho that checks
#> it -- so every block is read and all of them have to agree.
OPEN = "how many Wannier functions the shells ask for"
CLOSE = re.compile(r"the shells ask for:\s*(\d+)")
FLOOR = re.compile(r"the count to clear is\s+(\d+)")
#> "      2  p     1     3    0.6343     0.0696      0.2114            3", sometimes with
#> a trailing "<- the first that clears it", so the row is not anchored at its end. The
#> sixth column is the share of the trace, the seventh the occupancy per channel -- the
#> one the cut compares -- and the last the running total. Without the seventh group this
#> pattern still matches and reads the occupancy as the total, which is worse than
#> failing: the test would go on measuring something it does not name.
ROW = re.compile(r"^\s*(\d+)\s+([spdf])\s+(\d+)\s+(\d+)\s+([\d.]+)\s+([\d.]+)"
                 r"\s+([\d.]+)\s+(\d+)")
#> The one line that states the count in use, as in test_wannierlib_num_wann_from_rho.
DECIDED = re.compile(r"^\s*num_wann\s+:\s*(\d+)\s*$", re.M)


def _ladders(out):
    """Every ladder block in the run, as (floor, rows, asked)."""
    bloques = []
    for trozo in out.split(OPEN)[1:]:
        fin = CLOSE.search(trozo)
        if not fin:
            continue
        cuerpo = trozo[:fin.start()]
        piso = FLOOR.search(cuerpo)
        filas = []
        for linea in cuerpo.splitlines():
            m = ROW.match(linea)
            if m:
                filas.append((int(m.group(1)), m.group(2), int(m.group(4)),
                              float(m.group(5))))
        bloques.append((int(piso.group(1)) if piso else None, filas,
                        int(fin.group(1))))
    return bloques


@pytest.mark.wannierlib
@pytest.mark.bulk
def test_every_orbit_reaches_the_ladder(execute_fleur):
    """No orbit may be missing from the census, whatever its weight."""
    res = execute_fleur(BASE, rm_files=["."], mpi_procs=2)
    assert "out" in res, "the run wrote no out file; there is nothing to read"
    out = open(res["out"]).read()

    #> How many orbits there are is read off the fixture, not written down here, so the
    #> test states the rule -- every orbit is censused -- and not a count.
    cand = [os.path.join(os.path.dirname(os.path.abspath(res["out"])), "inp.xml"),
            os.path.join(BASE, "inp.xml")]
    hay = [c for c in cand if os.path.exists(c)]
    assert hay, f"found no inp.xml to count the orbits in, looked in {cand}"
    inp = open(hay[0]).read()
    n_orb = len(re.findall(r"<atomGroup ", inp))
    assert n_orb > 4, (
        f"the fixture declares {n_orb} orbits. At four or fewer it fits inside the old "
        f"sizing and this test cannot fail, which is the one thing it must not do")

    bloques = _ladders(out)
    assert bloques, (
        "the run printed no ladder, so <projections from=\"rho\"/> did not reach the "
        "code that ranks the shells and this test measures nothing")

    for i, (piso, filas, pide) in enumerate(bloques):
        visto = sorted({o for o, _, _, _ in filas})
        assert visto == list(range(1, n_orb + 1)), (
            f"ladder {i} censused orbits {visto} of the {n_orb} the cell has. The "
            f"ladder is filled orbit by orbit and ranked afterwards, so a missing "
            f"orbit takes all of its shells out of the ranking however heavy they are")

        #> One shell per (orbit, l), and the four l are live on every atom here.
        pares = {(o, l) for o, l, _, _ in filas}
        assert len(pares) == len(filas), f"ladder {i} repeats an (orbit, l): {filas}"
        assert len(filas) == n_orb * 4, (
            f"ladder {i} has {len(filas)} shells for {n_orb} orbits; s, p, d and f are "
            f"live on every atom of this cell, so it must have {n_orb * 4}")

        #> The eight atoms are the same silicon in the same cell and differ only in that
        #> the symmetry was switched off, so shells that share an l must share a weight.
        #> This is what says the census is whole rather than merely long.
        for l in "spdf":
            pesos = [w for _, ll, _, w in filas if ll == l]
            assert len(pesos) == n_orb, f"ladder {i}: {len(pesos)} shells of l={l}"
            assert max(pesos) - min(pesos) < 1.0e-3, (
                f"ladder {i}: the {l} shells carry {min(pesos)} to {max(pesos)}. These "
                f"atoms are equivalent, so a spread here means the weights were summed "
                f"over an incomplete census")

    #> Every call must land on the same count, or the one that decided it saw less.
    piden = {pide for _, _, pide in bloques}
    assert len(piden) == 1, f"the ladders disagree on what to ask for: {piden}"

    decided = DECIDED.findall(out)
    assert len(decided) == 1, f"expected one num_wann in use, found {decided}"
    n_wann = int(decided[0])
    assert n_wann == piden.pop(), "the run used a count the ladder did not ask for"

    #> And the arithmetic, which is fixed by the symmetry rather than chosen: the floor
    #> is 16, the p shells are the heaviest, and all eight of them are tied, so they go
    #> in together and the count is 8 x 3. Truncated at sixteen shells the four p and
    #> four s that survive clear the same floor at 4 x 3 + 4 x 1 = 16.
    piso = bloques[0][0]
    assert piso == 16, f"the frozen window holds {piso} states, not the 16 expected"
    assert n_wann == 24, (
        f"the run asked for {n_wann} Wannier functions. With a floor of 16 and eight "
        f"tied p shells of three the answer is 24; 16 is what a census cut to four "
        f"orbits gives")
