"""
Layout of the text output file 'out': a description of the calculation up front,
one block per self-consistency iteration, and the verbosity switch for the details.

The checks look at section headers and a few keys, not at numbers.
"""
import re

import pytest

BASE = "./inputfiles/basic/CuBulk"
SECTION = re.compile(r"^## (.+)$", re.M)


def sections(text):
    return SECTION.findall(text)


def read_out(res):
    assert "out" in res, "the run wrote no out file"
    with open(res["out"]) as f:
        return f.read()


@pytest.mark.fleur
@pytest.mark.bulk
@pytest.mark.fast
def test_out_describes_the_setup(execute_fleur):
    """The calculation is described in 'out' before the first iteration starts."""
    res = execute_fleur(BASE, rm_files=["."], mpi_procs=1)
    out = read_out(res)
    found = sections(out)

    for name in ("Calculation", "Lattice", "Atoms", "Basis set and cutoffs", "Method", "Symmetry",
                 "k-points", "Self-consistency"):
        assert name in found, f"section '{name}' is missing from out; found {found}"

    first_iteration = out.index("## Iteration 1")
    assert out.index("## Lattice") < first_iteration, "the setup has to precede the iterations"

    # Lattice vectors and every atom are listed
    assert re.search(r"^\s+a1\s+[-\d.]+\s+[-\d.]+\s+[-\d.]+$", out, re.M), "Bravais matrix missing"
    assert re.search(r"^\s+b3\s+[-\d.]+\s+[-\d.]+\s+[-\d.]+$", out, re.M), "reciprocal matrix missing"
    atom_rows = re.findall(r"^\s+\d+\s+[A-Z][a-z]?\s+\d+\s+.*[-\d.]+\s+[-\d.]+\s+[-\d.]+\s*$", out, re.M)
    assert len(atom_rows) >= 2, "atom table is incomplete"


@pytest.mark.fleur
@pytest.mark.bulk
@pytest.mark.fast
def test_out_has_one_summary_per_iteration(execute_fleur):
    res = execute_fleur(BASE, rm_files=["."], mpi_procs=1)
    out = read_out(res)
    found = sections(out)
    starts = [s for s in found if s.startswith("Iteration ")]
    summaries = [s for s in found if s.startswith("Summary of iteration ")]
    assert starts, "no iteration header"
    assert len(starts) == len(summaries), f"{len(starts)} iterations but {len(summaries)} summaries"
    for key in ("Total energy", "Free energy", "Fermi energy", "Density distance"):
        assert re.search(rf"^\s+{key} \.+ : ", out, re.M), f"'{key}' missing from the iteration summary"
    # the lines that scripts grep for are still there
    assert re.search(r"total energy=", out)


@pytest.mark.fleur
@pytest.mark.bulk
@pytest.mark.fast
def test_verbosity_levels(execute_fleur):
    """Higher verbosity only adds lines; the default hides the symmetry and basis details."""
    sizes = {}
    texts = {}
    for level in ("minimal", "normal", "debug"):
        res = execute_fleur(BASE, cmdline_param=["-warn_only", "-verbose", level],
                            rm_files=["."], mpi_procs=1)
        texts[level] = read_out(res)
        # the timer report at the end varies in length between runs
        body = texts[level].split("Total execution time")[0]
        sizes[level] = len(body.splitlines())

    assert sizes["minimal"] <= sizes["normal"] < sizes["debug"], sizes
    assert "multiplication table" not in texts["normal"]
    assert "multiplication table" in texts["debug"]
    assert "lattice harmonic" not in texts["normal"]
    assert "lattice harmonic" in texts["debug"]
    # setup and summaries are present at every level
    for level, text in texts.items():
        assert "## Atoms" in text and "Summary of iteration" in text, level


@pytest.mark.fleur
@pytest.mark.bulk
@pytest.mark.fast
def test_invalid_verbosity_is_rejected(execute_fleur):
    with pytest.raises(pytest.fail.Exception):
        execute_fleur(BASE, cmdline_param=["-warn_only", "-verbose", "loud"],
                      rm_files=["."], mpi_procs=1)
