
import math
import os
import re
import subprocess
import pytest
"""
Regression tests for the wannierlib feature (library-mode Wannier90 in FLEUR).
On top of the default out.xml comparison + schema validation these check the
Wannier spread decomposition: Omega_I exactly, Omega within a bound. Systems cover the distinct FLEUR paths: no-SOC,
SOC (spinor), noco (jspins=2), AFM, and collinear jspins=2 without SOC -- the
only path that wannierises each spin channel separately and writes the .2
operator files. WannPtSOCOps additionally covers the coarse t_matrixelement
pass (<operators_r>). WannFeAFMCol is the only case that reaches that collinear
path with more than one atom type, which is what distinguishes an index mix-up
between spin and atom type from a layout that happens to coincide in memory.
WannFeBccInterp covers the interpolation drivers, on three output domains.
The two torque cases cover the two branches of the exchange torque, which share no
code past the provider: WannFeBccTorque is collinear and writes the cross-spin block
in the Bloch basis (updown.perpmag), WannFeTilt is noco with the moment off the
Cartesian axes and writes the three Cartesian components in real space. WannFeTilt also
carries exchangeField, which is the other half of the same <sigma B_xc>: the torque keeps
the cross product and the field the projection on the moment, and it exists only over
spinors, so this noco case is the only place it can be asked for.
"""
from read_tests import read_tests
from wannier_files import (anglmom_r0, interp_band, interp_datasets, interp_hdf,
                            gauge_unitarity,
                            onsite_weight,
                            perpmag_census,
                            torque_perp_residual,
                            anglmom_r0_hermiticity,
                            ar_pair_hermiticity,
                            ar_relative_distance,
                            cart2_pair_hermiticity,
                            pair_hermiticity_r,
                            anglmom_r0_traces,
                            as_tuple,
                            dat_rows,
                            last_n,
                            nonzero_entries,
                            or_matrix,
                            outxml_eigenvalues,
                            rspauli_r0_diagonal_max,
                            rspauli_r0_diagonal_sums,
                            spin_sumrule_values,
                            tb_file,
                            w90_centres,
                            xyz_rows)
all_tests = read_tests("wannier")

# ---------------------------------------------------------------- optional feature
# Wannier90 is optional. A FLEUR configured without it carries no w90_library, and every
# case here would stop with "wannierlib requires Wannier90 module API" -- a feature that
# was not asked for, not a regression, so the suite skips rather than failing. That is
# what the CI builds, and what anyone who left -wannier out of configure.sh builds.
#
# The symbol is the only witness available: the build publishes no feature list, and the
# configure decides CPP_WANNLIB_API from a compile test it does not record. If nm cannot
# be run the tests go ahead, because a loud failure is better than a silent skip.
@pytest.fixture(autouse=True, scope="module")
def _skip_without_wannier90(fleur_binary):
    binary = fleur_binary[0]
    try:
        probe = subprocess.run(["nm", binary], capture_output=True, text=True, timeout=300)
    except (OSError, ValueError, subprocess.SubprocessError):
        return
    if probe.returncode == 0 and "w90_disentangle" not in probe.stdout:
        pytest.skip("FLEUR was built without the Wannier90 module API; "
                    "configure with -wannier TRUE to run these")

# Omega = Omega_I + Omega_D + Omega_OD.
#
# Omega_I is fixed by the disentanglement (the optimal subspace) and is invariant
# under the MLWF gauge; Omega_D + Omega_OD depend on which minimum the wannierise
# iteration falls into, and that basin is decided by last-bit rounding -- it moves with
# the MPI rank count, the MKL code path and the node's vector width. So the invariant
# part is what is asserted here and the total is not. Values measured at mpi=1 with
# MKL_CBWR=AVX2 / I_MPI_CBWR=1, 2x2x2 mesh, itmax=1.
EXPECTED_OMEGA_I = {
    # The only case whose atoms are not all in groups of their own: one species, two
    # equivalent atoms. abcof expands the matching coefficients about the LOCAL frame of
    # each atom so that they can share one radial set, and a quantity that carries no atom
    # index cannot be contracted against them in that form. Every other case here has one
    # atom per group, where that frame is the global one and the distinction cannot show.
    # The two atoms are also each other's inversion partner, so this reaches the shortcut
    # that fills one of them from the other instead of expanding it.
    "WannSiDiamond": 3.622612240,
    # The only film, and the only case whose point group has a mirror (det = -1 with
    # R != -I). That is the one operation where det(R).R is neither +I nor -I, which is
    # what the axial rotation of L rests on; no bulk case here can reach it. Three atoms
    # in two groups, the two S equivalent, so it also takes the local-frame path, and the
    # vacuum is exercised for the first time. Mo d plus S p, 11 Wannier functions,
    # jspins=2 without SOC because the orbital operator has no producer otherwise.
    # Its on-site share is 97.8 %, and it does not move when the same cell is run with
    # the symmetry switched off: the rotations land where not having to rotate does.
    "WannMoS2":      16.089990243,
    # The only non-symmorphic group here: wurtzite AlN has a screw axis, tau != 0. The
    # rotation of a coefficient uses mrot and never the translation, and this is the only
    # case that can show that ignoring tau is right. Both species sit in groups of two,
    # so it also exercises firstAtom(n)+na-1 with n > 1. Sixteen valence electrons give
    # eight occupied bands, isolated by the gap, and N s+p over two atoms gives exactly
    # eight Wannier functions: no disentanglement, so the window needs no measuring.
    # Its on-site share is 98.0 %, and the same cell without symmetry agrees to 1e-9.
    "WannAlN":        5.003795238,
    "WannPt":        4.841073617,  # fcc Pt, no SOC (jspins=1)
    "WannPtSOC":     9.754340102,  # fcc Pt, SOC (jspins=1, spinor)
    "WannPtSOCOps":  9.754340102,  # same system + <operators_r>; identical to WannPtSOC
                                   # to the last digit -- the operator export is gauge-neutral
    "WannFeFM":     16.711649010,  # fcc Fe FM, noco (jspins=2), no SOC
    # Same system as WannFeFM with the moment rotated to y (alpha = beta = pi/2).
    # Omega_I is identical to the last digit, as it must be: without SOC the physics is
    # isotropic and turning the moment cannot change the optimal subspace.
    "WannFeFMy":    16.711649010,
    # WannFeFM with the moment off the Cartesian axes (alpha=0.6, beta=0.9) and the
    # exchange torque asked for. Omega_I is again identical: without SOC nothing in the
    # subspace knows where the moment points.
    "WannFeTilt":   16.711649010,
    "WannFeAFM":    16.718944179,  # fcc Fe AFM, noco (jspins=2), no SOC
    # fcc Fe AFM, noco (jspins=2) + SOC. This is the only case that is both noco and SOC, so
    # it is the only one that exercises hsmt_soc_offdiag -- the SOC block between the two
    # spin channels, which needs the full spinor structure to exist at all. The value moved
    # from 16.691730205 when that routine was fixed; every other case here is unchanged.
    "WannFeAFMSOC": 16.719570680,
    "WannFeBccSOC":     5.297166213,  # bcc Fe FM, COLLINEAR (jspins=2, l_noco=F) + SOC
    "WannFeAFMColSOC": 12.793658453,  # fcc Fe AFM, COLLINEAR + SOC: two sublattices, so the
                                      # spin sums cancel exactly -- the strongest check here
    # bcc Fe FM, COLLINEAR without SOC (jspins=2, l_noco=F, l_soc=F): the two channels are
    # separate eigenproblems, so each is wannierised on its own and there is one Omega per
    # channel. Values in channel order. This is the only test of that combination.
    "WannFeBcc": (2.606816455, 2.686252738),
    # Same system and the same two channels as WannFeBcc, with <operator
    # name="exchangeTorque"/> added. Identical to the last digit, as it must be: asking
    # for one more operator cannot move the subspace the disentanglement picked.
    "WannFeBccTorque": (2.606816455, 2.686252738),
    # Same run as WannFeBcc; this case exists for the interpolation files beside it, and the
    # two report Omega_I to the last digit alike.
    "WannFeBccInterp": (2.606816455, 2.686252738),
    # fcc Fe AFM, COLLINEAR without SOC: same combination as WannFeBcc but with two atom
    # types, so the coefficient arrays are indexed by both spin and type and a transpose
    # between them no longer coincides in memory. The two channels are the two sublattices
    # exchanged, which is why their values agree to six digits without being identical.
    "WannFeAFMCol": (6.392856068, 6.392887652),
    "WannFeAFMSOCOps": 16.719570680,  # fcc Fe AFM, noco + SOC, now with <operators_r>: the
                                      # only coverage of the spin operator on the noco branch.
                                      # Same system as WannFeAFMSOC, so it moved with it.
    # Same system, same mesh and same reference as WannFeAFMSOC: the only difference is
    # that its k-point list is written in the [-1/2,1/2) convention rather than [0,1).
    # gen_bz folds kpts%bkf into [0,1) while lapw%bkpt keeps the numbers as the file spells
    # them, so the two disagree by a lattice vector exactly when the list is written this
    # way, and a rotation folded against the wrong one lands in the wrong G shell. Every
    # other mesh here is asked for with #gamma@grid=, which writes [0,1) and cannot show it.
    # Omega_I has to come out unchanged: how a k-point is spelled is not physics.
    "WannFeAFMSOCKfold": 16.719570680,
}
OMEGA_I_TOL = 1.0e-5

# The gauge the run hands to results has exactly one consumer -- interpolate_bandstructure,
# on the electron-phonon path in dfpt/superconductivity -- and nothing in this suite reaches
# it. What can be asserted from here is the property that consumer depends on: V = u_opt .
# u_mlwf has orthonormal columns, so V^H V is the num_wann identity at every k of the mesh.
#
# The failure this catches is the one the data path invites. run_w90 leaves each rank holding
# its own k-points and zeros elsewhere, and store_gauge completes the mesh by summing over
# ranks; a k-point that sum misses stays at zero and gives the null matrix, a deviation of 1.
# Nothing else here would notice, because the operators are built from the local arrays and
# never from the completed copy -- the gauge in results is written and read by no one else.
#
# 1e-10 is ten orders of magnitude below that 1, and the runs sit at the rounding of a
# product of this size. Neither population is anywhere near the threshold.
GAUGE_UNITARY_TOL = 1.0e-10


# Real-space operator files written by <operators_r>, per test id. Their presence is
# asserted by the fixture; their contents are checked below.
_OP_R_FILES = ["WF1_hr.dat", "rspauli.1", "anglmomrs.1", "rssocmat.1", "wig_vectors"]
# The collinear no-SOC path writes one Hamiltonian per spin channel, and no spin-orbit
# operator. Spin and orbital are single files: melem_rspauli_collinear and
# melem_anglmom_collinear each assemble one 2N matrix out of both channels once they are
# wannierised. L has the same 2N shape as the spin operator -- block-diagonal, one block
# per gauge, and the cross-spin block identically zero because L acts on the spatial part
# alone.
_OP_R_FILES_2CH = ["WF1_hr.dat", "WF2_hr.dat", "anglmomrs.1",
                   "rspauli.1", "wig_vectors"]
# <export orbitrans="T"/> and juwip="T" do not copy the operator files: they decide where
# rs="T" writes them and under which name. The map is repeated here on purpose --
# this is the only thing that can fail if the Fortran side stops moving them, because a
# file that stays behind is simply a file the fixture does not find.
#
# orbitrans opens a relative input/ and INQUIREs for generic names; JuWIP opens w90files/
# and reads ours unchanged. A second channel keeps its own name either way: WF2_hr.dat has
# no counterpart in a code that wants one 2N basis.
ORBITRANS_DIR, JUWIP_DIR = "input", "w90files"
ORBITRANS_NAME = {"rspauli.1": "spin", "anglmomrs.1": "orbital", "rssocmat.1": "spin_orbit",
                  "WF1_hr.dat": "hoppings", "wig_vectors": "rpts",
                  "WF1_r.dat": "position", "WF1_bmn.dat": "bmn",
                  "WF1_cmn.dat": "cmn", "WF1_fmn.dat": "fmn"}
#> The four names below the first row were missing here while they were present in the
#> Fortran, and the omission could not fail: with WF1_r.dat absent from the map, op() asked
#> for input/WF1_r.dat -- which is exactly what the run left behind, because the Fortran
#> table had no entry for it either. A map repeated by hand agrees with the code it checks
#> only as long as both are right, so what is asserted below is also the CONTENT.
ORBITRANS_CASES = ("WannFeBcc", "WannSiDiamond", "WannMoS2")
JUWIP_CASES = ("WannPtSOCOps",)


def op(test_id, canonical):
    """Where this case leaves that operator file."""
    if test_id in ORBITRANS_CASES:
        return f"{ORBITRANS_DIR}/{ORBITRANS_NAME.get(canonical, canonical)}"
    if test_id in JUWIP_CASES:
        return f"{JUWIP_DIR}/{canonical}"
    return canonical


OPERATOR_FILES = {
    "WannPtSOCOps": _OP_R_FILES,
    "WannFeBccSOC":     _OP_R_FILES,
    "WannFeAFMColSOC": _OP_R_FILES,
    "WannFeAFMSOCOps": _OP_R_FILES,
    # Only <operator name="spin"/>: this case exists for the spin sum rule below, and
    # asking for the rest would cost time without adding coverage.
    "WannFeFMy": ["rspauli.1", "wig_vectors"],
    "WannFeBcc":        _OP_R_FILES_2CH,
    "WannFeAFMCol":     _OP_R_FILES_2CH,
    # Hamiltonian per spin channel and the orbital operator. No spin was asked for, so
    # there is no rspauli.1: this case is here for the mirror and the vacuum, and the
    # spin sum rule is already covered by the cases above.
    "WannMoS2": ["WF1_hr.dat", "WF2_hr.dat", "anglmomrs.1", "wig_vectors"],
    "WannAlN":  ["WF1_hr.dat", "WF2_hr.dat", "anglmomrs.1", "wig_vectors"],
    # WannFeBcc plus the exchange torque. Collinearly that operator is the cross-spin
    # block in the BLOCH basis -- the object the classic route writes as updown.perpmag,
    # byte for byte -- so it is not one of the O(R) files and has no R index.
    "WannFeBccTorque": _OP_R_FILES_2CH + ["updown.perpmag"],
    # Over spinors the same operator is three Cartesian components in real space, so
    # here it IS an O(R) file. No spin or orbital asked for: this case exists for the
    # perpendicularity identity and the rest is covered above.
    "WannFeTilt": ["WF1_hr.dat", "rstorque.1", "rshxc.1", "wig_vectors"],
}

# Which case exercises each flag of <export>, and what it has to leave behind. One flag per
# case, put where the case already holds what that writer needs: the projection list for
# orbitrans, a full-zone mesh for wannierberri and for the symmetrizer. Before this, six of the seven writers in the block ran in no test at
# all -- they were reachable only by hand, and only the symmetrizer was ever checked.
_W90_FILES = ["WF1.amn", "WF1.mmn", "WF1.eig"]
EXPORT_FILES = {
    # The only case that asks for the Wannier90 set on its own, and the only one of these
    # with two spin channels, so the per-channel seedname is exercised at the same time.
    "WannFeAFMCol":  _W90_FILES + ["WF2.amn", "WF2.mmn", "WF2.eig"],   # wannier90
    # orbitrans writes a directory, and the fixture lists what is inside it by relative
    # path. All five are named: orbitrans reads all five, and a missing one stops it
    # long after the run that should have produced it is gone.
    "WannFeBcc": [f"{ORBITRANS_DIR}/lattice", f"{ORBITRANS_DIR}/atom_centers",
                  f"{ORBITRANS_DIR}/wann_centers", f"{ORBITRANS_DIR}/N_wann_atom",
                  f"{ORBITRANS_DIR}/ndegen"],
    #> Here for the two formats no other export case carries: it asks for position and for
    #> cmn, so the operator the table above was missing a name for is the one this case
    #> writes, beside one that was already headerless. What it does NOT cover is the
    #> per-atom count -- see WannMoS2 below.
    "WannSiDiamond": [f"{ORBITRANS_DIR}/lattice", f"{ORBITRANS_DIR}/atom_centers",
                      f"{ORBITRANS_DIR}/wann_centers", f"{ORBITRANS_DIR}/N_wann_atom",
                      f"{ORBITRANS_DIR}/ndegen", f"{ORBITRANS_DIR}/hoppings",
                      f"{ORBITRANS_DIR}/position", f"{ORBITRANS_DIR}/cmn",
                      f"{ORBITRANS_DIR}/WF1_rpw.dat",
                      f"{ORBITRANS_DIR}/rpts",
                      #> writeTb and writeXyz, checked below. They are Wannier90's own
                      #> formats and carry no orbitrans name, so they keep ours inside the
                      #> consumer's directory -- which is what op() returns for them.
                      f"{ORBITRANS_DIR}/WF1_tb.dat",
                      f"{ORBITRANS_DIR}/WF1_centres.xyz"],
    #> The case that tells a per-atom count apart from a per-class one, which takes MORE
    #> THAN ONE atom group and nothing else: with a single group the index within the class
    #> IS the index in the cell, whatever the size of that group, so WannSiDiamond -- two
    #> equivalent atoms in one group -- comes out the same under either reading. This one
    #> has groups of one and two atoms, so the first atom of the second group is not atom
    #> one, and a count indexed by the within-class number lands in the wrong line and
    #> leaves the file a line short.
    #>
    #> Two spin channels as well, so the per-atom counts are summed over channels and the
    #> centres of the second are appended after the first.
    "WannMoS2": [f"{ORBITRANS_DIR}/lattice", f"{ORBITRANS_DIR}/atom_centers",
                 f"{ORBITRANS_DIR}/wann_centers", f"{ORBITRANS_DIR}/N_wann_atom",
                 f"{ORBITRANS_DIR}/ndegen"],
}

# Every artefact the block can write. A case that asked for none of them must come out
# WITHOUT them, and that is the half which makes the other half an assertion: the .amn and
# .mmn used to be written by any serial run whether or not the flag was set, so demanding
# them where the flag is on would have passed with the flag removed.
#> plotWF has no case of its own: on the default 40x40x40 grid it costs one wann_real per
#> grid point per band per k-point, which took WannAlN from 20 seconds to over nine
#> minutes -- too much for a suite that runs on every change, for a picture that feeds no
#> other code. What stays here is the half that is free: no case asks for it, so no case
#> may draw. The writer itself is checked by hand, with <export plotGrid="8 8 8"/>.
_PLOT_FILES = ("WF1_001.xsf", "WF1_001.vts", "WF2_001.xsf", "WF2_001.vts")
EXPORT_ARTEFACTS = sorted({name for names in EXPORT_FILES.values() for name in names}
                          | set(_PLOT_FILES)
                          | {f"{ORBITRANS_DIR}/{n}" for n in ORBITRANS_NAME.values()}
                          | {op(c, n) for c in JUWIP_CASES for n in _OP_R_FILES})

# The operator files in the generic O(R) format, the ones whose values can be read without
# knowing how many index columns they carry.
GENERIC_OP_FILES = ("rspauli.1", "anglmomrs.1", "rssocmat.1", "rstorque.1",
                    "rshxc.1")

# Of those, the ones whose Bloch matrix is hermitian, so that the real-space file has
# to obey O_ij(R) = conj(O_ji(-R)). rssocmat.1 is left out: over two collinear channels
# it is the 2N block form, whose off-diagonal halves are not adjoint to each other.
OP_R_HERM_FILES = ("rspauli.1", "anglmomrs.1", "rstorque.1", "rshxc.1")

# An operator that is conjugated with respect to the gauge it is paired with is invisible to
# every other check here: conj(O) is Hermitian when O is, keeps its eigenvalues, obeys the
# same sum rules and respects the same bounds. What it does break is the decay in real
# space, because the Wannier gauge is built in one convention and the operator arrives in
# the other. Measured over the thirteen cases, the on-site share runs 73-100 % for the spin,
# 86-99 % for the orbital and 73-91 % for the spin-orbit; the exchange torque has a single
# case and sits at 95 %. The two conjugation bugs this guards against left 13 % and 2 %.
# Fifty is the gap between the two populations, not a tolerance on any one of them.
ONSITE_MIN = 50.0

# Localization in R is gauge-dependent by construction: Omega_I is the invariant part of the
# spread and Omega_D + Omega_OD are not. Where the minimization leaves the gauge undetermined,
# the share at R = 0 reports which gauge the run landed in, not whether the operator decays.
#
# WannFeAFMCol is such a case. Its two spin channels reach the same Omega to nine decimals
# from gauges that leave 32-41 % at R = 0 and ones that leave 88 %, with the same L(k)
# behind both, so there the share says which gauge the run found and nothing more. Both of
# its operators move.
#
# The guard is kept rather than dropped, because the two conjugation bugs it was built for
# left 13 % and 2 %, well under the 32 % the wobble reaches here. A case that wobbles gets
# its own floor, below the wobble and above the bugs. The gauge-invariant rules further
# down -- hermiticity, the vanishing traces -- apply unchanged either way.
ONSITE_MIN_GAUGE_LABILE = {"WannFeAFMCol": 25.0}

# <w_0n|sigma_a|w_0n> is a Pauli expectation value on a normalized Wannier function, so
# |.| <= 1 holds elementwise -- for any gauge, which makes it basin-independent. This is
# the guard for the coarse-pass spin index: handing calc_abc the wrong (zMat, jspin)
# pairing leaves the bound violated by an order of magnitude (observed sigma_z ~ 14-19)
# while the run still completes and every other check stays green.
PAULI_BOUND = 1.0 + 1.0e-6


# Sum rule: for a non-magnetic system (jspins=1) time reversal forces Tr[sigma_a] over the
# Wannier manifold to vanish. This is what the missing spinor component broke -- it left every
# WF reporting +|up|^2 ~ +0.5, so the total came out at +9 for 18 WFs while every individual
# value stayed comfortably inside the Pauli bound. Gauge- and basin-independent.
SPIN_SUM_TOL = 0.05
# Non-magnetic, or antiferromagnetic with a sublattice-symmetric manifold: every component
# of the sum vanishes. WannFeAFMColSOC is the sharper of the two -- its WFs reach |sigma| =
# 0.993, so the cancellation to zero is not a small number made out of small numbers.
# WannFeAFMSOCOps is deliberately absent: its 36 WFs come from disentangling 72 bands, and
# that manifold does not respect the sublattice symmetry, so no exact rule applies.
# Without spin-orbit coupling H commutes with sigma.n, so every Bloch state is a pure
# spinor and |<s>| = 1 exactly, whatever the direction of the moment. That is physics, not a
# measured value, so this needs no reference number and never goes stale. FLEUR already
# prints the per-band expectation values; this only reads them.
#
# WannFeFMy is the one case with the moment off the xz-plane (alpha = pi/2). It is here
# because the azimuthal rotation of the spin operator carried the wrong sign and no test
# noticed: every other noco test has alpha = 0, where the broken term does not contribute.
# With that sign wrong the same run reported |<s>| = 0.0313.
PURE_SPINOR = ("WannFeFMy",)
PURE_SPINOR_TOL = 1.0e-3


NONMAGNETIC = ("WannPtSOCOps", "WannFeAFMColSOC", "WannFeAFMCol")

# Collinear magnet quantised along z (theta=phi=0): the longitudinal sum is the manifold's
# net moment and is free, but the two transverse ones must vanish. Same kind of exact,
# gauge-independent constraint as the non-magnetic rule, and it is the one that catches a
# mix-up between the spin channels in the jspins=2 branch of the coarse pass -- where the
# radial index is isp and the radial-integral slot is 2, neither of which WannPtSOCOps
# exercises. Components are 1=sigma_x, 2=sigma_y, 3=sigma_z.
COLLINEAR_Z = ("WannFeBccSOC", "WannFeBcc")

# Without spin-orbit coupling the 2N Pauli is assembled from two separately wannierised
# channels, so sigma_z is block-diagonal and orthonormality within each channel fixes its
# R=0 diagonal at exactly +/-1 -- nw of each. That is sharper than the Pauli bound: it pins
# the value instead of bounding it, and it is what a broken gauge rotation of the cross-spin
# overlap would fail. Only sigma_z: the transverse components live entirely in the
# off-diagonal blocks, so their diagonal is zero by construction.
# --- Wannier interpolation ----------------------------------------------------------
#
# The assertion that carries it is reference-free and basin-independent: Wannier
# interpolation is EXACT on the mesh it was built from. H_W(k) = V^dagger diag(eig) V is a
# unitary rotation of the input eigenvalues, so its spectrum IS the input spectrum, and the
# k -> R -> k round trip is the identity on the original mesh. Interpolating onto w222 --
# the wannierisation mesh itself -- must therefore reproduce the eigenvalues that the same
# run wrote into out.xml, whatever basin the wannierisation fell into.
#
# It holds only without disentanglement: with num_bands > num_wann the Hamiltonian is built
# from the projected eigval2 rather than from eig. WannFeBccInterp has 6 bands for 6 Wannier
# functions, which is why it is the case that carries this.
INTERP_EXACT = {"WannFeBccInterp": (5, 10)}          # test id -> (minBand, maxBand)
# Worst measured deviation 4.3e-9 over 8 k-points and both spin channels -- half of the last
# digit of the f14.8 output. The residual is print rounding, not arithmetic.
INTERP_EXACT_TOL = 1.0e-8

# One file per interpolation driver, for every declared output domain and every wannierised
# spin channel. Absence is the check: a driver that silently stops writing is otherwise
# invisible, since every value test below would pass on a file that is not there.
INTERP_FILES = {
    #> The torque interpolates only with spinors, so this case writes ONE channel and the
    #> names carry no _spin suffix. Measured, not assumed: guessing "_spin1" here would
    #> have made the assertion below fail for the wrong reason.
    "WannFeTilt": ["WF1_interp.hdf"],
    #> Collinear 2N + SOC: l_spinors is true because l_soc is, so ONE channel is written
    #> and the name carries no _spin suffix. Measured, not assumed.
    "WannFeBccSOC": ["WF1_interp.hdf"],
    "WannFeBccInterp": [
        "WF1_interp.hdf", "WF2_interp.hdf",
    ] + [# The only A(R) written: the WYSV A^(W)(R) that feeds the Berry curvature and the
         # anomalous velocity. Presence only, no value is checked here.
         "WF1_r.dat", "berry_centre_check.dat",
         # B(R) = <0n|H r|Rm>. NO numerical reference exists: nothing here says the
         # values are right, only that the operator still runs and still writes
         # something. What would pin it down is that B is linear in the eigenvalues,
         # so shifting the spectrum by a constant must move B by that constant times
         # A(R) -- and A is anchored. Until that test exists, this is presence only.
         "WF1_bmn.dat", "WF2_bmn.dat",
         # C(R) and F(R) of the modern theory. No external reference exists -- no other
         # code writes these -- but both now answer to O_ab(R) = O_ba(-R)^dagger below,
         # which is not a formality: it separates them, F exactly and C at 1.3e-3.
         "WF1_cmn.dat", "WF2_cmn.dat", "WF1_fmn.dat", "WF2_fmn.dat"],
}

# The velocity must be checked on the FINE path and nowhere else: every point of w222 is a
# high-symmetry point, where dE/dk vanishes by symmetry, so a file of zeros is the correct
# answer there. The _plane domain is the 240-point path-2 list.
VELOCITY_FINE = {"WannFeBccInterp": ("WF1_interp.hdf", "/plane/velocity")}

# WannFeBccSOC interpolates the spin-orbit operator on w222 -- the very mesh it was
# wannierised on, so num_wann == num_bands == 12 and nothing is discarded. Two exact
# statements pin the driver down, and neither needs a reference value nor rssocmat.1,
# whose format JuWIP and orbitrans read and which is left alone on purpose:
#
#   AN l=0 PROJECTION CARRIES NO SPIN-ORBIT. <s|xi L.S|s> vanishes identically, because
#   L = 0 for l = 0, and this case asks for a single <wannierproj l="0">, which with
#   spinors is two states. Measured: two of the 96 values come out at 4.6e-14 and
#   2.6e-14 eV, at one and the same k, against 0.114 eV for the largest of the rest --
#   eleven orders down, so these are structural zeros and not small numbers. At one k
#   only: elsewhere the energy ordering mixes the s character in and nothing is left to
#   assert.
#
#   SYMMETRY-EQUIVALENT k MUST AGREE DIGIT FOR DIGIT. The 2x2x2 mesh falls into the stars
#   {0}, {1,6}, {2,3,4,5}, {7}, and the measured agreement is 1e-13. A wrong phase on an
#   R vector breaks that degeneracy while leaving every value finite and plausible --
#   exactly the failure a tolerance on the values themselves cannot see.
SOC_INTERP = {"WannFeBccSOC": ("WF1_interp.hdf", "/default/spinOrbit")}
SOC_INTERP_ZEROS = 2                   # one l=0 projection x two spinor components
SOC_INTERP_ZERO_TOL = 1.0e-10          # measured 4.6e-14; the rest start at 1.1e-3
SOC_INTERP_STARS = [(1, 6), (2, 3), (2, 4), (2, 5)]
SOC_INTERP_STAR_TOL = 1.0e-9           # measured 1.1e-13

# One file now holds what used to be one .dat per quantity per domain, so counting files no
# longer catches a driver that quietly stops writing one of them. The datasets are counted
# instead, which is the same check at the level the data moved to.
#> src/libraries/fleurinput/constants.f90, so the conversion here and the one the writer
#> applied are the same number rather than two roundings of it.
HARTREE_IN_EV = 27.211386245988
#> Same source, same reason: the writers convert with this number, so comparing against a
#> rounding of it would put the tolerance at the wrong place.
BOHR_IN_ANG = 0.529177210903

INTERP_DATASETS = {
    "WannFeTilt": {"WF1_interp.hdf": ["/default/kdist", "/default/energy",
                                      "/default/exchangeTorque"]},
    "WannFeBccInterp": {
        "WF%d_interp.hdf" % ch: ["/%s/%s" % (dom, ds)
                                 for dom in ("default", "plane", "grid")
                                 for ds in ("kdist", "energy", "orbital", "velocity",
                                            "berryCurvature")]
        for ch in (1, 2)
    },
}

# <export writeTb="T" writeXyz="T"/>: the two Wannier90-side formats, which restate what
# the operator files already hold. That redundancy IS the test -- the same H(R) and the same
# A(R) leave the run twice, through two writers with two unit contracts, so the two
# renderings can be compared entry by entry with no reference and no second code.
#
# WHAT THAT CATCHES AND NOTHING ELSE DOES: the arrays these writers read are NOT in uniform
# atomic units. ham_r is in Hartree, aw_r is ALREADY in Angstrom and cell%amat is in Bohr,
# because wgauge_write_realspace converts in its 'hr' branch and not in its 'r' one. So a
# writer that treats them alike is wrong by 27.2 on the energies or by 0.529 on the
# positions -- and every other check here survives it: H(R)/27.2 is still Hermitian, still
# decays, and still has the trace symmetry the suite asserts. Measured both ways on this
# writer while it was being built: 1.0e+01 on H with the energy factor missing, 6.1e-01 on
# A with a length factor that should not be there, against the 5.0e-07 below.
#
# THE TOLERANCE IS THE FILE, NOT THE PHYSICS. hoppings and position are written as f12.6,
# so a value can differ from the _tb.dat's E15.8 rendering by up to 5e-7 for rounding alone;
# measured 5.000e-07, exactly that floor. 1.5e-6 is three times it, which leaves four orders
# to the smallest real failure above.
TB_CASES = ("WannSiDiamond",)
TB_TOL = 1.5e-6
#> The lattice is compared against the out.xml, which is outside wannierlib altogether. It
#> pins the SCALE and not the orientation: amat is symmetric in a face-centred cell, so a
#> transposed lattice reads back identical here. That is deliberate -- the row order is
#> already asserted by structural_check_lattice_rows and by the cases with a screw axis --
#> and the factor is what this one is for.
TB_LATTICE_TOL = 1.0e-8
#> The .xyz against the centres Wannier90 printed, which the out file states to six
#> decimals: 5e-7 of rounding, measured 5.000e-07.
TB_XYZ_TOL = 1.5e-6

SIGMA_Z_UNIT = ("WannFeBcc", "WannFeAFMCol")
SIGMA_Z_TOL = 1.0e-8


# anglmomrs.1 holds L(R). Two things are checked, both reference-free.
#
# L(R=0) is a matrix of <w_0i|L|w_0j> and must be hermitian, whatever the gauge.
L_HERM_TOL = 1.0e-10

# O_ab(R) = O_ba(-R)^dagger for the two Cartesian-pair tensors, the identity
# m_wgauge_coeff_tensor names as one of the two that back F while asking nothing of C.
# The two numbers differ because the files do: measured on WannFeBccInterp, F satisfies
# it to the last bit in both spin channels, while C lands between 1.3e-3 and 1.7e-3 of
# max|C|. That spread is across the two spin channels AND across rank counts -- the run
# is not bit-reproducible -- so the tolerance clears the worst of it by three rather than
# pinning one number that the next run would not reproduce.
#
# C is not expected to reach F's number as things stand. The identity it is assembled
# from, <u_k+b1|H_k|u_k+b2> = E_k+b1 M - b1.Pi - (b1^2/2) M, is not symmetric under
# b1 <-> b2: the eigenvalue and the Pi term both single out b1. Tightening this tolerance
# is what a symmetric assembly would have to earn.
TENSOR_HERM_TOL = {"_fmn.dat": 1.0e-12, "_cmn.dat": 5.0e-3}
# The trace over the manifold is gauge-invariant (a unitary mixing of the WFs leaves it
# alone), so it is a basin-independent quantity like Omega_I, and symmetry fixes it:
# spin-orbit coupling ties L to S but does not by itself produce a net orbital moment.
# Breaking time reversal does. A collinear magnet along z may therefore carry L_z, but
# its transverse components must vanish; an antiferromagnet with a sublattice-symmetric
# manifold must give zero in all three.
L_SUM_TOL = 1.0e-4
L_TRANSVERSE_ZERO = ("WannFeBccSOC",)
# WannFeBcc has no spin-orbit coupling at all, so nothing ties L to the lattice and all
# three traces vanish -- for a sharper reason than the antiferromagnet's cancellation: the
# Bloch states are real, and L is imaginary in a real basis, so the gauge-invariant trace is
# exactly zero even though the individual |<w_n|L|w_n>| are not (the Wannier gauge is
# complex). num_wann == num_bands == 6, so the caveat below does not apply.
L_SUM_ZERO = ("WannFeAFMColSOC", "WannFeBcc", "WannFeAFMCol")


# T = -(s x m_hat), so T.m_hat vanishes identically -- a rule with no reference attached,
# which is what makes it worth asserting: it cannot go stale and it fails on a sign in the
# Pauli assembly, on blocks taken in the conjugate convention, and on an axis that does not
# match the one the blocks were rotated into.
#
# IT IS ONLY A TEST OFF THE CARTESIAN AXES. With m_hat = z the third component is computed
# as -(s_x*0 - s_y*0): zero by arithmetic, without ever reading s, and the projection is
# then exactly 0.0 whatever the assembly did. Measured both ways on this case -- 0.000E+00
# at beta=0 against 1.36E-16 at beta=0.9 -- so a passing check at beta=0 says nothing. The
# moment here is at alpha=0.6, beta=0.9, where m_hat = (0.647, 0.442, 0.622) has no zero
# component and the projection is a cancellation of six non-zero terms.
#
# The tolerance is set by the FILE, not by the physics: O(R) is written with eight
# decimals, so with |T|max = 3.4e-2 the ratio cannot resolve below 3e-7. Measured residual
# 2.2e-7, right at that floor; with the sign of T_x flipped it is 1.1e+00, so the margin
# to a real error is six orders.
TORQUE_PERP = {"WannFeTilt": (0.6, 0.9)}      # (alpha, beta) of <nocoParams>
# <T>_nn on the interpolated bands VANISHES in this case, and that is the prediction rather
# than an empty file: both atoms share (alpha, beta) and l_soc="F", so the moment is collinear
# and the eigenstates are eigenstates of sigma.m_hat. Then <s> || m_hat and <T> = -<s> x m_hat
# is zero exactly. What keeps this from being a check on a file of zeros is the energy column
# of the same rows, asserted beside it: that is what proves the driver ran at all.
# To exercise a NON-zero interpolated torque the case needs SOC, which tilts <s> off m_hat.
TORQUE_INTERP_ZERO = ("WannFeTilt",)
TORQUE_INTERP_ZERO_TOL = 1.0e-8
TORQUE_PERP_TOL = 1.0e-6

# O_ij(R) = conj(O_ji(-R)) for the real-space operators, as a share of max|O|. Both files
# satisfy it to the last bit over all of their 34992 and 104976 entries, because the gauge
# rotation V^dagger O V preserves the hermiticity the Bloch matrix already has and the
# Fourier sum carries it into R, so the bound is the file's eight decimals and not a
# physical scale.
#
# What this does and does not separate, measured on WannFeTilt rather than assumed: bcc Fe
# has inversion, so O_ij(R) = O_ij(-R) holds exactly here and the R index is not under test
# -- the residual is the same whether the partner is looked up at R or at -R. For rshxc.1 it
# is weaker still, since that matrix comes out real and symmetric (|O_ij(R) - O_ji(R)| is
# zero too), which every permutation of the indices satisfies; there the assertion bounds
# arithmetic drift and nothing about indexing. rstorque.1 is not symmetric in the band pair
# (5.9e-2 of max|T|), so for that file the conjugate-transpose is a real constraint.
# Telling an index swap from a conjugation dropped on the rotation needs a case without
# inversion, which the suite does not have.
#
# The reason to assert it anyway is that hxc0 has no other check: melem_check_matrix looks
# at it for ikpt == 1 alone and only reports, discarding l_ok, so nothing fails today when
# the matrix stops being hermitian. What guards rshxc.1 against a wrong index layout is not
# this bound but the two it inherits from GENERIC_OP_FILES -- 95.02 % of |O(R)|^2 at R = 0,
# which a broken gauge delocalises, and the entries not being all zero.
OP_R_HERM_TOL = 1.0e-7


# positionPw90 writes A(R) in the postw90 convention: Eq. (44) on the diagonal as well, and
# A <- (A + A^dagger)/2 at each k. That symmetrisation is what makes the pair identity exact
# here while the plain position only satisfies it to 1.04e-1 of max|A| on this same case, so
# a tolerance between the two separates the convention from its absence rather than
# measuring noise. It is the operator's signature, and nothing else in the suite reads it.
RPW_HERM_TOL = 1.0e-10
# And the two files have to stay DIFFERENT. Both come out of wgauge_build_berry_aw_r, told
# apart by one argument, l_pw90. If that argument stopped arriving, positionPw90 would write
# a copy of position: still present, still decaying, still a valid A(R), and accepted by
# every other check here. Measured |rpw - r| / |r| = 0.58 on WannSiDiamond and 0.29 on bcc Fe
# with SOC, against exactly 0 for a copy, so the bound sits an order of magnitude below.
RPW_DISTINCT_MIN = 0.05


# sum_k Tr(M M+) of the cross-spin block, pinned loosely on purpose. The trace is invariant
# under a unitary rotation within either spin's degenerate multiplets, but that is not the
# only freedom a run has. Measured on this case at w222, itmax=1, changing nothing but the
# toolchain and the parallel layout, as (ranks, threads) -> value:
#
#   ifx 2026.1.0   (1,1) 5.197337e-02   (1,20) 5.191069e-02
#                  (2,1) 5.193487e-02   (2,20) 5.188908e-02
#   ifx 2025.0.1   (1,1) 5.204809e-02   (1,20) 5.204118e-02
#                  (2,1) 5.198472e-02   (2,20) 5.204978e-02
#
# The reduction order reaches the density that itmax=1 diagonalises, so the compiler moves
# this as much as the rank count does: 1.4e-3 between the two toolchains at a fixed layout,
# 1.6e-3 across layouts within one. The value above is the first row, and one percent covers
# the whole table with room to spare -- including gfortran at the two threads the CI uses,
# which no tolerance tied to one toolchain would survive. That makes this an order check and
# not a reference: a conjugation or an index slip in the cross-spin block moves it by orders.
PERPMAG_TRACE = {"WannFeBccTorque": 5.197337e-02}
PERPMAG_TRACE_TOL = 1.0e-2
# Both rules need num_wann == num_bands. A disentangled manifold does not inherit time
# reversal, so the sum over it is not the physical moment: on w222 every k is its own
# time-reversal partner, the cancellation has to happen within each k, and that needs the
# selected subspace to be T-invariant. It is not -- with Kramers doublets, keeping one
# combination of a degenerate pair leaves Omega_I unchanged, so the minimum is degenerate
# exactly at the edge of the subspace and nothing steers the iteration to the symmetric
# solution. Measured on Pt at fixed num_wann = 20, changing only whether there is anything
# to select: 20 bands for 20 WFs gives 1e-8 in all three components (and in the spin sums),
# 36 bands for 20 WFs gives (+0.029, +0.037, +0.075). The individual |L_nn| are larger in
# the first case, so this is cancellation, not small numbers.
#
# Hence WannPtSOCOps (36 -> 18) and WannFeAFMSOCOps (72 -> 36) are excluded, and the two
# that are listed have num_wann == num_bands. The same caveat applies to the spin sums
# above: WannPtSOCOps only passes NONMAGNETIC on tolerance (0.008, 0.011, 0.001), not by
# cancelling.


@pytest.mark.fleur
@pytest.mark.wannierlib
@pytest.mark.parametrize(("dir", "desc", "cmdline", "mpi_procs"), all_tests)
def test_wannier(dir, desc, cmdline, mpi_procs, default_fleur_test, grep_number):
    """Run the wannierlib test and, on top of the default out.xml checks, verify the
    gauge-invariant spread Omega_I, tight, with Omega >= Omega_I beside it. Tests that
    request <operators_r> or <export> also get what those wrote checked."""
    test_id = dir.split("/")[-1]
    want_files = [op(test_id, f) for f in OPERATOR_FILES.get(test_id, ())]
    want_files += INTERP_FILES.get(test_id, [])
    want_files += EXPORT_FILES.get(test_id, [])
    res = default_fleur_test(dir, files=want_files or None,
                             cmdline_args=cmdline, mpi_procs=mpi_procs)

    #> The interpolation puts every quantity of every domain in one file per spin channel,
    #> so the file being there says much less than a missing .dat used to. What a driver
    #> stopping mid-way looks like now is a dataset that is not in it, and that is what is
    #> counted here -- before any value below is read out of it.
    for fname, want_ds in INTERP_DATASETS.get(test_id, {}).items():
        have = interp_datasets(res[fname])
        if have is None:
            pytest.skip("no h5dump, so the interpolation output cannot be read")
        missing = [d for d in want_ds if d not in have]
        assert not missing, (
            f"{fname} is missing {missing}. It holds {sorted(have)}, so the pass wrote the "
            f"file and then stopped short of what the run asked for")

    #> The two-index tensors answer to O_ab(R) = O_ba(-R)^dagger, which holds because
    #> r_a, r_b and H are hermitian. Nothing else in the testset reads a value out of
    #> these two files, so without this they are presence-only and a change in
    #> wgauge_coeff_tensor moves them unnoticed.
    for fname in [f for f in INTERP_FILES.get(test_id, ()) if f[-8:] in TENSOR_HERM_TOL]:
        got = cart2_pair_hermiticity(res[fname])
        assert got is not None, (
            f"{fname}: the R set is not closed under R -> -R, or the file holds no row in "
            f"the cart2 layout, so the identity cannot be read out of it")
        worst, median, nrpts, num_wann = got
        tol = TENSOR_HERM_TOL[fname[-8:]]
        assert worst < tol, (
            f"{fname}: O_ab(R) and O_ba(-R)^dagger differ by {worst:.3e} of max|O| over "
            f"{nrpts} R-vectors and {num_wann} Wannier functions (median {median:.3e}, "
            f"tol {tol}). r_a, r_b and H are hermitian, so conjugating must swap both "
            f"Cartesian indices, swap both band indices and send R to -R")

    expected = set(EXPORT_FILES.get(test_id, ()))
    #> A consumer element renames and moves what rs="T" asked for, and only that. A
    #> run that asks for three operators gets three files: nothing stands in for the one
    #> it did not ask for. WannFeBcc asks for no spinOrbit, so input/spin_orbit is in the
    #> census above and in no expected set, which is what turns that into an assertion.
    expected.update(op(test_id, f) for f in OPERATOR_FILES.get(test_id, ()))
    #> How many channels a run writes is a property of the run -- a collinear jspins=2 case
    #> wannierises each channel on its own -- and not of the flag, so a case that exports the
    #> set at all may leave the second channel beside the first. Asserted by name where it is
    #> expected (WannFeAFMCol), tolerated here rather than listed per case.
    if expected & set(_W90_FILES):
        expected.update("WF2." + ext for ext in ("amn", "mmn", "eig"))
    for name in EXPORT_ARTEFACTS:
        if name not in expected:
            assert name not in res, (
                f"{name} was written although this case asks for no such export. The flag "
                f"in <export> is what decides, and a writer that runs anyway puts files no "
                f"one wanted beside the run -- the .mmn of a large mesh is hundreds of "
                f"megabytes of text, which is the whole reason these are opt-in")

    #> A matrix the transport code reads is taken with list-directed input from the first
    #> line, so a Wannier90 header reaching it is a syntax error in the middle of a run --
    #> and in a file whose leading columns still parse as numbers it would be worse than an
    #> error: plausible values and no complaint. Asserting that the FIRST line is data
    #> catches the class rather than the case, for whichever operator wrote the file.
    for name in (f"{ORBITRANS_DIR}/{n}" for n in ("hoppings", "position", "bmn")):
        if name not in res:
            continue
        with open(res[name]) as fh:
            head = fh.readline().split()
        assert len(head) >= 7 and all(w.lstrip("-").isdigit() for w in head[:5]), (
            f"{name} opens with {' '.join(head[:6])!r} rather than a data line. The "
            f"consumer reads it from line one and has nothing to skip a header with")

    #> ndegen is a file of its own precisely because the block it used to sit in is
    #> ceil(N_R/15) lines wide: a reader that skips a fixed count instead gets it right for
    #> one N_R and silently wrong for the next. One value per R-vector is the check.
    if f"{ORBITRANS_DIR}/ndegen" in res:
        degen = open(res[f"{ORBITRANS_DIR}/ndegen"]).read().split()
        n_rpts = sum(1 for line in open(res[f"{ORBITRANS_DIR}/rpts"]) if line.split())
        assert len(degen) == n_rpts, (
            f"ndegen holds {len(degen)} values for the {n_rpts} R-vectors in rpts")

    #> The per-atom Wannier counts, checked against the two files written beside them so
    #> that nothing here is a number to keep up to date: one count per atom of the cell,
    #> and together they account for every Wannier function.
    #>
    #> A projection carries its atom as (ntype, atom) with `atom` counting within the
    #> equivalence class of its type. Reading that as the index of the atom in the cell
    #> agrees with this file exactly when there is ONE atom group, because only then is
    #> firstAtom of every group 1 -- and the size of that group does not matter. So the
    #> case that makes these two assertions bite is WannMoS2, with its groups of one and
    #> two atoms, and not a single group holding two.
    if f"{ORBITRANS_DIR}/N_wann_atom" in res:
        counts = [int(v) for v in open(res[f"{ORBITRANS_DIR}/N_wann_atom"]).read().split()]
        n_at = sum(1 for line in open(res[f"{ORBITRANS_DIR}/atom_centers"]) if line.split())
        n_wf = sum(1 for line in open(res[f"{ORBITRANS_DIR}/wann_centers"]) if line.split())
        assert len(counts) == n_at, (
            f"N_wann_atom holds {len(counts)} counts for the {n_at} atoms of atom_centers. "
            f"orbitrans reads one per atom and runs off the end of a shorter file")
        assert sum(counts) == n_wf, (
            f"N_wann_atom accounts for {sum(counts)} of the {n_wf} Wannier functions "
            f"listed in wann_centers")

    if test_id in TB_CASES:
        lattice, nw, nrpts, ndegen, ham, pos = tb_file(res[op(test_id, "WF1_tb.dat")])

        #> Structure first, against the files the consumer reads the same R vectors from.
        #> rpts carries `index, R(1:3), degeneracy`, so columns one to three are the vector.
        rpts = [[int(v) for v in line.split()]
                for line in open(res[f"{ORBITRANS_DIR}/rpts"]) if line.split()]
        assert nrpts == len(rpts), (
            f"WF1_tb.dat declares {nrpts} R-vectors and rpts lists {len(rpts)}. Both come "
            f"from the same Wigner-Seitz construction in the same run")
        degen = [int(v) for v in open(res[f"{ORBITRANS_DIR}/ndegen"]).read().split()]
        assert ndegen == degen, (
            f"WF1_tb.dat and ndegen disagree on the degeneracies. A consumer divides by "
            f"them, so the same H(R) read through the two files is two different operators")
        want_r = [tuple(r[1:4]) for r in rpts]
        assert sorted({k[0] for k in ham}) == sorted(want_r), (
            "the R-vectors of the H block of WF1_tb.dat are not those of rpts")
        assert sorted({k[0] for k in pos}) == sorted(want_r), (
            "the R-vectors of the A block of WF1_tb.dat are not those of its own H block")

        #> The lattice, in Angstrom by the format's definition, against the cell the run was
        #> given. See TB_LATTICE_TOL: this is the scale and not the row order.
        #> ANCHORED INSIDE the bravaisMatrix element, and that is not fussiness: the out.xml
        #> of this case holds 49 <row-1> elements and the FIRST of them belong to the
        #> symmetry operations, which is what an unanchored search returns. Those rows carry
        #> four fields -- three integers and a translation -- so zipping them against a
        #> lattice vector truncates to three and compares a rotation to the cell without a
        #> word. The width is asserted too, which catches the same mistake on its own.
        cell = re.search(r"<bravaisMatrix>(.*?)</bravaisMatrix>",
                         open(res["out.xml"]).read(), re.S)
        assert cell, "no bravaisMatrix in out.xml to check the lattice against"
        rows = re.findall(r"<row-\d>([^<]*)</row-\d>", cell.group(1))
        amat = [[float(v) for v in row.split()] for row in rows]
        assert len(amat) == 3 and all(len(r) == 3 for r in amat), (
            f"the bravaisMatrix of out.xml reads back as {[len(r) for r in amat]} fields "
            f"per row rather than three by three")
        worst = max(abs(a - b * BOHR_IN_ANG)
                    for ra, rb in zip(lattice, amat) for a, b in zip(ra, rb))
        assert worst < TB_LATTICE_TOL, (
            f"WF1_tb.dat's lattice is {worst} Angstrom from the out.xml cell converted from "
            f"Bohr. The _tb.dat format is in Angstrom and cell%amat is in Bohr, so the one "
            f"factor this line checks is the one that was missing (tol {TB_LATTICE_TOL})")

        #> And the values, against the same operators written by the other writer. Keyed
        #> identically by both readers, so this is entry by entry over every R and band pair.
        for canonical, block, ncomp, unit in (("hoppings", ham, 1, "eV"),
                                              ("position", pos, 3, "Angstrom")):
            other = or_matrix(res[f"{ORBITRANS_DIR}/{canonical}"], ncomp)
            assert set(block) == set(other), (
                f"WF1_tb.dat and {canonical} do not hold the same (R, i, j) entries")
            worst = max(max(abs(a - b) for a, b in zip(block[k], other[k])) for k in block)
            peak = max(max(abs(v) for v in block[k]) for k in block)
            #> Without this the three assertions above are satisfied by a file of zeros,
            #> which is what a writer that opened the file and wrote no numbers leaves.
            assert peak > 0.0, (
                f"every entry of WF1_tb.dat is zero next to a {canonical} that is not")
            assert worst < TB_TOL, (
                f"WF1_tb.dat and {canonical} disagree by {worst} over max {peak} on the "
                f"same operator of the same run. Both are in {unit}; a ratio of 27.2 is the "
                f"Hartree conversion and one of 0.53 the Bohr conversion, applied by one "
                f"writer and not the other (tol {TB_TOL}, the f12.6 rounding of "
                f"{canonical})")

        #> The .xyz: one line per Wannier centre and one per atom of the cell, the centres
        #> against what Wannier90 itself printed rather than against another file of ours.
        declared, xyz = xyz_rows(res[op(test_id, "WF1_centres.xyz")])
        atom_rows = [line.split() for line in open(res[f"{ORBITRANS_DIR}/atom_centers"])
                     if line.split()]
        n_at = len(atom_rows)
        assert declared == len(xyz) == nw + n_at, (
            f"WF1_centres.xyz declares {declared} and holds {len(xyz)} entries, against "
            f"{nw} Wannier centres and {n_at} atoms. A viewer reads the count and stops "
            f"there, so a short file is a picture missing atoms and no error")
        assert [row[0] for row in xyz[:nw]] == ["X"] * nw, (
            f"the first {nw} entries of WF1_centres.xyz are not the Wannier centres: "
            f"Wannier90 marks them X and the atoms follow with their element symbol")
        assert all(row[0] != "X" for row in xyz[nw:]), (
            "an atom of WF1_centres.xyz is marked X, so it would be read as a centre")
        runs = w90_centres(res["out"])
        assert runs, (
            "no Final State block in the out file, so the centres the .xyz claims cannot "
            "be checked against the ones Wannier90 ended on")
        assert len(runs[0]) == nw, (
            f"Wannier90's final state lists {len(runs[0])} centres for the {nw} the "
            f"_tb.dat declares")
        worst = max(abs(a - b) for row, centre in zip(xyz[:nw], runs[0])
                    for a, b in zip(row[1:], centre))
        assert worst < TB_XYZ_TOL, (
            f"WF1_centres.xyz is {worst} Angstrom from the centres of Wannier90's final "
            f"state. They come from it already in Angstrom and go out unchanged, so this "
            f"is where a length factor applied to them would show (tol {TB_XYZ_TOL})")
        #> The atoms, in Angstrom, against the same positions the consumer's file carries in
        #> the dialect's own unit -- which for orbitrans is Bohr. The .xyz deliberately does
        #> not follow the dialect, and that disagreement is the assertion.
        worst = max(abs(a - float(b) * BOHR_IN_ANG)
                    for row, cols in zip(xyz[nw:], atom_rows)
                    for a, b in zip(row[1:], cols[1:4]))
        assert worst < TB_LATTICE_TOL, (
            f"the atoms of WF1_centres.xyz are {worst} from atom_centers converted from "
            f"Bohr. .xyz is Angstrom by definition of the format whatever the consumer "
            f"reads, so it takes no dialect factor (tol {TB_LATTICE_TOL})")

    omega_i_got = ()
    if test_id in EXPECTED_OMEGA_I:
        # A tuple means the run wannierises more than once -- one collinear spin channel
        # after the other -- so every value is checked, in the order they are written.
        refs = as_tuple(EXPECTED_OMEGA_I[test_id])
        omega_i_got = last_n(grep_number(res["out"], "Omega I", split="=", res_index=None),
                              len(refs))
        for ch, (ref, omega_i) in enumerate(zip(refs, omega_i_got), start=1):
            assert abs(omega_i - ref) < OMEGA_I_TOL, (
                f"gauge-invariant spread Omega_I {omega_i} of channel {ch} deviates from "
                f"reference {ref} (tol {OMEGA_I_TOL})")

    # Omega = Omega_I + Omega_OD with Omega_OD >= 0. An identity, so it holds whatever
    # basin the run found -- and it is what stops a run that computed nothing from passing
    # a comparison against spreads it produced itself.
    if omega_i_got:
        got = last_n(grep_number(res["out"], "Omega Total", split="=", res_index=None),
                      len(omega_i_got))
        for ch, (omega_i, omega) in enumerate(zip(omega_i_got, got), start=1):
            assert omega >= omega_i - OMEGA_I_TOL, (
                f"total spread Omega {omega} of channel {ch} is below its own invariant part "
                f"Omega_I {omega_i}, which is impossible: Omega = Omega_I + Omega_OD")

    # Not scoped to a case list: every wannierised run hands its gauge over, so every case
    # reports, and a case that does not is itself the finding.
    devs = gauge_unitarity(res["out"])
    assert devs, (
        "no 'wannierlib gauge' line in the output, so store_gauge never ran and the "
        "matrices the electron-phonon interpolation reads were never completed over the "
        "mesh -- that path would read whatever the previous run left, or nothing")
    for spin, dev in devs:
        assert dev < GAUGE_UNITARY_TOL, (
            f"spin {spin}: max |V^H V - 1| = {dev} over the full mesh, but V = u_opt . "
            f"u_mlwf has orthonormal columns at every k by construction (tol "
            f"{GAUGE_UNITARY_TOL}). A value near 1 is a k-point the rank sum left at zero, "
            f"not a tolerance to widen")

    # Omega_total is NOT compared against the reference, at any tolerance. Which of the
    # near-degenerate MLWF minima the iteration reaches follows the order of the
    # floating-point reductions, and that order is a property of the BUILD. Measured on
    # WannFeAFMColSOC, same source and same input: the CI's gfortran build lands at
    # 17.1917 and an ifx 2026.1 build at 22.1193, 2.5 % and 25.4 % from the reference.
    # Both are clean minima -- no Wannier function above 3.47 Ang^2, against the 4 Ang^2
    # the house asks -- and Omega_I is identical to its last printed digit in both. So a
    # bound here cannot separate a bad run from a different compiler, and it reddens the
    # pipeline for whoever does not build the way the reference was made.
    #
    # What carries the weight instead: Omega_I above, tight, because it is gauge-invariant
    # and the subspace is what the physics fixes; and Omega >= Omega_I, which is an
    # identity and so holds in any basin while still catching a run that computed nothing.

    if test_id in OPERATOR_FILES:
        # Every other rule here is an upper bound -- the Pauli bound, the vanishing spin
        # sums, the vanishing orbital traces -- and a file of zeros satisfies all of them,
        # so an operator that computes nothing passes every check made on its output.
        onsite_floor = ONSITE_MIN_GAUGE_LABILE.get(test_id, ONSITE_MIN)
        for name in [f for f in OPERATOR_FILES[test_id] if f in GENERIC_OP_FILES]:
            assert onsite_weight(res[op(test_id, name)]) > onsite_floor, (
                f"{name}: only {onsite_weight(res[op(test_id, name)]):.2f} % of |O(R)|^2 sits at R = 0 "
                f"(expected above {onsite_floor}). The operator no longer decays in real "
                f"space, which is what a conjugation convention that disagrees with the "
                f"gauge looks like -- and nothing else in this file would see it.")
            assert nonzero_entries(res[op(test_id, name)]) > 0, (
                f"{name}: every entry is zero, so the operator wrote a correctly shaped "
                "file with nothing in it")

        for name in [f for f in OPERATOR_FILES[test_id] if f in OP_R_HERM_FILES]:
            got = pair_hermiticity_r(res[op(test_id, name)])
            assert got is not None, (
                f"{name}: the R set is not closed under R -> -R, or every entry is zero, so "
                f"the hermiticity identity cannot be read off this file")
            worst, median, nrpts, num_wann = got
            assert worst < OP_R_HERM_TOL, (
                f"{name}: worst |O_ij(R) - conj(O_ji(-R))| is {worst:.3e} of max|O| over "
                f"{nrpts} R and {num_wann} functions (median {median:.3e}, tol "
                f"{OP_R_HERM_TOL}). The operator is built from a hermitian Bloch matrix by "
                f"V^dagger O V, which preserves that. See OP_R_HERM_TOL for what this "
                f"separates: with inversion in the cell the R index is not under test, and "
                f"for a real symmetric file neither is the band pair")

    if "rspauli.1" in OPERATOR_FILES.get(test_id, ()):
        worst = rspauli_r0_diagonal_max(res[op(test_id, "rspauli.1")])
        assert worst < PAULI_BOUND, (
            f"rspauli.1: max |<w_0n|sigma|w_0n>| = {worst} exceeds the Pauli bound 1; "
            "the coarse operator pass is using an inconsistent (zMat, jspin) pairing")

    if test_id in NONMAGNETIC:
        sums = rspauli_r0_diagonal_sums(res[op(test_id, "rspauli.1")])
        for comp, total in sorted(sums.items()):
            assert abs(total) < SPIN_SUM_TOL, (
                f"rspauli.1: sum over the R=0 diagonal of component {comp} is {total}, "
                f"but a non-magnetic system must give 0 (tol {SPIN_SUM_TOL})")

    if test_id in COLLINEAR_Z:
        sums = rspauli_r0_diagonal_sums(res[op(test_id, "rspauli.1")])
        for comp in ("1", "2"):
            total = sums.get(comp, 0.0)
            assert abs(total) < SPIN_SUM_TOL, (
                f"rspauli.1: transverse spin sum (component {comp}) is {total}, but a "
                f"collinear magnet along z must give 0 (tol {SPIN_SUM_TOL})")

    if test_id in SIGMA_Z_UNIT:
        diag = [v for (i, j), v in anglmom_r0(res[op(test_id, "rspauli.1")]).get("3", {}).items() if i == j]
        assert diag, "rspauli.1: no sigma_z entries on the R=0 diagonal"
        worst = max(abs(abs(v.real) - 1.0) for v in diag)
        assert worst < SIGMA_Z_TOL, (
            f"rspauli.1: a sigma_z diagonal entry is off +/-1 by {worst}, but each Wannier "
            f"function lies wholly in one spin channel (tol {SIGMA_Z_TOL})")

    for name in [f for f in OPERATOR_FILES.get(test_id, ()) if f.startswith("anglmomrs")]:
        worst = anglmom_r0_hermiticity(res[op(test_id, name)])
        assert worst < L_HERM_TOL, (
            f"{name}: L(R=0) is off hermitian by {worst}; <w_0i|L|w_0j> and "
            f"<w_0j|L|w_0i>* must agree (tol {L_HERM_TOL})")

    if test_id in L_SUM_ZERO:
        for name in [f for f in OPERATOR_FILES[test_id] if f.startswith("anglmomrs")]:
            for comp, total in sorted(anglmom_r0_traces(res[op(test_id, name)]).items()):
                assert abs(total) < L_SUM_TOL, (
                    f"{name}: trace of component {comp} is {total}, but this manifold "
                    f"carries no net orbital moment (tol {L_SUM_TOL})")

    if test_id in INTERP_EXACT:
        # The eigenvalues the same run wrote, as the reference for its own interpolation.
        lo, hi = INTERP_EXACT[test_id]
        ref = outxml_eigenvalues(res["out.xml"])
        assert ref, "out.xml carries no <eigenvaluesAt> blocks to check the interpolation against"
        for ch in (1, 2):
            f = "WF%d_interp.hdf" % ch
            shape, vals = interp_hdf(res[f], "/default/energy")
            if shape is None:
                pytest.skip("no h5dump, so the interpolation output cannot be read")
            assert shape[0] > 0, "%s:/default/energy has no points" % f
            for ik in range(1, shape[0] + 1):
                want = sorted(ref[(ch, ik)][lo - 1:hi])
                #> energy is in eV, the only unit this file carries now; out.xml is in
                #> hartree. The factor is the comparison, not a tolerance.
                have = sorted(e / HARTREE_IN_EV
                              for e in interp_band(shape, vals, ik - 1))
                assert len(want) == len(have), (
                    f"channel {ch}, k={ik}: {len(have)} interpolated bands against "
                    f"{len(want)} in the window {lo}..{hi}")
                worst = max(abs(a - b) for a, b in zip(want, have))
                assert worst < INTERP_EXACT_TOL, (
                    f"channel {ch}, k={ik}: the interpolated bands differ from the input "
                    f"eigenvalues by {worst}, but Wannier interpolation is exact on the "
                    f"mesh it was built from (tol {INTERP_EXACT_TOL})")

    if test_id in VELOCITY_FINE:
        # Shape, and that it is not a file of zeros. dE/dk is only forced to vanish on the
        # high-symmetry mesh, so on the fine path an all-zero velocity means the driver
        # produced nothing -- which every other check here would accept.
        vf, vds = VELOCITY_FINE[test_id]
        shape, vals = interp_hdf(res[vf], vds)
        if shape is None:
            pytest.skip("no h5dump, so the interpolation output cannot be read")
        #> C order, so the Fortran (3, num_wann, npoints) reads back the other way round.
        assert len(shape) == 3 and shape[2] == 3, (
            f"{vds} has shape {shape}, not (npoints, num_wann, 3)")
        worst = max(abs(v) for v in vals)
        assert worst > 0.0, (
            "every velocity component on the fine path is exactly zero, so the driver "
            "wrote a correctly shaped file with nothing in it")

    if test_id in SOC_INTERP:
        sf, sds = SOC_INTERP[test_id]
        shape, vals = interp_hdf(res[sf], sds)
        if shape is None:
            pytest.skip("no h5dump, so the interpolation output cannot be read")
        #> C order, so the Fortran (1, num_wann, npoints) reads back the other way round.
        assert len(shape) == 3 and shape[2] == 1, (
            f"{sds} has shape {shape}, not (npoints, num_wann, 1)")
        npt, nw = shape[0], shape[1]
        o = [[vals[k * nw + n] for n in range(nw)] for k in range(npt)]
        zero = [(k, n) for k in range(npt) for n in range(nw)
                if abs(o[k][n]) < SOC_INTERP_ZERO_TOL]
        assert len(zero) == SOC_INTERP_ZEROS, (
            f"{sds}: {len(zero)} values fall below {SOC_INTERP_ZERO_TOL}, not "
            f"{SOC_INTERP_ZEROS} -- the l=0 projection contributes one per spinor "
            f"component and nothing else may vanish")
        assert len({k for k, _ in zero}) == 1, (
            f"{sds}: the zeros sit at k {sorted({k for k, _ in zero})}; the s character "
            f"is pure only where the band ordering keeps it so, which is one k")
        big = max(abs(o[k][n]) for k, n in zero)
        small = min(abs(o[k][n]) for k in range(npt) for n in range(nw)
                    if (k, n) not in zero)
        assert small > 1.0e3 * big, (
            f"{sds}: the zeros reach {big:.2e} and the smallest of the rest is "
            f"{small:.2e}, so no scale separates them and the zeros prove nothing")
        for a, b in SOC_INTERP_STARS:
            d = max(abs(o[a][n] - o[b][n]) for n in range(nw))
            assert d < SOC_INTERP_STAR_TOL, (
                f"{sds}: k={a} and k={b} are one star of the 2x2x2 mesh, but they differ "
                f"by {d:.2e} (tol {SOC_INTERP_STAR_TOL}) -- a phase on an R vector")

    if test_id in L_TRANSVERSE_ZERO:
        traces = anglmom_r0_traces(res[op(test_id, "anglmomrs.1")])
        for comp in ("1", "2"):
            total = traces.get(comp, 0.0)
            assert abs(total) < L_SUM_TOL, (
                f"anglmomrs.1: transverse orbital moment (component {comp}) is {total}, "
                f"but a collinear magnet along z must give 0 (tol {L_SUM_TOL})")

    # Pure spinors: see PURE_SPINOR above. Reads what FLEUR already printed.
    if test_id in PURE_SPINOR:
        vals = spin_sumrule_values(res["out"])
        assert vals, ("no spin sum-rule block in the output -- this test needs "
                      "<operators_r> with the spin operator")
        worst = min(vals)
        assert abs(worst - 1.0) < PURE_SPINOR_TOL, (
            f"without SOC every Bloch state is a pure spinor, so |<s>| must be 1; the "
            f"smallest of {len(vals)} values is {worst:.6f}. The azimuthal rotation of the "
            f"spin operator is the usual cause -- it only shows up when alpha != 0.")

    # The exchange torque is perpendicular to the moment: see TORQUE_PERP above.
    if test_id in TORQUE_PERP:
        alpha, beta = TORQUE_PERP[test_id]
        axis = (math.sin(beta) * math.cos(alpha),
                math.sin(beta) * math.sin(alpha),
                math.cos(beta))
        # The premise of the check, asserted rather than assumed: on a Cartesian axis the
        # projection is zero by arithmetic and this would pass without measuring anything.
        assert min(abs(c) for c in axis) > 0.1, (
            f"m_hat = {axis} has a near-zero component, so T.m_hat is zero by arithmetic "
            f"and this assertion cannot fail -- put the moment off the Cartesian axes")
        worst = torque_perp_residual(res[op(test_id, "rstorque.1")], axis)
        assert worst < TORQUE_PERP_TOL, (
            f"rstorque.1: max |T.m| / max|T| = {worst}, but T = -(s x m_hat) is "
            f"perpendicular to m_hat by construction (tol {TORQUE_PERP_TOL}, which is the "
            f"resolution of the eight-decimal file, not a physical bound)")

    # Collinearly the torque is the cross-spin block in the Bloch basis: updown.perpmag.
    if test_id in PERPMAG_TRACE:
        name = op(test_id, "updown.perpmag")
        nb, nk, nw, rows, complete, trace, peak = perpmag_census(res[name])
        assert complete, (
            f"{name}: {rows} rows for {nb}x{nw} bands over {nk} k-points, and not every "
            f"(band, band, k) is present. The classic route writes the block whole and a "
            f"consumer indexes it by position, so a gap is silently read as a zero")
        assert peak > 0.0, (
            f"{name}: every entry is zero, so the run wrote a correctly shaped file with "
            f"nothing in it")
        ref = PERPMAG_TRACE[test_id]
        assert abs(trace - ref) < PERPMAG_TRACE_TOL * max(abs(ref), 1.0), (
            f"{name}: sum_k Tr(M M+) = {trace} against reference {ref} "
            f"(tol {PERPMAG_TRACE_TOL} relative)")

    # The interpolated torque, projected on the Wannier-Hamiltonian eigenstates.
    if test_id in TORQUE_INTERP_ZERO:
        shape, vals = interp_hdf(res["WF1_interp.hdf"], "/default/exchangeTorque")
        if shape is None:
            pytest.skip("no h5dump, so the interpolation output cannot be read")
        #> C order: the Fortran (3, num_wann, npoints) reads back as its reverse.
        assert len(shape) == 3 and shape[2] == 3 and shape[1] > 0 and shape[0] > 0, (
            f"/default/exchangeTorque has shape {shape}, not (npoints, num_wann, 3)")
        nw = shape[1]
        eshape, evals = interp_hdf(res["WF1_interp.hdf"], "/default/energy")
        assert eshape == [shape[0], nw], (
            f"/default/energy has shape {eshape} against the torque's {shape}")
        #> What keeps this from being a check on a dataset of zeros: the energies of the
        #> same domain, which have to be there and have to be non-trivial. energy is in
        #> electronvolts, so a band structure spans more than 1 eV by a wide margin.
        assert max(abs(e) for e in evals) > 1.0, (
            "WF1_interp.hdf:/default/energy is zero too, so this file is empty rather "
            "than vanishing -- the zero torque below would mean nothing")
        worst = max(abs(v) for v in vals)
        assert worst < TORQUE_INTERP_ZERO_TOL, (
            f"WF1_interp.hdf:/default/exchangeTorque: max |<T>_nn| = {worst}, but with a "
            f"collinear moment and no SOC the eigenstates are eigenstates of sigma.m_hat, "
            f"so <s> is parallel to m_hat and <T> = -<s> x m_hat vanishes "
            f"(tol {TORQUE_INTERP_ZERO_TOL})")


    if f"{ORBITRANS_DIR}/WF1_rpw.dat" in EXPORT_FILES.get(test_id, ()):
        #> positionPw90 was the last operator in the table with no assertion of any kind:
        #> it ran, wrote its file, and nothing read it. These two checks are what the file
        #> is for -- that it carries the postw90 convention, and that it is not the other
        #> variant under a different name.
        got = ar_relative_distance(res[op(test_id, "WF1_rpw.dat")],
                                   res[op(test_id, "WF1_r.dat")])
        assert got is not None, (
            "WF1_rpw.dat and position share no R vector, disagree on num_wann, or one of "
            "them is empty, so they cannot be compared at all")
        dist, nrpts = got
        assert dist > RPW_DISTINCT_MIN, (
            f"WF1_rpw.dat is {dist:.4f} away from position over {nrpts} R, below "
            f"{RPW_DISTINCT_MIN}: the two position variants have converged onto the same "
            f"file, which is what l_pw90 failing to reach wgauge_build_berry_aw_r looks "
            f"like. A copy scores exactly 0 here; this case measured 0.58")

        got = ar_pair_hermiticity(res[op(test_id, "WF1_rpw.dat")])
        assert got is not None, (
            "WF1_rpw.dat: the R set is not closed under R -> -R, an (i,j) partner is "
            "missing, or every entry is zero, so the pair identity cannot be read off it")
        worst, nrpts, num_wann = got
        assert worst < RPW_HERM_TOL, (
            f"WF1_rpw.dat: worst |A_ij(R) - conj(A_ji(-R))| is {worst:.3e} of max|A| over "
            f"{nrpts} R and {num_wann} functions, above {RPW_HERM_TOL}. This variant "
            f"symmetrises A <- (A + A^dagger)/2 at each k, so the identity holds to round-"
            f"off; the plain position, which does not, sits at 1.0e-1 on this same case")
