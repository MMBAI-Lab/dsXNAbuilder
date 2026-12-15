# Copyright (C) 2026 Pablo D. Dans
# SPDX-License-Identifier: GPL-3.0-or-later

"""Configuration at a phosphorothioate phosphorus.

The CIP convention is checked against the PDB chemical component GAV, the
worked example of IUPAC Recommendations 2016 for a sulfur in a non-bridging,
non-terminal position, and then read on built duplexes: *1 (*S) is Sp and
*2 (*R) is Rp.
"""

import json
import os

import numpy as np
import pytest

from dsxnabuilder.geometry import cip_descriptor, signed_volume
from dsxnabuilder.reslib import ResidueLibrary
from dsxnabuilder.service import Session

GAV = os.path.join(os.path.dirname(__file__), "data", "cip", "gav.json")


@pytest.fixture(scope="module")
def session():
    try:
        lib = ResidueLibrary.load_default()
    except (OSError, ValueError) as exc:       # web/lib not built
        pytest.skip(f"residue library unavailable: {exc}")
    return Session(residue_library=lib)


def build(session, top, bottom, model=4):
    res = session._build({"top": top, "bottom": bottom, "model": model})
    return {(r.chain, r.resseq): r.flags.get("ps_config") for r in res.residues}, res


@pytest.mark.parametrize("coords", ["model", "ideal"])
def test_convention_reproduces_the_pdb_assignment_of_gav(coords):
    """GAV is Rp by its own PDB name; the priorities must give that."""
    ref = json.load(open(GAV, encoding="utf-8"))
    c = {k: np.array(v) for k, v in ref[coords].items()}
    # S > O3A (bridging, towards PB) > O5' > O2A (non-bridging)
    assert cip_descriptor(c, "PA", "S1A", "O3A", "O5'") + "p" == ref["configuration"]
    # the one ambiguous point of the priorities, whether the non-bridging
    # oxygen outranks the bridging ones, does not change the descriptor
    assert cip_descriptor(c, "PA", "S1A", "O2A", "O3A") + "p" == ref["configuration"]


def test_ps1_is_sp_and_ps2_is_rp(session):
    """The two fragments build the two diastereomers, on either strand."""
    flags, _ = build(session, "CG*1CG*2AATTCGCG", "GCGCTTAA*1GCGC")
    assert flags[("A", 3)] == "Sp"
    assert flags[("A", 5)] == "Rp"
    assert flags[("B", 5)] == "Sp"


def test_letter_aliases_match_the_numbers(session):
    """*S builds what *1 builds, and *R what *2 builds."""
    for letter, number in (("*S", "*1"), ("*R", "*2")):
        a, ra = build(session, f"CGCG{letter}AATTCGCG", "GCGCTTAAGCGC")
        b, rb = build(session, f"CGCG{number}AATTCGCG", "GCGCTTAAGCGC")
        assert a == b and set(a.values()) == {None, f"{letter[1]}p"}
        assert np.allclose(np.vstack([r.xyz for r in ra.residues]),
                           np.vstack([r.xyz for r in rb.residues]))


def test_letter_aliases_no_longer_warn(session):
    """*R/*S left the 'unverified' list when the assignment was measured."""
    res = session.build({"top": "CGCG*RAATTCGCG", "bottom": "GCGCTTAAGCGC", "model": 4})
    assert res["ok"]
    assert [i["code"] for i in res["issues"]] == []


def test_bare_asterisk_says_which_configuration_it_builds(session):
    res = session.build({"top": "CGCG*AATTCGCG", "bottom": "GCGCTTAAGCGC", "model": 4})
    warn = [i for i in res["issues"] if i["code"] == "PS_STEREO_UNSPECIFIED"]
    assert warn and "Sp" in warn[0]["message"]
    assert res["summary"]["ps_config"] == [["A", 5, "Sp"]]


def test_the_pdb_records_the_configuration(session):
    res = session.build({"top": "CGCG*2AATTCGCG", "bottom": "GCGCTTAAGCGC", "model": 4})
    text = "".join(l[11:].rstrip() + " " for l in res["pdb"].splitlines()
                   if l.startswith("REMARK"))
    assert "phosphorothioate configuration" in text
    assert "A/5 Rp" in text
    assert "Pure Appl Chem 89:653" in text


def test_canonical_phosphates_are_untouched(session):
    """No phosphorothioate, no label; and OP1 stays the pro-S oxygen, as in
    the deposited structures and in the Amber residue templates."""
    flags, res = build(session, "CGCGAATTCGCG", "GCGCTTAAGCGC")
    assert set(flags.values()) == {None}
    last, checked = {}, 0
    for r in res.residues:
        c = dict(zip(r.names, r.xyz))
        before = last.get(r.chain)
        if "O3'" in c:
            last[r.chain] = c["O3'"]
        if before is None or "P" not in c:
            continue
        # promoting OP1 over OP2 (priorities O3' > O5' > OP1 > OP2) gives S
        assert cip_descriptor(dict(c, O3P=before), "P", "O3P", "O5'", "OP1") == "S"
        assert signed_volume(c, "P", "OP1", "OP2", "O5'") < 0      # Amber convention
        checked += 1
    assert checked == 22
