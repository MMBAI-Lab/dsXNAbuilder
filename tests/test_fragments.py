# Copyright (C) 2026 Pablo D. Dans
# SPDX-License-Identifier: GPL-3.0-or-later

"""The pieces of the modXNA library tab: only what is prebuilt, in the short notation."""

import itertools
import json
import os

import pytest

from dsxnabuilder.fragments import pieces
from dsxnabuilder.seqlang import parse_duplex

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))


@pytest.fixture(scope="module")
def table():
    return pieces()


def test_pieces(table):
    assert [s["prefix"] for s in table["sugars"]] == ["d", "r", "m", "f", "e", "+"]
    assert [b["write"] for b in table["bases"]] == ["A", "C", "G", "T", "U", "C^5mC"]
    assert [lk["write"] for lk in table["linkages"]] == ["", "*1", "*2"]
    with open(os.path.join(ROOT, "data", "residue_index.json")) as fh:
        assert table["n_residues"] == len(json.load(fh)["residues"]) >= 244


def test_every_combination_offered_is_prebuilt_and_parses(table, catalog, aliases):
    """Each sugar x base x linkage the tab writes parses to the residue it names, and that
    residue is in the library (or is a canonical Amber nucleotide) at every position."""
    with open(os.path.join(ROOT, "data", "residue_index.json")) as fh:
        prebuilt = set(json.load(fh)["residues"])
    for sug, base, link in itertools.product(table["sugars"], table["bases"], table["linkages"]):
        nt = sug["prefix"] + base["write"]
        # middle of strand 1: the linkage goes before the nucleotide
        dup = parse_duplex(f"dG{link['write']}{nt}dG", "CGC", catalog, aliases, ("DNA", "DNA"))
        r = dup.top.residues[1]
        assert r.sugar == sug["code"], (nt, r.sugar)
        assert r.backbone in link["codes"], (nt, link, r.backbone)
        if not r.is_canonical:
            for cap, bb in (("int", r.backbone), ("3cap", r.backbone), ("5cap", "5PO")):
                assert f"{bb}-{r.sugar}-{r.base}-{cap}" in prebuilt, (nt, link, cap)
        # strand 2 is typed 3'->5': the linkage goes after the nucleotide
        dup = parse_duplex("CGC", f"dG{nt}{link['write']}dG", catalog, aliases, ("DNA", "DNA"))
        assert dup.bottom.residues[1].backbone in link["codes"], (nt, link)


def test_selector_offers_only_prebuilt_residues(table, catalog, aliases):
    """Every triplet of the residue selector is prebuilt internal and at both ends, and what
    the selector writes for it parses back to that triplet; natural modifications are
    written by name."""
    with open(os.path.join(ROOT, "data", "residue_index.json")) as fh:
        prebuilt = set(json.load(fh)["residues"])
    assert len(table["triplets"]) > 400 and len(table["natural"]) > 100
    for x in table["triplets"]:
        bb, sugar, base = x["t"]
        for key in (f"{bb}-{sugar}-{base}-int", f"{bb}-{sugar}-{base}-3cap",
                    f"5PO-{sugar}-{base}-5cap"):
            assert key in prebuilt, (x, key)
        dup = parse_duplex(f"dG{x['write']}dG", "CAC", catalog, aliases, ("DNA", "DNA"))
        assert dup.top.residues[1].triplet() == (bb, sugar, base), x
        assert x["write"].startswith("[") == bool(x["natural"])
    listed = {c for m in table["fragments"].values() for c in (f["code"] for f in m)}
    assert listed == {c for x in table["triplets"] for c in x["t"]}
    assert {tuple(n["t"]) for n in table["natural"]} <= {tuple(x["t"]) for x in table["triplets"]}
