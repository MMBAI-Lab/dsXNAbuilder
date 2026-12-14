# Copyright (C) 2026 Pablo D. Dans
# SPDX-License-Identifier: GPL-3.0-or-later

"""Base atoms of a modXNA residue are matched to the scaffold base by their bonds."""

from dsxnabuilder.graph import within
from dsxnabuilder.reslib import _match_base
from dsxnabuilder.structure import element_of


def graph(bonds):
    nb = {}
    for a, b in bonds:
        nb.setdefault(a, []).append(b)
        nb.setdefault(b, []).append(a)
    return nb


# uracil as the scaffold has it, attached through N1
URACIL = graph([("C1'", "N1"), ("N1", "C2"), ("C2", "O2"), ("C2", "N3"), ("N3", "C4"),
                ("C4", "O4"), ("C4", "C5"), ("C5", "C6"), ("C6", "N1")])
# pseudouridine as modXNA's PUU names it: uracil names, attached through C5
PSEUDOURIDINE = graph([("C1'", "C5"), ("C5", "C6"), ("C6", "N1"), ("N1", "C2"), ("C2", "O2"),
                       ("C2", "N3"), ("N3", "C4"), ("C4", "O4"), ("C4", "C5")])
# 1-methylpseudouridine as modXNA's M1Y names it, after the uracil positions
M1PSI = graph([("C1'", "C1"), ("C1", "C6"), ("C6", "N5"), ("N5", "C8"), ("N5", "C4"),
               ("C4", "O4"), ("C4", "N3"), ("N3", "C2"), ("C2", "O2"), ("C2", "C1")])


def base(nb, gly):
    return [gly] + within(nb, gly, len(nb), through=set(nb) - {"C1'"})


def match(unit, gly):
    u_base = base(unit, gly)
    return _match_base(URACIL, base(URACIL, "N1"), unit, u_base,
                       {a: element_of(a) for a in u_base})


def test_same_names_give_the_identity():
    m = match(URACIL, "N1")
    assert m == {a: a for a in ("N1", "C2", "O2", "N3", "C4", "O4", "C5", "C6")}


def test_pseudouridine_lies_on_uracil_turned_about_n3_c6():
    """C5 takes the place of N1, and the Watson-Crick edge (N3, the oxygen next to it
    on the C4 side of uracil) is kept: pseudouridine O2 where uracil has O4."""
    m = match(PSEUDOURIDINE, "C5")
    assert m == {"N1": "C5", "C2": "C4", "O2": "O4", "N3": "N3", "C4": "C2", "O4": "O2",
                 "C5": "N1", "C6": "C6"}


def test_names_after_positions_need_no_turn():
    m = match(M1PSI, "C1")
    assert m == {"N1": "C1", "C2": "C2", "O2": "O2", "N3": "N3", "C4": "C4", "O4": "O4",
                 "C5": "N5", "C6": "C6"}
