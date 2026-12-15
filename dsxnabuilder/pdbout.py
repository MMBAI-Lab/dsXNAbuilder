# Copyright (C) 2026 Pablo D. Dans
# SPDX-License-Identifier: GPL-3.0-or-later

"""
dsxnabuilder.pdbout
===================

The default output: one self-describing PDB file.

All atoms, hydrogens included, with Amber-style residue and atom names
(DA/DC/DG/DT, A/C/G/U; OP1/OP2; thymine C7, H71-H73), chain A = strand 1 and
chain B = strand 2, both 5'->3'. Modified nucleotides keep the modXNA atom
names and get a three-character residue name (X01, X02, ... or one chosen by
the user); REMARK 999 records spell out what each one is, together with the
input, the fiber model and the data provenance, so the file can be used and
reproduced with any program.
"""

from __future__ import annotations

import json
import os
import textwrap
from typing import Dict, List, Optional

from . import __version__
from .build import BuildResult
from .catalog import BACKBONE_NAMES, BASE_NAMES, SUGAR_NAMES
from .fragments import fragment_names
from .paths import DATA
from .structure import format_pdb

PDB_REMARK_WIDTH = 69       # text columns of a "REMARK 999 " record within 80
CAP_NAMES = {"int": "internal", "5cap": "5'-terminal", "3cap": "3'-terminal"}


_CATALOGUE_NAMES: Optional[Dict[str, str]] = None


def catalogue_name(code: str) -> str:
    """Name of a fragment in the modXNA catalogue (the code when it has none)."""
    global _CATALOGUE_NAMES
    if _CATALOGUE_NAMES is None:
        try:
            _CATALOGUE_NAMES = fragment_names()
        except OSError:             # data/modxna_names.json not shipped
            _CATALOGUE_NAMES = {}
    return _CATALOGUE_NAMES.get(code, code)


_NATURAL: Optional[Dict[tuple, str]] = None


def natural_name(triplet) -> Optional[str]:
    """Name of the natural nucleoside (mod26) with this sugar and base, if any; the
    backbone is described apart, so PS and phosphodiester residues read alike."""
    global _NATURAL
    if _NATURAL is None:
        _NATURAL = {}
        path = os.path.join(DATA, "natural_modifications.json")
        if os.path.exists(path):
            with open(path, encoding="utf-8") as fh:
                for e in json.load(fh)["entries"]:
                    label = e["name"] + (f" ({e['short']})" if e["short"] else "")
                    _NATURAL.setdefault(tuple(e["triplet"][1:]), label)
    return _NATURAL.get(tuple(triplet[1:]))


def describe(triplet, cap: str) -> str:
    """One-line description of a residue: base, sugar, backbone; chain position.
    A natural modification is named first (as in mod26)."""
    bb, sugar, base = triplet
    natural = natural_name(triplet)
    if natural:
        return (f"{natural}: {BASE_NAMES.get(base) or catalogue_name(base)}, "
                f"{SUGAR_NAMES.get(sugar) or catalogue_name(sugar)}, "
                f"{BACKBONE_NAMES.get(bb) or catalogue_name(bb)}; {CAP_NAMES.get(cap, cap)}")
    return (f"{BASE_NAMES.get(base) or catalogue_name(base)}, "
            f"{SUGAR_NAMES.get(sugar) or catalogue_name(sugar)}, "
            f"{BACKBONE_NAMES.get(bb) or catalogue_name(bb)}; {CAP_NAMES.get(cap, cap)}")


def remarks(res: BuildResult, fiber_provenance: Optional[dict] = None,
            residue_index: Optional[dict] = None) -> List[str]:
    """Text of the REMARK records (unwrapped)."""
    m = res.model
    out = [f"dsXNAbuilder {__version__}",
           f"strand 1 (chain A) 5'-{res.duplex.top.raw.strip()}-3'",
           f"strand 2 (chain B) 3'-{res.duplex.bottom.raw.strip()}-5'",
           f"fiber model #{m.id} {m.family}: {m.description}"[:200],
           f"helical twist {m.bp_twist} deg/bp, rise {m.bp_rise} A/bp, {m.handedness}-handed",
           "3DNA fiber models: Lu & Olson (2003) NAR 31:5108; Lu & Olson (2008) Nat Protoc 3:1213"]
    if fiber_provenance and fiber_provenance.get("fiber_models_sha256"):
        out.append(f"fiber data sha256 {fiber_provenance['fiber_models_sha256'][:16]}")
    mods: Dict[str, object] = {}
    abasic: Dict[str, object] = {}
    for r in res.residues:
        if r.flags.get("abasic") and r.resname not in abasic:
            abasic[r.resname] = r
        elif r.flags.get("modxna") and r.resname not in mods:
            mods[r.resname] = r
    if abasic:
        out.append("abasic sites (sugar-phosphate without base):")
        for name, r in sorted(abasic.items()):
            sugar = ("1',2'-dideoxyribose (tetrahydrofuran-type)" if r.spec.chem == "DNA"
                     else "1'-deoxyribose")
            ccd = " = PDB chemical component 3DR" if name == "3DR" else ""
            out.append(f"  {name}: {sugar}, {BACKBONE_NAMES.get(r.spec.backbone, r.spec.backbone)}"
                       f"{ccd}")
    if mods:
        out.append("modified nucleotides (modXNA; Love et al. (2024) JCTC 20:9354):")
        for name, r in sorted(mods.items()):
            out.append(f"  {name} = {'/'.join(r.spec.triplet())} {r.spec.cap}: "
                       f"{describe(r.spec.triplet(), r.spec.cap)}")
        if residue_index:
            out.append(f"modXNA {residue_index.get('modxna_version', '?')} "
                       f"@{str(residue_index.get('modxna_commit', '?'))[:7]}")
    ps = [(r.chain, r.resseq, r.flags["ps_config"]) for r in res.residues
          if r.flags.get("ps_config")]
    if ps:
        out.append("phosphorothioate configuration, read from these coordinates with the "
                   "CIP priorities S > O3' > O5' > OP (IUPAC Recommendations 2016, "
                   "Blackburn et al. (2017) Pure Appl Chem 89:653):")
        out.append("  " + ", ".join(f"{c}/{i} {k}" for c, i, k in ps))
    if res.custom_names:
        out.append("residue names chosen by the user: " + ", ".join(
            f"{v}={k}" for k, v in sorted(res.custom_names.items())))
    out.append("hydrogens placed on the built heavy atoms from the residue templates "
               "(Amber DNA.OL15/RNA.lib for canonical nucleotides, modXNA for modified "
               "ones) under the names tleap expects")
    return out


def wrap(lines: List[str], width: int = PDB_REMARK_WIDTH) -> List[str]:
    """Keep REMARK records within the 80 columns of the PDB format."""
    out: List[str] = []
    for line in lines:
        indent = len(line) - len(line.lstrip())
        out += textwrap.wrap(line, width, subsequent_indent=" " * (indent + 4),
                             break_long_words=True, break_on_hyphens=False) or [""]
    return out


def structure_pdb(res: BuildResult, fiber_provenance: Optional[dict] = None,
                  residue_index: Optional[dict] = None) -> str:
    """The PDB file of a build, REMARK records first."""
    return format_pdb(res.atoms(), wrap(remarks(res, fiber_provenance, residue_index)))
