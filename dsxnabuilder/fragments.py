# Copyright (C) 2026 Pablo D. Dans
# SPDX-License-Identifier: GPL-3.0-or-later

"""
dsxnabuilder.fragments
======================

The pieces of the web app's "modXNA library" tab, and helpers for the
offline residue-library tools.

``pieces()`` lists what the sequence language writes and the prebuilt
residue library has in every combination: the sugars (prefix letters), the
bases (letters and C^5mC) and the linkages (phosphodiester, *1, *2), with
their notation. Every sugar x base x linkage combination is prebuilt,
internal and at either end, so the tab offers only what can be built. It
also gives the residue selector every other prebuilt triplet and the natural
modifications (``selector()``).

The other helpers (catalogue names and base families, the scaffold used to
try a residue) serve tools/build_residue_library.py, which can also build
the extended set of every catalogue fragment with canonical partners, and
tools/smoke_tleap.py.
"""

from __future__ import annotations

import json
import os
import re
from typing import Dict, List, Optional

from .catalog import BASE_NAMES, CANONICAL
from .paths import DATA
from .seqlang import named_residues

# The catalogue page gives some backbones only as a label ("PS1 (S)") and
# their name in the notes.
_LABEL = re.compile(r"^[A-Za-z0-9]{3}\s*(\((S|R)\))?$")
PRIME = "\u2032"           # the web app writes 2', 5' with a typographic prime

# Names of the pieces as shown in the tab; prefixes in the order they are offered.
SUGARS = [("d", "DC2", f"2{PRIME}-deoxyribose (DNA)"), ("r", "RC3", "ribose (RNA)"),
          ("m", "OME", f"2{PRIME}-O-methylribose (2{PRIME}-OMe)"),
          ("f", "AF2", f"2{PRIME}-deoxy-2{PRIME}-fluororibose (2{PRIME}-F)"),
          ("e", "MOE", f"2{PRIME}-O-methoxyethylribose (2{PRIME}-MOE)"),
          ("+", "LNA", f"LNA: ribose with a 2{PRIME}-O,4{PRIME}-C-methylene bridge")]
BASES = {"A": "adenine", "C": "cytosine", "G": "guanine", "T": "thymine", "U": "uracil"}
LINKAGES = [("", ["DPO", "RPO"], "phosphodiester"),
            ("*1", ["PS1"], "phosphorothioate PS1: sulfur on OP1, keeps OP2 (Sp)"),
            ("*2", ["PS2"], "phosphorothioate PS2: sulfur on OP2, keeps OP1 (Rp)")]


def _load(name: str, data_dir: str) -> dict:
    with open(os.path.join(data_dir, name), encoding="utf-8") as fh:
        return json.load(fh)


def pieces(data_dir: Optional[str] = None) -> dict:
    """Sugars, bases and linkages of the prebuilt library, with their notation."""
    d = data_dir or DATA
    aliases = _load("aliases.json", d)
    pairing = _load("base_pairing.json", d)["pairing"]
    index = _load("residue_index.json", d)
    used = {m: set() for m in ("backbone", "sugar", "base")}
    for r in index["residues"].values():
        for moiety, code in zip(("backbone", "sugar", "base"), r["triplet"]):
            used[moiety].add(code)
    other = {}                                   # code -> other prefixes that write it
    for prefix, code in aliases.get("sugar", {}).items():
        other.setdefault(code, []).append(prefix)
    sugars = [{"prefix": p, "code": c, "name": n,
               "also": [x for x in other.get(c, []) if x != p]}
              for p, c, n in SUGARS if c in used["sugar"] and aliases["sugar"].get(p) == c]
    bases = [{"write": letter, "name": name} for letter, name in BASES.items()]
    for alias, code in aliases.get("base", {}).items():
        if code in used["base"]:
            bases.append({"write": f"{pairing[code]}^{alias}", "name": BASE_NAMES.get(code, code)})
    linkages = [{"write": w, "codes": cs, "name": n} for w, cs, n in LINKAGES
                if all(c in used["backbone"] for c in cs if c not in ("DPO", "RPO"))]
    return {"sugars": sugars, "bases": bases, "linkages": linkages,
            "n_residues": len(index["residues"]),
            "modxna": {"version": index.get("modxna_version"),
                       "commit": index.get("modxna_commit")},
            **selector(index, pairing, d)}


def selector(index: dict, pairing: Dict[str, str], data_dir: str) -> dict:
    """What the residue selector offers: every backbone/sugar/base triplet prebuilt
    internal and at both ends, with what to write for it, and the natural
    modifications among them.

    A natural modification is written by name ([m1A]); any other triplet
    explicitly, with the pairing letter only for bases outside the pairing table:
    the letter of the scaffold the residue was checked on (its catalogue family,
    or A/C for other purines/pyrimidines)."""
    res = index["residues"]
    try:
        names = fragment_names(data_dir)
        families = base_families(data_dir)
    except OSError:
        names, families = {}, {}
    natural: Dict[tuple, dict] = {}
    nat_path = os.path.join(data_dir, "natural_modifications.json")
    if os.path.exists(nat_path):
        entries = _load("natural_modifications.json", data_dir)["entries"]
        written = {}
        for name, e in named_residues(entries).items():
            # the short name when there is one, else the residue code
            if e["code"] not in written or name != e["code"]:
                written[e["code"]] = name
        for e in entries:
            natural.setdefault(tuple(e["triplet"]), {**e, "write": f"[{written[e['code']]}]"})
    catalog = _load("modxna_catalog.json", data_dir)
    purine = {f["code"]: f.get("base_class") == "purine" for f in catalog["fragments"]
              if f["moiety"] == "base"}
    triplets, codes = [], {"backbone": set(), "sugar": set(), "base": set()}
    for v in res.values():
        bb, sugar, base = v["triplet"]
        if v["cap"] != "int" or f"{bb}-{sugar}-{base}-3cap" not in res \
                or f"5PO-{sugar}-{base}-5cap" not in res:
            continue
        nat = natural.get((bb, sugar, base))
        if nat:
            write = nat["write"]
        elif base in pairing:
            write = f"{{{bb}/{sugar}/{base}}}"
        else:
            letter = families.get(base)
            if letter not in ("A", "C", "G", "T", "U"):
                letter = "A" if purine.get(base) else "C"
            write = f"{{{bb}/{sugar}/{base}:{letter}}}"
        triplets.append({"t": [bb, sugar, base], "write": write,
                         "natural": nat["code"] if nat else None})
        for moiety, code in zip(("backbone", "sugar", "base"), (bb, sugar, base)):
            codes[moiety].add(code)
    triplets.sort(key=lambda x: x["t"])
    frags = {m: [{"code": c, "name": names.get(c, c)} for c in sorted(cs)]
             for m, cs in codes.items()}
    nat_list = [{"write": n["write"], "short": n["short"], "code": n["code"], "name": n["name"],
                 "t": list(t)} for t, n in sorted(natural.items(), key=lambda kv: kv[1]["name"])
                if any(x["t"] == list(t) for x in triplets)]
    return {"triplets": triplets, "fragments": frags, "natural": nat_list}


def _display(name: str, notes: List[str]):
    """(name, remaining notes): a bare label ("PS1 (S)") gives way to the first note."""
    if _LABEL.match(name) and notes:
        return notes[0], notes[1:]
    return name, notes


def fragment_names(data_dir: Optional[str] = None) -> Dict[str, str]:
    """Fragment code -> name shown in the catalogue."""
    names = _load("modxna_names.json", data_dir or DATA)
    out = {}
    for s in names["sections"]:
        for e in s["entries"]:
            for c in e["codes"]:
                out[c] = _display(e["name"], e["notes"])[0]
    return out


def base_families(data_dir: Optional[str] = None) -> Dict[str, str]:
    """Base code -> parent base of its catalogue section (A, C, G, T, U or other)."""
    names = _load("modxna_names.json", data_dir or DATA)
    return {c: s["parent"] for s in names["sections"] if s["moiety"] == "base"
            for e in s["entries"] for c in e["codes"]}


CANONICAL_LETTER = {code: letter for (_, letter), code in CANONICAL.items()}


def scaffold_context(triplet, catalog, families: Dict[str, str]):
    """(letter, chem, model) to try a residue on a fiber scaffold: the pairing
    letter of its base (canonical, tabulated in data/base_pairing.json, or the
    catalogue family; purine or pyrimidine for "other" bases), the strand
    chemistry its sugar implies (ribo-type when 2'-substituted) and a model
    with its sugar pucker (A-RNA #20 for North, B-DNA #4 otherwise)."""
    _, sugar, base = triplet
    pairing = _load("base_pairing.json", DATA)["pairing"]
    letter = CANONICAL_LETTER.get(base) or pairing.get(base) or families.get(base)
    if letter in (None, "other"):
        letter = "A" if catalog[base].base_class == "purine" else "C"
    chem = "RNA" if catalog[sugar].is_ribo_type else "DNA"
    model = 20 if catalog[sugar].pucker_domain == "North" else 4
    return letter, chem, model
