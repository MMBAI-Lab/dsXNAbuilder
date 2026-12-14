#!/usr/bin/env python3
# Copyright (C) 2026 Pablo D. Dans
# SPDX-License-Identifier: GPL-3.0-or-later
"""Regenerate ``data/natural_modifications.json`` from a mod26 checkout.

    python tools/build_natural_mods.py --mod26 external/mod26 [-o data/natural_modifications.json]

mod26 (https://github.com/cbergonzo/mod26) updates mod08 (Aduri et al., 2007):
the naturally occurring modified ribonucleosides, each assembled with modXNA
from a backbone, a sugar and a base fragment. Its MasterList.csv gives, for
each one, the name, the MODOMICS short name, the three-letter residue code and
the modXNA triplet. The output keeps them with the commit and the sha256 of
the file they come from; rows whose fragments are not in the modXNA catalogue
are listed apart with the reason, and the inconsistencies found in the table
are recorded, not corrected. tools/build_residue_library.py --set extended
builds the residues of every entry.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import os
import subprocess
import sys
from collections import Counter

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
sys.path.insert(0, ROOT)

from dsxnabuilder.catalog import Catalog  # noqa: E402
from dsxnabuilder.fragments import fragment_names  # noqa: E402

CANONICAL_LETTERS = {"A", "C", "G", "T", "U"}


def read_rows(mod26: str):
    path = os.path.join(mod26, "MasterList.csv")
    raw = open(path, "rb").read()
    text = raw.decode("utf-8-sig")
    rows = [{k.strip(): (v or "").strip() for k, v in r.items()}
            for r in csv.DictReader(io.StringIO(text))]
    return rows, hashlib.sha256(raw).hexdigest()


def commit_of(mod26: str) -> str:
    try:
        return subprocess.run(["git", "-C", mod26, "rev-parse", "HEAD"], capture_output=True,
                              text=True, check=True).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return "unknown"


def convert(rows, catalog: Catalog, listed: set, base_names: dict):
    entries, excluded, problems = [], [], []
    for r in rows:
        triplet = [r["Backbone"], r["Sugar"], r["Base"]]
        entry = {"name": r["Name"], "short": r["Short Name"], "code": r["3 Letter Code"],
                 "residue": r["Residue name"], "type": r["Modification type"],
                 "mod08": r["Mod08 Name"], "mod08_alternate": r["Mod08 Alternate"],
                 "triplet": triplet}
        missing = [c for c in triplet if c not in catalog]
        if missing:
            excluded.append({**entry, "reason": f"not modXNA fragments: {', '.join(missing)}"})
            continue
        entries.append(entry)
    # two rows with one triplet would build the same residue under two names: keep the one
    # the modXNA catalogue names its base after (or the first, if they are the same thing)
    by_triplet: dict = {}
    for e in entries:
        by_triplet.setdefault(tuple(e["triplet"]), []).append(e)
    for t, es in by_triplet.items():
        if len(es) < 2:
            continue
        base = base_names.get(t[2], "").lower()
        keep = next((e for e in es if e["name"].lower() == base), es[0])
        for e in es:
            if e is not keep:
                entries.remove(e)
                excluded.append({**e, "reason": f"same modXNA triplet {'/'.join(t)} as {keep['code']} "
                                                f"({keep['name']}); modXNA names base {t[2]} "
                                                f"'{base_names.get(t[2], t[2])}'"})
                problems.append(f"{e['code']} ({e['name']}) has the triplet of {keep['code']} "
                                f"({keep['name']}): left out")
    shorts = Counter(e["short"] for e in entries if e["short"])
    problems += [f"short name {s!r} is used {n} times" for s, n in shorts.items() if n > 1]
    problems += [f"{e['code']} ({e['name']}): short name {e['short']!r} is a canonical letter"
                 for e in entries if e["short"] in CANONICAL_LETTERS]
    problems += [f"{e['code']} ({e['name']}): no short name" for e in entries if not e["short"]]
    problems += [f"{e['code']} ({e['name']}): no residue name" for e in entries + excluded
                 if not e["residue"]]
    codes = {e["code"] for e in entries + excluded}
    if listed:
        problems += [f"{c} is in 'list' but not in MasterList.csv" for c in sorted(listed - codes)]
        problems += [f"{c} is in MasterList.csv but not in 'list'" for c in sorted(codes - listed)]
    types = Counter(e["type"] for e in entries + excluded)
    if len(types) > 1:
        problems.append("modification types written in different ways: "
                        + ", ".join(f"{t!r} ({n})" for t, n in sorted(types.items())))
    return entries, excluded, problems


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--mod26", required=True, help="root of a mod26 checkout")
    ap.add_argument("-o", "--output", default=os.path.join(ROOT, "data", "natural_modifications.json"))
    a = ap.parse_args(argv)
    rows, sha = read_rows(a.mod26)
    list_path = os.path.join(a.mod26, "list")
    listed = set(open(list_path).read().split()) if os.path.exists(list_path) else set()
    entries, excluded, problems = convert(rows, Catalog.from_json(), listed, fragment_names())
    blob = {"schema": "dsxnabuilder/natural_modifications/1",
            "source": {"repository": "https://github.com/cbergonzo/mod26",
                       "commit": commit_of(a.mod26), "file": "MasterList.csv", "sha256": sha},
            "entries": entries, "excluded": excluded, "problems": problems}
    with open(a.output, "w", encoding="utf-8") as fh:
        json.dump(blob, fh, indent=1, ensure_ascii=False)
        fh.write("\n")
    print(f"{len(entries)} modifications, {len(excluded)} excluded, {len(problems)} problems "
          f"-> {os.path.relpath(a.output, ROOT)}")
    for p in problems:
        print("  " + p)
    return 0


if __name__ == "__main__":
    sys.exit(main())
