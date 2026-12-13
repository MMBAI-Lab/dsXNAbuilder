# Copyright (C) 2026 Pablo D. Dans
# SPDX-License-Identifier: GPL-3.0-or-later

"""The job lists of tools/build_residue_library.py, without running modXNA."""

import importlib.util
import json
import os

from dsxnabuilder.catalog import Catalog

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))


def load_tool():
    spec = importlib.util.spec_from_file_location(
        "build_residue_library", os.path.join(ROOT, "tools", "build_residue_library.py"))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_extended_set_covers_every_fragment(tmp_path):
    """--set extended lists each catalogue fragment outside the curated set with
    canonical partners, in the three positions where it applies."""
    tool = load_tool()
    catalog = Catalog.from_json()
    with open(os.path.join(ROOT, "data", "modxna_catalog_review.json"), encoding="utf-8") as fh:
        review = json.load(fh)
    # an empty modXNA directory: no backbone fragment to compare at P
    jobs = tool.extended(catalog, review, str(tmp_path))
    assert jobs and len(set(jobs)) == len(jobs)
    assert all(cap in ("int", "3cap", "5cap") for *_, cap in jobs)
    curated = {c for job in tool.curated() for c in job[:3]}
    protected = set(review.get("protected", {}).get("codes", []))
    used = {c for job in jobs for c in job[:3]}
    for moiety in ("base", "sugar", "backbone"):
        frags = catalog.by_moiety(moiety)
        assert frags and all(f.moiety == moiety for f in frags)
        missing = {f.code for f in frags} - curated - protected - used - {tool.CAP_5_OH}
        assert not missing, (moiety, sorted(missing))
