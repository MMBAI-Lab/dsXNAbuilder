# Copyright (C) 2026 Pablo D. Dans
# SPDX-License-Identifier: GPL-3.0-or-later

"""
dsxnabuilder.reslib
===================

Prebuilt modXNA residues and the *local transplant* that installs them on the
fiber scaffold.

Transplant
----------
The scaffold nucleotide sits exactly in its fiber frame. A modXNA residue
(built and relaxed in isolation by modxna.sh) shares most heavy atoms with it:
sugar and backbone atoms by name, base atoms by topology from the glycosidic
atom (see _base_by_topology). The transplant keeps the scaffold coordinates of
every shared atom,
so the helical frame and the O3'-P continuity stay exact and the sugar keeps
the model's pucker; only the atoms unique to the modXNA residue (2'-F, the
2'-O-methyl or MOE chain, the LNA bridge, 5-methyl, ...) are placed, one by
one in breadth-first order from the shared core, by superposing the library
coordinates of their already placed neighbours within two bonds (three if
fewer than three are available) onto the placed coordinates. Bond lengths,
angles and the torsions around the new atoms therefore come from the modXNA
residue, and the strain left where a new ring closes onto the scaffold (LNA on
a pucker other than its own) is measured and reported.

Phosphorothioates are placed by an explicit rule rather than by fitting. Both
modXNA fragments PS1 and PS2 put the sulfur on the same pro-chiral position of
their own coordinates and differ only in which oxygen they keep (PS1 keeps
OP2, PS2 keeps OP1), so a fit would give the same diastereomer for both. Here
the sulfur takes the place of the oxygen that the fragment does *not* keep:
PS1 puts S on the scaffold's OP1, PS2 on its OP2, with OP1/OP2 in the Amber
convention (the scaffold is relabelled by chirality in
tools/derive_fiber_models.py). The absolute Rp/Sp labels are not asserted.
Every other backbone modified at phosphorus (methylphosphonate, phosphoryl
guanidine, ...) keeps the handedness its new group has in the modXNA residue
(see _phosphorus_rule): unlike PS1/PS2, those pairs are mirror images at P.

Checks
------
A transplant is refused rather than returned wrong: every carbon or sulfur
stereocentre must keep the handedness it has in the modXNA residue (a shared
substituent such as the O2' of arabinose, which the scaffold puts on the
ribose face, is placed from the residue instead; ring atoms cannot be), every
bond must keep its length within GEOMETRY_TOL and no two atoms three or more
bonds apart may come closer than CONTACT_MIN. modXNA atom names with a leading
digit are read as tleap reads them back from a PDB ("1H15" -> "H151").
"""

from __future__ import annotations

import json
import os
import re
from typing import Dict, List, Optional, Tuple

import numpy as np

from .geometry import kabsch
from .graph import ring_atoms, within
from .issues import Issue
from .offlib import OffUnit, parse_off, rename_unit
from .paths import DATA, FRCMOD, RESIDUE_DIR
from .structure import element_of

STRAIN_TOL = 0.15     # A, bond length change where a new atom closes a ring
GEOMETRY_TOL = 0.30   # A, bond length change that makes a transplant unusable
CONTACT_MIN = 2.0     # A, non-bonded atoms of one residue (1-4 and beyond)
CHIRAL_MIN = 0.25     # |u1 . (u2 x u3)| of a tetrahedral centre is ~0.5-0.6; planar ~0
# Scaffold atoms that always keep their fiber coordinates: furanose ring,
# backbone and glycosidic atoms (they define the helical frame and O3'-P).
CORE_ATOMS = {"P", "OP1", "OP2", "O5'", "C5'", "C4'", "O4'", "C3'", "O3'", "C2'", "C1'",
              "N9", "N1"}
BOND_MAX = 1.75       # A, heavy-atom bonds of the scaffold base, read from its geometry
SUGAR_ON_C1 = ("O4'", "C2'")     # the neighbours of C1' that are not the base
ELEMENT_SYMBOL = {1: "H", 5: "B", 6: "C", 7: "N", 8: "O", 9: "F", 14: "Si", 15: "P", 16: "S",
                  17: "Cl", 34: "Se", 35: "Br", 53: "I"}
# Ring-closure relaxation (_refine): weights of the 1-2 and 1-3 distance terms,
# gradient step (A^-1 per unit weight) and number of steps.
REFINE_W_BOND = 4.0
REFINE_W_ANGLE = 0.3
REFINE_STEP = 0.05
REFINE_ITERS = 400


def tleap_name(name: str) -> str:
    """Atom name as tleap reads it from a PDB: leading digits move to the end
    (old PDB convention, "1H15" -> "H151"). modXNA names some hydrogens with a
    leading digit; written as such, tleap would not match them to the unit."""
    m = re.match(r"^(\d+)(\D.*)$", name)
    return m.group(2) + m.group(1) if m else name


def duplicate_names(unit: OffUnit) -> List[str]:
    """Atom names that occur twice in a unit (as tleap reads them)."""
    seen, out = set(), []
    for n in unit.atom_names:
        if n in seen and n not in out:
            out.append(n)
        seen.add(n)
    return out


def _tleap_names(unit: OffUnit) -> OffUnit:
    unit.atom_names = [tleap_name(n) for n in unit.atom_names]
    return unit


def _rename_atoms_off(text: str) -> str:
    """Apply tleap_name to the quoted atom names of an OFF file."""
    return re.sub(r'"(\d+\D[^"\s]*)"', lambda m: f'"{tleap_name(m.group(1))}"', text)


def residue_key(backbone: str, sugar: str, base: str, cap: str) -> str:
    """Key of a prebuilt residue in data/residue_index.json."""
    return f"{backbone}-{sugar}-{base}-{cap}"


class ResidueLibrary:
    """The prebuilt modXNA residues (one OFF file each) and frcmod.modxna.

    The CLI reads them from ``web/lib``; in the browser the worker fetches the
    files a build needs and hands them over with :meth:`provide`.
    """

    def __init__(self, index: dict, root: Optional[str] = None,
                 frcmod_path: Optional[str] = None):
        self.index = index
        self.residues: Dict[str, dict] = index.get("residues", {})
        self.unit_name = index.get("unit", "MXR")
        self.root = root
        self.frcmod_path = frcmod_path
        self._texts: Dict[str, str] = {}
        self._units: Dict[str, OffUnit] = {}
        self._frcmod: Optional[str] = None

    @classmethod
    def load_default(cls) -> "ResidueLibrary":
        """The curated library of the repository (files may be absent: tests
        that need them are skipped)."""
        with open(os.path.join(DATA, "residue_index.json"), encoding="utf-8") as fh:
            index = json.load(fh)
        return cls(index, RESIDUE_DIR if os.path.isdir(RESIDUE_DIR) else None,
                   FRCMOD if os.path.exists(FRCMOD) else None)

    # ------------------------------------------------------------------
    def key_for(self, spec) -> str:
        """Library key of a residue (seqlang.ResidueSpec)."""
        return residue_key(spec.backbone, spec.sugar, spec.base, spec.cap)

    def has(self, spec) -> bool:
        """Whether the library has the residue."""
        return self.key_for(spec) in self.residues

    def provide(self, libs: Optional[Dict[str, str]] = None,
                frcmod: Optional[str] = None) -> None:
        """Library texts fetched by the browser (key -> OFF text)."""
        for k, v in (libs or {}).items():
            self._texts[k] = v
            self._units.pop(k, None)
        if frcmod:
            self._frcmod = frcmod

    def text(self, key: str) -> str:
        """OFF text of a residue, read from disk when it was not provided."""
        if key not in self._texts:
            if self.root is None:
                raise KeyError(f"residue library file for {key} was not provided")
            with open(os.path.join(self.root, self.residues[key]["file"]), encoding="utf-8") as fh:
                self._texts[key] = fh.read()
        return self._texts[key]

    def unit(self, key: str) -> OffUnit:
        """The modXNA unit, with atom names as tleap reads them back from the PDB."""
        if key not in self._units:
            self._units[key] = _tleap_names(parse_off(self.text(key))[self.unit_name])
        return self._units[key]

    def frcmod(self) -> str:
        """Text of frcmod.modxna."""
        if self._frcmod is None:
            if self.frcmod_path is None:
                raise KeyError("frcmod.modxna was not provided")
            with open(self.frcmod_path, encoding="utf-8") as fh:
                self._frcmod = fh.read()
        return self._frcmod

    # ------------------------------------------------------------------
    def install(self, spec, names: List[str], xyz: np.ndarray,
                strand: Optional[str] = None) -> Tuple[List[str], np.ndarray, dict]:
        """Transplant the residue of ``spec`` onto a scaffold nucleotide.

        Returns its heavy atoms and a dict with the residue key, the atoms
        placed and the issues: TRANSPLANT_FAILED (error) when the result
        fails a check, TRANSPLANT_STRAIN (warning) for strained ring closures.
        """
        key = self.key_for(spec)
        new_names, new_xyz, report = transplant(self.unit(key), names, xyz)
        issues = []
        bad = report["distorted"][:3] + report["contacts"][:3]
        if report["stereo"]:
            bad.insert(0, f"configuration at {', '.join(report['stereo'])}")
        if bad:
            issues.append(Issue("error", spec.column, "TRANSPLANT_FAILED",
                                f"{spec.token}: the {'/'.join(spec.triplet())} residue does not fit "
                                f"the fiber scaffold ({'; '.join(bad)})",
                                {"token": spec.token, "triplet": "/".join(spec.triplet()),
                                 "detail": "; ".join(bad)}, strand))
        if report["strained"]:
            issues.append(Issue("warning", spec.column, "TRANSPLANT_STRAIN",
                                f"{spec.token}: modified atoms close onto the scaffold with "
                                f"strained bonds ({', '.join(report['strained'][:3])}); "
                                "minimize before MD",
                                {"token": spec.token, "bonds": ", ".join(report["strained"][:3])},
                                strand))
        return new_names, new_xyz, {"key": key, "placed": report["placed"], "issues": issues}

    def package_libs(self, result, provided: Optional[Dict[str, str]] = None
                     ) -> Tuple[Dict[str, str], str]:
        """OFF files renamed to the residue names used in the PDB."""
        self.provide(provided)
        out: Dict[str, str] = {}
        for r in result.modified():
            fname = f"{r.resname}.lib"
            if fname in out:
                continue
            # atoms first: a residue name the user chose may start with a digit
            out[fname] = rename_unit(_rename_atoms_off(self.text(self.key_for(r.spec))),
                                     self.unit_name, r.resname)
        return out, self.frcmod()


# --------------------------------------------------------------------------
def transplant(unit: OffUnit, names: List[str], xyz: np.ndarray
               ) -> Tuple[List[str], np.ndarray, dict]:
    """Install ``unit`` (heavy atoms) on a scaffold nucleotide (names, xyz).

    The report lists the atoms placed, strained ring closures (a warning) and
    what makes the result unusable: stereocentres whose configuration differs
    from the modXNA residue (``stereo``), bonds of the residue stretched or
    compressed beyond GEOMETRY_TOL (``distorted``) and non-bonded atoms closer
    than CONTACT_MIN (``contacts``), as when the scaffold ring cannot carry the
    sugar (L- or alpha-sugars, unlocked rings) or base atoms share names with a
    different ring.
    """
    lib = unit.coords()
    heavy = unit.heavy_atoms()
    hset = set(heavy)
    unb = unit.neighbours()
    nb = {a: [b for b in unb[a] if b in hset] for a in heavy}
    elements = dict(zip(unit.atom_names, unit.elements))
    sc, glycosidic = _base_by_topology(dict(zip(names, xyz)), nb, elements)
    special = _phosphorus_rule(nb, hset, sc, lib, elements)
    core = CORE_ATOMS | ({glycosidic} if glycosidic else set())
    placed, released = _keep_scaffold(heavy, nb, sc, special, core)
    _place_on_phosphorus(placed, special, sc, lib)
    new = [a for a in heavy if a not in placed]
    order = _place(new, placed, lib, nb, unit.name)
    if released:
        _refine(list(new), placed, lib, nb)
    # stereocentres: carbon and sulfur (a three-coordinate N or O inverts freely)
    centres = {n for n, e in elements.items() if e in (6, 16) and n in hset}
    stereo, redo, redo_order = _fix_stereo(placed, sc, lib, nb, centres, special, unit.name)
    order += redo_order
    new += redo
    strained, distorted = _bond_changes(unit, hset, lib, placed, set(new) | set(special))
    out_names = list(heavy)
    out_xyz = np.array([placed[a] for a in out_names])
    if not np.all(np.isfinite(out_xyz)):        # _refine diverged on a ring closure
        distorted.insert(0, "ring closure did not converge")
    return out_names, out_xyz, {"placed": order + list(special), "strained": strained,
                                "stereo": stereo, "distorted": distorted,
                                "contacts": _close_contacts(out_names, out_xyz, nb)}


def _base_by_topology(sc: Dict[str, np.ndarray], nb: Dict[str, List[str]],
                      elements: Dict[str, int]) -> Tuple[Dict[str, np.ndarray], Optional[str]]:
    """The scaffold with its base atoms renamed after the residue atoms they
    correspond to, and the residue's glycosidic atom (None if not found).

    Base atoms are shared by name as long as the names agree with the bonds.
    When they do not, they are matched by their bonds from the glycosidic
    atom: modXNA names pseudouridine (PUU) as uracil but attaches it through
    C5, so by name its C2, O2 and N1 would sit where uracil has its C2, O2 and
    N1 and the ring would be bonded to C1' through the wrong atom. Matched by
    topology, PUU lies on the uracil of the scaffold turned 180 degrees about
    N3-C6, as pseudouridine does in a duplex, and keeps the Watson-Crick edge.
    Without a single glycosidic atom on both sides (abasic, acyclic) names
    are used.
    """
    u_gly = _glycosidic(nb)
    s_atoms = [a for a in sc if element_of(a) != "H"]
    s_nb = {a: [b for b in s_atoms if b != a and np.linalg.norm(sc[a] - sc[b]) < BOND_MAX]
            for a in s_atoms}
    s_gly = _glycosidic(s_nb)
    if u_gly is None or s_gly is None:
        return sc, None
    s_base = [s_gly] + within(s_nb, s_gly, len(s_nb), through=set(s_nb) - {"C1'"})
    u_base = [u_gly] + within(nb, u_gly, len(nb), through=set(nb) - {"C1'"})
    if set(SUGAR_ON_C1) & (set(s_base) | set(u_base)):      # base bridged to the sugar
        return sc, None
    shared = (set(u_base) & set(s_base)) | {"C1'"}
    if all((b in nb[a]) == (b in s_nb[a]) for a in shared for b in shared if a < b):
        return sc, u_gly
    u_elem = {a: ELEMENT_SYMBOL.get(elements.get(a), "?") for a in u_base}
    match = _match_base(s_nb, s_base, nb, u_base, u_elem)
    out = {a: x for a, x in sc.items() if a not in s_base}
    for s, u in match.items():
        out[u] = sc[s]
    return out, u_gly


def _glycosidic(nb: Dict[str, List[str]]) -> Optional[str]:
    """The one base atom bonded to C1', or None."""
    found = [b for b in nb.get("C1'", []) if b not in SUGAR_ON_C1]
    return found[0] if len(found) == 1 else None


def _match_base(s_nb: Dict[str, List[str]], s_base: List[str], u_nb: Dict[str, List[str]],
                u_base: List[str], u_elem: Dict[str, str]) -> Dict[str, str]:
    """Scaffold base atom -> residue base atom, starting from the glycosidic
    atoms (first in ``s_base`` and ``u_base``): bonds are kept both ways, then
    as many atoms as possible are matched, of the same element, of the same
    name (in that order). Ring atoms may change element (C5 of pseudouridine
    on N1 of uridine); a substituent only matches one of its own element, so
    the S of a thio base is placed from the residue, not on the scaffold's O.
    Candidates are tried in name order, so ties always give the same answer."""
    u_set = set(u_base)
    s_ring = ring_atoms({a: [b for b in s_nb[a] if b in s_base] for a in s_base})
    u_ring = ring_atoms({a: [b for b in u_nb[a] if b in u_set] for a in u_base})
    best: List = [{}, (-1, -1, -1)]

    def score(m: Dict[str, str]) -> Tuple[int, int, int]:
        return (len(m), sum(element_of(s) == u_elem[u] for s, u in m.items()),
                sum(s == u for s, u in m.items()))

    def extend(i: int, m: Dict[str, str], used: set) -> None:
        if i == len(s_base):
            sc_m = score(m)
            if sc_m > best[1]:
                best[0], best[1] = dict(m), sc_m
            return
        s = s_base[i]
        done = [t for t in s_nb[s] if t in m]
        if done:
            cands = sorted(u for u in u_nb[m[done[0]]] if u in u_set and u not in used)
            for u in cands:
                if element_of(s) != u_elem[u] and not (s in s_ring and u in u_ring):
                    continue
                if all((t in s_nb[s]) == (v in u_nb[u]) for t, v in m.items()):
                    m[s] = u
                    used.add(u)
                    extend(i + 1, m, used)
                    used.discard(u)
                    del m[s]
        extend(i + 1, m, used)              # leave s unmatched

    extend(1, {s_base[0]: u_base[0]}, {u_base[0]})
    return best[0]


def _keep_scaffold(heavy: List[str], nb: Dict[str, List[str]], sc: Dict[str, np.ndarray],
                   special: Dict[str, str], core: set = CORE_ATOMS
                   ) -> Tuple[Dict[str, np.ndarray], set]:
    """The shared atoms at their scaffold coordinates, and the shared
    substituents released for a ring closure (placed again from the residue).

    Ring closure (LNA/cEt bridge C4'-C6'-O2'): a shared substituent bonded to
    a new atom that also bonds to the scaffold core must move with the bridge;
    left at the ribose O2' position it makes the bridge 0.6 A too long.
    """
    placed: Dict[str, np.ndarray] = {}
    for a in heavy:
        if a in sc and a not in special:
            placed[a] = np.array(sc[a], float)
    released = set()
    for a in heavy:
        if a in placed:
            continue
        shared_nb = [b for b in nb[a] if b in placed]
        if len(shared_nb) >= 2:
            for b in shared_nb:
                if b not in core:
                    placed.pop(b, None)
                    released.add(b)
    return placed, released


def _place_on_phosphorus(placed: Dict[str, np.ndarray], special: Dict[str, str],
                         sc: Dict[str, np.ndarray], lib: Dict[str, np.ndarray]) -> None:
    """Each atom chosen by _phosphorus_rule goes along the P-O bond of the
    scaffold oxygen it takes the place of, at its own P-X distance."""
    for s_name, o_name in special.items():
        v = sc[o_name] - sc["P"]
        d = float(np.linalg.norm(lib[s_name] - lib["P"]))
        placed[s_name] = sc["P"] + d * v / np.linalg.norm(v)


def _fix_stereo(placed: Dict[str, np.ndarray], sc: Dict[str, np.ndarray],
                lib: Dict[str, np.ndarray], nb: Dict[str, List[str]], centres: set,
                special: Dict[str, str], unit_name: str
                ) -> Tuple[List[str], List[str], List[str]]:
    """Re-place shared substituents around inverted stereocentres.

    A shared substituent kept from the scaffold can sit on the wrong face for
    this sugar (O2' of arabinose: the scaffold puts it where ribose has it).
    Such atoms are placed from the residue instead; core and ring atoms
    cannot be. Returns the centres still inverted, the atoms re-placed and
    the order they were placed in.
    """
    stereo = _stereo_mismatches(lib, placed, nb, centres)
    rings = ring_atoms(nb)
    redo = sorted({a for c in stereo for a in [c] + nb[c]
                   if a in sc and a not in CORE_ATOMS and a not in special and a not in rings})
    if not redo:
        return stereo, [], []
    for a in redo:
        placed.pop(a)
    order = _place(redo, placed, lib, nb, unit_name)
    return _stereo_mismatches(lib, placed, nb, centres), redo, order


def _bond_changes(unit: OffUnit, hset: set, lib: Dict[str, np.ndarray],
                  placed: Dict[str, np.ndarray], moved: set) -> Tuple[List[str], List[str]]:
    """Heavy-atom bonds whose length differs from the residue's: (strained,
    distorted). Distorted is beyond GEOMETRY_TOL anywhere; strained is beyond
    STRAIN_TOL on a bond to an atom the transplant placed (``moved``)."""
    strained, distorted = [], []
    for i, j in unit.bonds:
        a, b = unit.atom_names[i], unit.atom_names[j]
        if a not in hset or b not in hset:
            continue
        d0 = float(np.linalg.norm(lib[a] - lib[b]))
        d1 = float(np.linalg.norm(placed[a] - placed[b]))
        if abs(d1 - d0) > GEOMETRY_TOL:
            distorted.append(f"{a}-{b} {d1:.2f}/{d0:.2f} A")
        elif {a, b} & moved and abs(d1 - d0) > STRAIN_TOL:
            strained.append(f"{a}-{b} {d1:.2f}/{d0:.2f} A")
    return strained, distorted


def _phosphorus_rule(nb: Dict[str, List[str]], hset: set, sc: Dict[str, np.ndarray],
                     lib: Dict[str, np.ndarray], elements: Dict[str, int]) -> Dict[str, str]:
    """Atoms on P -> scaffold oxygen whose position each one takes.

    The scaffold's non-bridging oxygens follow the Amber convention,
    V(OP1, OP2, O5') < 0 about P. A backbone modified at phosphorus keeps one
    of them and puts a new group X on the other position; X takes the scaffold
    position with the handedness it has in the modXNA residue (OP1 when
    V(X, kept O, O5') < 0, otherwise OP2) and the kept oxygen the other one.
    The oxygen names of the fragments cannot be used for this: most pairs (MP,
    PR, IB, MO, PC, PN, WX, ZV) name them opposite to the Amber convention.

    Phosphorothioates are the exception. modXNA's PS1 and PS2 have the same
    geometry at P, so their names decide: PS1 keeps OP2 and gets S on OP1, PS2
    the reverse (the absolute Rp/Sp is not asserted). PSS: S1 on OP1, S2 on OP2.
    Other patterns keep the geometry of the residue.
    """
    if "P" not in sc or "P" not in hset:
        return {}
    missing = [o for o in ("OP1", "OP2") if o not in hset and o in sc]
    # bridging atoms (bonded to the sugar, e.g. N5' of a phosphoramidate) stay put
    new = sorted(b for b in nb["P"] if b not in sc and "C5'" not in nb[b])
    if missing == ["OP1", "OP2"] and new == ["S1", "S2"]:
        return {"S1": "OP1", "S2": "OP2"}
    if len(missing) != 1 or len(new) != 1:
        return {}
    x, kept = new[0], "OP2" if missing[0] == "OP1" else "OP1"
    if elements.get(x) == 16 or "O5'" not in lib:
        return {x: missing[0]}
    p = lib["P"]
    v = float(np.dot(lib[x] - p, np.cross(lib[kept] - p, lib["O5'"] - p)))
    slot = "OP1" if v < 0 else "OP2"
    if slot == missing[0]:
        return {x: slot}
    return {x: slot, kept: missing[0]}


def _place(atoms: List[str], placed: Dict[str, np.ndarray], lib: Dict[str, np.ndarray],
           nb: Dict[str, List[str]], unit_name: str) -> List[str]:
    """Place ``atoms`` one by one, most-anchored first, by local superposition."""
    order: List[str] = []
    pending = set(atoms)
    while pending:
        progress = False
        # atoms with the most placed neighbours first; ties by name, so that the
        # result does not depend on set order (string hashing differs per process)
        cands = sorted(pending, key=lambda a: (-sum(b in placed for b in nb[a]), a))
        for a in cands:
            if not any(b in placed for b in nb[a]):
                continue
            refs = [b for b in within(nb, a, 2) if b in placed]
            if len(refs) < 3:
                refs = [b for b in within(nb, a, 3) if b in placed]
            if len(refs) < 3:
                continue
            R, t, _ = kabsch(np.array([lib[r] for r in refs]),
                             np.array([placed[r] for r in refs]))
            placed[a] = R @ lib[a] + t
            order.append(a)
            pending.discard(a)
            progress = True
            break
        if not progress:
            raise ValueError(f"cannot place atoms {sorted(pending)} of {unit_name}")
    return order


def _chirality(pos: Dict[str, np.ndarray], c: str, ns: List[str]) -> float:
    """Signed volume of the unit vectors from ``c`` to its first three neighbours."""
    u = [(pos[n] - pos[c]) / np.linalg.norm(pos[n] - pos[c]) for n in ns[:3]]
    return float(np.dot(u[0], np.cross(u[1], u[2])))


def _stereo_mismatches(lib: Dict[str, np.ndarray], placed: Dict[str, np.ndarray],
                       nb: Dict[str, List[str]], centres: set) -> List[str]:
    """sp3 ``centres`` (three or more heavy neighbours, not planar in the residue)
    whose handedness differs from the modXNA residue, or that came out flat.
    Phosphorus is not among them: its configuration follows _phosphorus_rule."""
    out = []
    for c, ns in nb.items():
        if c not in centres or len(ns) < 3:
            continue
        ns = sorted(ns)
        v0 = _chirality(lib, c, ns)
        if abs(v0) < CHIRAL_MIN:
            continue
        v1 = _chirality(placed, c, ns)
        if v0 * v1 <= 0 or abs(v1) < CHIRAL_MIN / 2:
            out.append(c)
    return sorted(out)


def _close_contacts(names: List[str], xyz: np.ndarray, nb: Dict[str, List[str]]) -> List[str]:
    """Atom pairs of the residue three or more bonds apart closer than CONTACT_MIN."""
    d = np.linalg.norm(xyz[:, None, :] - xyz[None, :, :], axis=2)
    out = []
    for i, j in zip(*np.nonzero(np.triu(d < CONTACT_MIN, 1))):
        a, b = names[i], names[j]
        if b not in within(nb, a, 2):
            out.append(f"{a}...{b} {d[i, j]:.2f} A")
    return out


def _refine(movable: List[str], placed: Dict[str, np.ndarray], lib: Dict[str, np.ndarray],
            nb: Dict[str, List[str]], iters: int = REFINE_ITERS) -> None:
    """Relax ring-closing new atoms to the library 1-2 and 1-3 distances.

    Only the new atoms move; the scaffold stays fixed. Used when new atoms
    close a ring onto the scaffold (LNA/cEt bridge), so that the misfit between
    the fiber sugar and the bicyclic library sugar is spread over bond angles
    instead of being left in one bond. Plain gradient descent: a handful of
    atoms, no external dependency (runs in Pyodide).
    """
    mov = set(movable)
    pairs = []
    for a in movable:
        for b in nb[a]:
            pairs.append((a, b, REFINE_W_BOND))
            for c in nb[b]:
                if c != a:
                    pairs.append((a, c, REFINE_W_ANGLE))
    target = {(a, b): float(np.linalg.norm(lib[a] - lib[b])) for a, b, _ in pairs}
    for _ in range(iters):
        grad = {a: np.zeros(3) for a in movable}
        for a, b, w in pairs:
            r = placed[a] - placed[b]
            d = float(np.linalg.norm(r)) or 1e-9
            g = 2.0 * w * (d - target[(a, b)]) * r / d
            grad[a] += g
            if b in mov:
                grad[b] -= g
        for a in movable:
            placed[a] = placed[a] - REFINE_STEP * grad[a]
