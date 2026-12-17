# Changelog

All notable changes to dsXNAbuilder. Versions follow [semantic versioning](https://semver.org/);
between releases the package version carries a `-dev` suffix. Every PDB file records the version
that built it, and the web app shows it in its footer.

## [Unreleased]

## [1.0.1] - 2026-12-17

### Changed
- The page and the README no longer name the source of the table of natural modifications,
  which is to be published on its own. The table is still credited, with the commit and the
  sha256 of the file it comes from, in `LICENSES/README.md`, and the rebuild instructions
  point there. Nothing about what the builder offers changes.

## [1.0.0] - 2026-12-17

This is the version the article describes. The sequence notation, the PDB header, the
topology package and the command line are stable from here on, and a change that breaks
any of them goes in a new major version.

### Added
- The configuration of every phosphorothioate is assigned and reported. It is read from the
  built coordinates with the CIP priorities S > O3′ > O5′ > OP of IUPAC Recommendations 2016
  (Blackburn et al. (2017) *Pure Appl Chem* 89:653), and comes out as `Rp` or `Sp` in a REMARK
  record of the PDB file, in the build summary of the page and in the CLI. modXNA's PS1 and PS2
  fragments share one geometry at phosphorus, so the configuration is the one the transplant
  builds: PS1 puts the sulfur on the OP1 position (**Sp**) and PS2 on the OP2 position (**Rp**).
- The convention is checked against the PDB chemical component GAV, guanosine
  5′-(Rp)-α-thio-triphosphate, the worked example of those recommendations for a sulfur in a
  non-bridging, non-terminal position (`tests/test_stereo.py`).
- `docs/paper/md/systems.py` takes `--dna-ff` and `--only`, to run the same built structure
  under different parameters.

### Changed
- `*R` and `*S` are no longer unverified aliases and build what their names say: `*S` is `*1`
  (Sp) and `*R` is `*2` (Rp). **`*R` used to be an alias of PS1 and `*S` of PS2, which is the
  reverse of the measured assignment.** A bare `*` still warns, now naming the configuration it
  builds.
- The short names of the natural modifications are no longer described as MODOMICS names, in
  the page, the documentation or the message of `UNKNOWN_NAME`. They are the short names
  listed by mod26, which is what the data record; they have not been checked against
  MODOMICS, and 14 of the 138 entries carry none (those are written by residue code).

## [0.3.0] - 2026-12-14

### Added
- The residue library grows from 244 to 1522 residues, each checked in a duplex with tleap and
  sander: every modXNA fragment that builds with canonical partners (188 of 228 bases, 19 of 40
  sugars, 11 of 31 backbones) and 121 naturally occurring RNA modifications from mod26, the
  update of mod08 (pseudouridine, 1-methyladenosine, N6-isopentenyladenosine, …).
- Natural modifications are written by name in brackets: the short name or the
  residue code (`[m1A]` or `[1MA]`, `[Y]` or `[Ψ]` for pseudouridine, `[m5Cm]`). A linkage
  before the name replaces its backbone. An unknown name is the error `UNKNOWN_NAME`, an
  unclosed bracket `BAD_NAME`.
- Residue selector in the modXNA library tab: backbone, sugar and base columns where a choice
  disables what cannot complete a prebuilt residue (internal and at both ends), a search over
  the bases, and a table of the natural modifications. It writes the name of a natural
  modification and an explicit triplet for anything else.
- Pairing letters of the 108 bases of the natural modifications in `data/base_pairing.yaml`:
  the nucleoside each one derives from, by its name in mod26 (inosine pairs as G).
- `data/natural_modifications.json` and `tools/build_natural_mods.py`: name, short
  name, residue code and modXNA triplet of each mod26 modification, with the commit and sha256
  of its table. Rows of the table that share a triplet keep the one the modXNA catalogue names
  its base after (t6A is left out: the base T6A is N6-methyl-N6-threonylcarbamoyladenosine).

### Changed
- modXNA updated to the current main branch (8dda0a4): `frcmod.modxna` gains parameters (among
  them CT–P–OS of the methylphosphonates), several fragments have new atom names, and the
  2′-O-ribosylphosphate sugar (2RP) is new. The 244 previous residues are unchanged.
- The PDB header names a natural modification before its fragments, for example
  "5,2′-O-dimethylcytidine (m5Cm): 5-methylcytosine, 2′-O-methylribose, phosphodiester".
- The web app ships the modXNA catalogue names, so its PDB header describes every residue as
  the command line does.

### Fixed
- When the atom names of a modXNA base contradict its bonds, its atoms are matched to the
  scaffold base by their bonds from the glycosidic atom instead of by name. Pseudouridine
  (modXNA fragment PUU, uracil names, attached through C5) could not be transplanted; it now
  lies on the scaffold uridine turned about N3–C6 and pairs through the same edge. Residues
  whose names agree with their bonds are unchanged.
- `tools/build_residue_library.py --set extended` failed since 0.2.0 (`Catalog.by_moiety` had
  been removed); it now also checks the configuration at P on the backbone fragments of the
  modXNA checkout given with `--modxna`, not on those of `external/modxna`.

## [0.2.1] - 2026-11-05

### Added
- Anonymous visit counts with Umami on danslab.xyz: no cookies, and the page address is sent
  without its query, which holds the strands.

### Changed
- Every source file carries a copyright notice and an SPDX license identifier
  (GPL-3.0-or-later).

## [0.2.0] - 2026-10-16

First public version.

### Builder
- DNA, RNA and DNA:RNA hybrid duplexes in 40 helical forms derived from the 3DNA fiber models
  (A, B, C, D, Z, B′, S and B*-DNA, A- and A′-RNA, hybrids), each nucleotide placed by the screw
  symmetry of its model.
- Both strands typed explicitly (5′→3′ over 3′→5′), with mismatches, overhangs and abasic sites.
- modXNA chemistry on either strand: 244 prebuilt residues (2′-deoxyribose, ribose, 2′-OMe, 2′-F,
  MOE and LNA sugars; A, C, G, T, U and 5-methylcytosine; phosphodiester and the two
  phosphorothioates; internal and terminal forms), transplanted onto the fiber scaffold with
  stereochemistry, bond and contact checks.
- Hydrogens from the Amber or modXNA residue templates, under the names tleap expects; flexible
  2′-O substituents turned out of contacts.
- Every finding reported with a stable code (errors stop the build, warnings do not).

### Output
- A self-describing PDB file (input, model, modified residues and data versions in its header),
  with residue names chosen by the user if wanted.
- Optional Amber/modXNA topology package (tleap input, libraries, frcmod, manifest with the
  command that rebuilds it).
- High-throughput lists in a FASTA-like format: up to 50 duplexes in the web app and 500 on the
  command line, returned as one zip with a report.

### Web app and command line
- Static web app: the Python package runs in the browser (Pyodide in a Web Worker); NGL viewer,
  modXNA library tab, reproducible links, documentation.
- Command-line tool `dsxnabuilder models | build` with the same results.

### Validation
- pytest suite, including base-pair and step parameters checked against CPPTRAJ `nastruct`;
  every library residue built with AmberTools (tleap, sander); end-to-end test of the web app.

[0.2.0]: https://github.com/MMBAI-Lab/dsXNAbuilder/releases/tag/v0.2.0

[0.2.1]: https://github.com/MMBAI-Lab/dsXNAbuilder/releases/tag/v0.2.1

[0.3.0]: https://github.com/MMBAI-Lab/dsXNAbuilder/releases/tag/v0.3.0

[1.0.0]: https://github.com/MMBAI-Lab/dsXNAbuilder/releases/tag/v1.0.0

[1.0.1]: https://github.com/MMBAI-Lab/dsXNAbuilder/releases/tag/v1.0.1
