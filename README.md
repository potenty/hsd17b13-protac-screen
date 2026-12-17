# Membrane-aware PROTAC feasibility screen for HSD17B13

Code and results for a computational screen of where, and with what linker, a CRBN-recruiting PROTAC
can attach to HSD17B13, a lipid-droplet and ER-membrane enzyme (a MASH target). Author: Emmanuel Brown.

**Status: computational only.** Nothing here has been synthesised, tested for binding, or tested for
degradation. The designs are candidates for follow-up, not validated degraders.

## What the pipeline does

1. **Rigid placements.** Random rigid placements of a CRL4-CRBN assembly (about 19,000 atoms) within the
   reach of a tethered PROTAC, filtered for clashes with HSD17B13 (2.6 A cutoff, calibrated on 6BOY).
2. **Membrane test.** A membrane plane is estimated from the protein's membrane-anchor residues and tested
   under 8 directions; placements must keep the E3 assembly on the cytosolic side.
3. **Explicit linker.** For surviving placements, RDKit (ETKDGv3) embeds the full PROTAC with the warhead
   and pomalidomide fixed, then checks linker clashes and MMFF94 strain.
4. **Lysine reach.** For each valid placement, the distance from the E2 reference atom (UBE2D1 Cys85 SG,
   from 9V0B chain D) to every lysine NZ is measured; reach is counted at 15 A (calibrated on dBET6 and
   dBET23), and lysines are checked for solvent exposure and cytosolic side.
5. **Controls.** The same steps run on crystal degraders dBET6 (6BOY), dBET23 (6BN7) and MZ1 (5T35).

## Main result

Working lead **C5-PEG8** (compound-1 warhead with an ether at C5, a PEG linker, pomalidomide):
a lysine within 15 A of the E2 reference atom in 15 of 36 valid placements (42%, 95% Wilson range 27-58%).
Fallback **F7-PEG11**: 12 of 46 (26%). Longer linkers (15 and 18 bonds) reach a lysine in only 8-14% of
placements (shares of geometrically valid placements, not degradation probabilities). See the paper for the weaknesses (small n, dependence on the estimated membrane direction,
untested effect of the C5 ether on binding).

SMILES:
- C5-PEG8 (crystal cyclohexane configuration, glutarimide unspecified): `O=C1CCC(N2C(=O)c3cccc(NCCOCCOCCOc4cccc(OC[C@@H]5CC[C@](O)(CNC(=O)c6ccc(O)c(F)c6)CC5)c4F)c3C2=O)C(=O)N1`
- F7-PEG11 (same convention): `O=C1CCC(N2C(=O)c3cccc(NCCOCCOCCOCCOc4ccccc4OC[C@@H]4CC[C@](O)(CNC(=O)c5ccc(O)c(F)c5)CC4)c3C2=O)C(=O)N1`
- Linker names: PEGn = n chain atoms between the ether O and the pomalidomide amine N (PEG8 = O-CH2CH2-O-CH2CH2-O-CH2CH2-NH, i.e. 3 ethylene-glycol units, 9 tether bonds), not an ethylene-glycol repeat count.

## Layout

- `code/` Python scripts (sampler, membrane model, linker screen, lysine reach). They load each other
  with `exec` from `$CS_WORKDIR/.cache/`.
- `results/` JSON outputs behind the paper's tables and figures.
- `figures/` the figure PDFs.
- `fetch_structures.sh` downloads the PDB entries (8G9V, 8G89, 8G93, 8G84, 9V0B, 6BOY, 6BN7, 5T35).

## Running it

```bash
pip install -r requirements.txt
export CS_WORKDIR=$PWD
./fetch_structures.sh          # puts the structures in .cache/
cp code/*.py .cache/           # scripts expect to live next to the structures
```

The human-frame runs also need chain F and G frame files (`H8G9V_F.cif`, `H8G9V_G.cif`) that were built
from 8G9V with `human_scan.py`. The entry point for lysine-reach runs is `run_degr(...)` in `code/degr_lib.py`.

## Pre-submission audit (Dec 2026)

`audit/` holds the checks behind the revised manuscript: `stats_audit.py` (de-duplicated reach counts; see `TRACEABILITY.md`),
`stereo_embed_audit.json` and `eref_stereo_audit.json` (stereochemistry of the embeddings and of the strain reference),
`make_structure_figures.py` (Fig. 1 and the design gallery, with MW/cLogP recomputed from the drawn structures).
Findings that changed the paper: three rows of the reach table had counted the same placements twice (now removed; the lead and
fallback counts were not affected); the three-carbon negative control produced no conformers (so it tests nothing about clashes);
stereochemistry is only partly controlled (below); seeds were fixed for most stages (below).

## Stereochemistry

- Warhead heavy atoms are fixed at the crystal coordinates in every embedding, so the cyclohexane keeps its crystal (1r,4r)
  configuration; the SMILES in `results/` and in the paper omit it (a reporting omission, MW unaffected).
  Stereo-explicit lead SMILES (warhead stereo, glutarimide unspecified) are in `audit/design_structures_recomputed.json`.
- The glutarimide centre is (S) in placed poses because it comes from the Boltz-derived pomalidomide frame
  (`inputs/boltz_peg2_model_0.cif`); this was not verified against a CRBN crystal ligand.
- Ether attachment at C12, C13, C15 creates a ring stereocentre that is not controlled.
- The strain reference (`free_reference`) embeds the stereo-unspecified molecule; configuration-matched references differ by
  +7.4 (C5-PEG8) and -6.3 (F7-PEG11) kcal/mol (`audit/eref_stereo_audit.json`, 100 conformers each, one seed).

## Seeds and reproducibility

- `human_scan.py`, `human_designs.py`, `degr_lib.py`: placement sampler seeded with `zlib.crc32` of the run label (deterministic).
- Exit scans: integer seeds set in the notebook (`project/results/notebook.ipynb`, e.g. 2026, 99, 777).
- 30-design dog screen (`design_screen.json`): sampler seeded from Python's `hash((attach, linker))`, which changes between
  interpreter sessions, so that screen is one realisation and cannot be regenerated exactly.
- RDKit embedding seeds: 5 (poses), 7 (`design_lib.embed`), 11 (free reference); multithreaded.
- Versions: Python 3.13.18, RDKit 2026.09.3, NumPy 2.5.3, SciPy 1.18.1, Biopython 1.88 (`environment.lock.json`).
- The CRBN frame comes from `inputs/boltz_peg2_model_0.cif`. The Boltz input for that run is not preserved
  (`project/results/hsd17b13_crbn_boltz_test.yaml` from the notebook is a different HSD17B13-CRBN test).
- The pipeline has **not** been re-run end to end from this repository; the saved JSON files are the record. Expect a rerun to
  reproduce the pattern, not every count.

## Known limitations of this code release

- **Rough packaging.** Scripts were written for an interactive session, load each other with `exec`, and have no tests or
  command-line interface.
- **Method limits.** The sampler is rigid (no protein flexibility), the membrane is a single estimated plane, and controls cover
  three crystal degraders, so low placement fractions are not evidence of infeasibility. Wilson intervals assume independent
  placements, which they are not.

## Software versions

Python 3.13.18, NumPy 2.5.3, SciPy 1.18.1, Biopython 1.88 (Shrake-Rupley SASA), RDKit 2026.09.3 (ETKDGv3, MMFF94).
