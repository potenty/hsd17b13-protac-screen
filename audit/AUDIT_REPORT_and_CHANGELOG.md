# Pre-submission audit: HSD17B13 membrane-aware PROTAC paper (ICCABS 2027)

Audit date 17 Dec 2026. Scope: the six issues you listed. Method: I read the manuscript against the code, result JSONs and the original notebook, and re-ran checks where a claim could be tested. Nothing was invented or optimised. No reported scientific result was silently changed; the three numbers that changed are listed in Section 2, Issue 3.

Evidence files (all in the GitHub repo under `audit/`): `stats_audit.py/json`, `TRACEABILITY.md`, `stereo_embed_audit.json`, `eref_stereo_audit.json`, `design_structures_recomputed.json`, `make_structure_figures.py`.

## 1. Summary

| # | Issue | Severity | Affects | Verified? | Outcome |
|---|---|---|---|---|---|
| 3a | Table 3 counted identical placements twice (3 rows) | **High** (a wrong number in a table and a figure) | Presentation of results, interpretation | Yes, by code | Fixed; lead and fallback numbers and the abstract's "8 to 14%" unaffected |
| 2 | Negative control: no result was reported, and the one that exists is inconclusive | **High** (the paper implied a control that was never informative) | Presentation, interpretation | Yes (control JSON and notebook) | Result now stated; claims narrowed |
| 1 | Stereochemistry omitted from SMILES, Fig. 5 and reported structures | Medium | Presentation (cyclohexane); methodology (three items) | Yes, by code | Documented, figures redrawn, limitation added |
| 5 | Reproducibility: seed statement partly wrong, Boltz frame missing from repo, versions not stated | Medium | Methodology, presentation | Yes | Fixed in text and repo; not re-run end to end |
| 4 | Membrane model wording ("blocked", "incompatible") | Medium | Interpretation | Yes (text) | Reworded; planar-model caveats added |
| 3b | Wilson intervals assume independence | Medium | Interpretation | Yes (reasoning plus data structure) | Caveat added; intervals kept |
| 6 | PEG nomenclature and Fig. 5 | Low to medium | Presentation | Yes | Defined; figures redrawn |
| 7 | Strain-reference stereo mismatch (found during Issue 1) | Medium | Methodology | Yes, 100-conformer test | Limitation added; reported strain numbers left unchanged |

## 2. Findings, one by one

### Issue 1. Stereochemical consistency

**What the manuscript said.** The compound 1 warhead is named with stereo ((1r,4r)), but every SMILES and Fig. 5 drew it flat; the reported MW and cLogP came from the flat SMILES.

**Evidence.**
- RCSB definition of ligand YXW: InChIKey GPSLYTIDVZDODP-HNSKJHPRSA-N, a single cis/trans relation (pseudo-asymmetric r,r); the molecule is achiral.
- Stereo built from the 3D coordinates of YXW in 8G89 chain A and 8G93 chains A and B gives the same InChIKey for all three. The cyclohexane in the crystal is the (1r,4r) form.
- In every embedding the warhead heavy atoms are fixed to crystal coordinates (deviation 0.00 Å, median and maximum over 40 conformers for F7, C5, C12, C13, C15 with PEG8). So the modelled geometry always has the crystal configuration.
- Unspecified stereo does change two things (all in `audit/stereo_embed_audit.json`):
  - Glutarimide centre. Free embeddings give R and S roughly 16:24; in the placed poses the pomalidomide atoms are fixed by the Boltz-derived frame, which is (S). That configuration was not checked against a CRBN crystal ligand (9V0B's CRBN-site ligand is not pomalidomide).
  - New ring stereocentre at C12, C13, C15. The ether on a ring CH2 creates a stereocentre whose configuration is not controlled (C12: 38 of 40 embeddings one epimer; C13: 38 of 40; C15: 40 of 40). Also, for these 2-neighbour atoms the exit vector is the bisector of the ring bonds, not an axial or equatorial direction. F7 and C5 (the lead and fallback) are aromatic and create no new stereocentre.
- Strain reference (`free_reference`): a free embedding of the stereo-unspecified molecule, so its lowest-energy conformer can be a different diastereomer than the constrained pose. Test with 100 conformers per variant (`eref_stereo_audit.json`): C5-PEG8 reference 96.6 (unspecified) vs 104.0 ((S)-glutarimide, crystal warhead) vs 101.0 ((R)); F7-PEG11 113.3 vs 107.0 vs 115.8. So the matched reference differs by +7.4 and -6.3 kcal/mol from the one used, comparable to the 5.8 kcal/mol between the two designs' strains (32.4 and 26.6), which would reverse their order. One seed, so also sampling noise.

**Classification.**
- Cyclohexane stereo omitted from SMILES and figure: a visualisation/reporting omission. Geometry, MW, cLogP unaffected.
- Glutarimide configuration (Boltz-derived), uncontrolled ring centres at C12/C13/C15, and strain-reference mismatch: genuine methodological limitations (not errors that change the reach counts, which depend on placement geometry, but they affect which molecule the conformers represent and the strain ranking).

**Correction.** Methods now state the above in four sentences; the lead SMILES in the text is given with crystal cyclohexane stereo and "glutarimide unspecified"; Fig. 1 and Fig. 5 are redrawn with wedges and an attachment label; Limitation (vii) added. The reported strain values (32.4 and 26.6) were **not** recomputed. I did not change the lead or fallback designation, which rests on reach counts, but the text now says the strain order is unreliable.

### Issue 2. Negative control

**What the manuscript said.** Methods (Controls): "A negative control rebuilt dBET6 with a three-carbon linker." Results: nothing. (I removed the one Results sentence about it during page trimming earlier today; that was a mistake of mine, now corrected rather than restored in its old form.)

**Evidence.** `controls.json` and notebook cell 130: ends of dBET6 fixed at crystal positions, three-carbon linker (7 free linker atoms), 600 conformers requested, 0 embedded, 0 clash-free, RDKit message "Could not triangle bounds smooth molecule". The embedder could not build any conformer, so the clash filter was never exercised.

**What it establishes.** Only that a linker too short to span the fixed ends cannot be built. It says nothing about whether the clash or membrane filters reject non-working geometries. The paper already said that strain does not discriminate and the clash-free fraction of real degraders spans 2.5 to 80%. Nothing in the repository tests discrimination.

**Affects.** Presentation and interpretation.

**Correction.** Results (3.1) now reports 0 of 600 and what it does and does not show; the abstract says the control produced no conformers; Limitation (iv) says the same. I did not add any new control (that would be new science).

### Issue 3. Statistical interpretation

**3a. Double counting (verified bug).** Table 3 pooled "over runs", but `degr_runs.json` re-ran, with the same seed (`crc32` of label, attachment, linker), designs already present in `scan_humF/G.json`. The overlapping placements have identical per-lysine distance profiles, so they are the same placements. Pooling concatenated them.

| Design | Reported before (human) | De-duplicated (human) | Wilson 95% before → after | Dimer-direction placements D before → after |
|---|---|---|---|---|
| C5-PEG14 | 11/78 | 9/50 | 8–24% → 10–31% | 2 → 1 |
| F7-PEG14 | 9/73 | 5/46 | 7–22% → 5–23% | 20 → 12 |
| F7-PEG17 | 5/66 | 3/42 | 3–17% → 2–19% | 10 → 8 |

Other rows and the lead (15/36, 27–58%) and fallback (12/46) are unchanged because each uses one file per chain. Human + dog long-linker shares are 10/72 (14%), 6/70 (9%) and 5/65 (8%), so the abstract's "8 to 14%" still holds. Median nearest distance for these three is 23.0, 22.9, 24.1 Å, so "22 to 24 Å" became "23 to 24 Å". The "11 to 78 placements per design" in the limitations became "12 to 50 human placements". Fig. 3 (reach) was redrawn from the de-duplicated counts. Every changed number is in `audit/TRACEABILITY.md`.

Also checked: requiring exposure (≥50 Å²) and cytosolic side (≥5 of 8 directions) changes no reach count (identical counts for all human and dog designs), so the existing statement that every counted lysine was exposed and cytosolic holds.

**3b. Independence.** Wilson intervals assume independent draws. Here placements within a run come from one sampler on one structure, chains F and G are two copies of one protein in one crystal, and dog and human are different species. The intervals therefore reflect binomial sampling of the placement set only, not structure, membrane or threshold uncertainty. They are also affected by the same lysines (K133, K161, K227) recurring. **Correction:** the Methods, Table 3 caption, Fig. 3 caption and Limitation (vi) say this; the intervals are kept, labelled descriptive. I did not replace them with a different method (no principled alternative is available without new analysis; see Section 4).

**Reach fraction ≠ probability.** Stated in the abstract, Methods and Table 3 caption: the fraction is the share of geometrically valid placements with a lysine within 15 Å of the E2 reference atom, not a probability of ubiquitination or degradation.

### Issue 4. Biological interpretation of the membrane model

**Findings.** The text called the original exit "blocked by the membrane" and "incompatible", and a subsection title said "blocked by the membrane". The model is a single plane at the 25th percentile of anchor Cα projections along an estimated normal. It has no thickness or curvature, does not distinguish the lipid-droplet phospholipid monolayer from an ER bilayer, and results change strongly with the direction (under most of the eight estimates nothing survives).

**Correction.** Membrane paragraph rewritten: monolayer vs bilayer difference, planar approximation as an exclusion region, orientation estimated not measured. "Blocked/incompatible" replaced by "excluded by the estimated membrane plane" with the statement that this is a geometric exclusion in a planar model, not shown to be impossible in a real membrane. Limitation (i) kept (largest uncertainty). I made no new membrane model.

### Issue 5. Reproducibility

**Findings.**
- The statement "Random seeds were not fixed for the screen" (Methods) and "sampler runs are not seeded" (Data availability, README) was only partly true. Seeding by stage:
  - Human-frame scans, human design runs, lysine-reach runs: `np.random.default_rng(zlib.crc32(...))`, deterministic.
  - Exit scans: fixed integers set in the notebook (e.g. 2026, 99, 777).
  - 30-design dog screen (`design_screen.json`): seed from `abs(hash((att, lk)))`, which changes between Python sessions (string hashing is randomised), so it is the one stage that cannot be regenerated exactly.
  - RDKit embedding: seeds 5, 7, 11.
- The CRBN frame comes from a Boltz pomalidomide-PEG2 model that was only in your uploads; it was in neither the repo nor the README. Now added as `inputs/boltz_peg2_model_0.cif`. The Boltz input that produced it is not preserved (the yaml in the project folder is a different HSD17B13–CRBN test).
- Versions: Python 3.13.18, RDKit 2026.09.3, NumPy 2.5.3, SciPy 1.18.1, Biopython 1.88 (`environment.lock.json` previously lacked NumPy and SciPy).
- Traceability: tables 1 and 3 and the lead and fallback numbers trace to result JSONs or notebook cells (`TRACEABILITY.md`). Table 1 values were checked against notebook cells 121, 123, 130, 138, 163. The 30-design screen statements in 3.4 (24 of 30, C15 none, F7 7 to 12, C5 7 to 11, C13 2 to 5, C12 53 to 93%, cLogP ranges, no chain-A-only placements) were re-checked against `design_screen.json`; the exit-scan counts ("22 of 24" etc.) were **not** re-derived in this pass.
- I did **not** run the pipeline end to end from the repository.

**Exact vs qualitative reproducibility.** Placement and conformer counts for the seeded stages should be reproducible in principle but I have not confirmed this; multithreaded embedding may break bitwise equality. The dog screen is qualitatively reproducible at best. The saved JSON files are the record.

**Correction.** Data and Code Availability rewritten (versions, seed statement per stage, not re-run); README rewritten the same way; the Methods sentence on seeds removed in favour of that statement.

### Issue 6. Figure 5 and nomenclature

**Findings.**
- "PEG8, PEG11, PEG14, PEG17" are linker strings (`CCOCCOCC` etc.) with n chain atoms between the attachment ether oxygen and the pomalidomide amine nitrogen (n = 5, 8, 11, 14, 17); the tether is n+1 bonds measured from that oxygen (6, 9, 12, 15, 18). PEG8 is O–CH2CH2–O–CH2CH2–O–CH2CH2–NH: three ethylene-glycol units (2, 3, 4, 5, 6 for the five names), not 8. The text previously used both "PEG8" and "9 bonds" without a definition.
- Fig. 5 had no stereo, no attachment label, and its MW and cLogP came from the flat SMILES. Recomputing from the drawn structures reproduces the paper's values: C5-PEG8 C40H44F2N4O11, MW 794.8, cLogP 3.33; F7-PEG11 C42H49FN4O12, 820.9, 3.20; C12-PEG11 and C13-PEG11 C42H48F2N4O12, 838.9, 2.96.

**Correction.** Definition added in Methods (Explicit linker test); Fig. 5 redrawn (crystal cyclohexane wedges, labelled attachment ether O, fragment colours, glutarimide and new ring centres noted as undrawn; RDKit CIP labels printed and checked: the drawn YXW cyclohexane is r,r with InChIKey …-HNSKJHPRSA-N, matching the PDB). Fig. 1 redrawn with stereo.

## 3. Changelog (manuscript: `iccabs_protac_hsd17b13_10pg.tex`; previous version kept as `iccabs_before_audit.tex`)

Abstract
- Negative-control sentence rewritten (it produced no conformers; rejection of non-working geometries is untested).
- "blocked by the membrane" → "excluded by the estimated membrane plane".
- Added: reach shares are not degradation probabilities.

Methods
- Structures: Boltz input/model are in the repository.
- Membrane model: rewritten (monolayer vs bilayer, planar exclusion region, estimated orientation, exclusion ≠ impossibility).
- Exit scan: shortened.
- Explicit linker test: PEG nomenclature defined; stereochemistry paragraph added; seeds sentence removed.
- Lysine reach: de-duplication of repeated runs; independence caveat for Wilson ranges; reach ≠ probability; exposure/cytosolic check reworded to what was done (checked, no count changed).
- Controls: negative control described with fixed ends and 600 requested conformers.

Results
- 3.1: negative control result (0 of 600) and what it shows. 3.2: title and wording ("excluded", "in this model").
- 3.3, 3.4, 3.5: shortened; Table 2 (five best dog candidates) and Fig. 4 (30-design clash-free heat map) removed for the 10-page limit, replaced by one sentence; both are still in the repository (`design_screen.json`; `figures/fig_candidates.pdf`).
- 3.6: Table 3 rows for C5-PEG14, F7-PEG14, F7-PEG17 corrected; median 22–24 → 23–24 Å; caption states de-duplication and non-independence; Fig. 3 redrawn; lead SMILES given with crystal cyclohexane stereo; K153 sentence shortened.

Discussion
- "incompatible" → "excluded … a geometric exclusion in a planar model"; "blocked" → "no valid linker conformer"; limitations (iv) and (vi) revised; (vii) stereochemistry added; limitation label for cross-references.

Back matter
- Data and Code Availability rewritten.

Figure numbering: the 30-design heat map (old Fig. 4) was removed, so the design gallery you called Figure 5 is now **Fig. 4** in the paper and the report's "Fig. 5" above refers to it.

Figures: Fig. 1 (stereo, larger), Fig. 3 (de-duplicated counts), Fig. 5 (stereo, labels, recomputed MW/cLogP). Page count: 10 pages in my build; an artificial +14-line stress test also stays at 10. Your Overleaf build ran ~12 lines longer last time, so this should still fit, but check the page count there.

Repository (pushed to `potenty/hsd17b13-protac-screen`): `audit/`, `inputs/boltz_peg2_model_0.cif`, updated README (seeds, stereo, nomenclature, versions), updated figures, `environment.lock.json`.

## 4. Unresolved limitations and items needing further science (not done, by your constraint)

1. **Glutarimide configuration** comes from an unverified Boltz frame. Check against a CRBN–pomalidomide/thalidomide crystal structure (and consider both enantiomers; the glutarimide epimerises).
2. **Strain ranking** between candidates is within the stereo-reference ambiguity (4 to 7 kcal/mol, one seed, 100 conformers). A properly matched, repeated reference would be needed before using strain at all.
3. **C12/C13/C15 ring stereocentres and exit-vector choice** were not enumerated; their results hold for whichever epimer the embedder produced.
4. **No negative control** that tests discrimination (e.g. a documented non-degrading PROTAC geometry that reaches a placement); this is new work.
5. **Statistical independence**: Wilson intervals are optimistic. A cluster- or structure-level resampling would need a defined unit of replication (structure copies, run, placement) and more structures.
6. **Membrane model**: planar, no thickness, one estimated normal; needs lipid-droplet monolayer or bilayer simulations and orientation measurement.
7. **Reproducibility**: no end-to-end rerun from the repository; the dog 30-design screen is not exactly regenerable; the Boltz input yaml is missing; exit-scan counts were not re-derived in this audit.
8. **Calibration** of the 15 Å reach threshold rests on two crystal structures of one target.
