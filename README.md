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
placements. See the paper for the weaknesses (small n, dependence on the estimated membrane direction,
untested effect of the C5 ether on binding).

SMILES:
- C5-PEG8: `O=C1CCC(N2C(=O)c3cccc(NCCOCCOCCOc4cccc(OCC5CCC(O)(CNC(=O)c6ccc(O)c(F)c6)CC5)c4F)c3C2=O)C(=O)N1`
- F7-PEG11: `O=C1CCC(N2C(=O)c3cccc(NCCOCCOCCOCCOc4ccccc4OCC4CCC(O)(CNC(=O)c5ccc(O)c(F)c5)CC4)c3C2=O)C(=O)N1`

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

## Known limitations of this code release

- **Not yet seeded.** The rigid-placement sampler is not seeded, so a re-run gives slightly different
  counts than those in the paper. The saved JSON files in `results/` are the numbers the paper reports.
- **Rough packaging.** Scripts were written for an interactive session and have no tests or command-line
  interface. Cleaning this up is planned before camera-ready.
- **Method limits.** The sampler is rigid (no protein flexibility), the membrane direction is an estimate,
  and controls cover three crystal degraders, so low placement fractions are not evidence of infeasibility.

## Software versions

Python 3, NumPy, SciPy, Biopython (Shrake-Rupley SASA), RDKit (ETKDGv3, MMFF94).
