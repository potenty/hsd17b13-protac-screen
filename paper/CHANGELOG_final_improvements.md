# Final computational and methodological improvements (Dec 17, 2026)

Fallback of the previous audited version: snapshots/audited_v1/ and paper/iccabs_audited_v1_backup.tex.

## What changed in the evidence
1. Validation: dBET6 decoy test (100k random pomalidomide-body placements, 2,098 rigid survivors, 888 pass body clash; 30 decoys explicit-linker tested). 23/30 decoys pass; mean clash-free fraction 37% vs crystal 83%; best strain decoys 37.6-48.6 (median 41.5) vs crystal 36.3. Conclusion: recovery of known geometry, discrimination limited.
2. Statistics: per-structure (chain F, chain G, dog) reach for every design; lead 3/10, 5/15, 7/11; fallback 4/18, 5/14, 3/14; cluster-based effective n.
3. Membrane sensitivity: two seeds, plane shifts -10..+15 A, plane percentiles, tilts 10-90 deg x 12 azimuths. Compound 2 exclusion 23/24 (both seeds), <1% survive up to +15 A or 40 deg. Compound 1 is direction conditional (dimer survivors 6/53/249 at -10/0/+15 A).
4. Joint reach AND dimer-direction compatibility: lead C5-PEG8 1/36, fallback F7-PEG11 4/46 -> lead/fallback reframed (highest reach vs more membrane-robust).
5. Reproducibility: exit scan reran 44/44 rows exactly; six lead/fallback reruns exact. BUG FOUND AND FIXED: tilted membrane planes in the exit scan, explicit-linker pose lists and the original 30-design dog screen used the dimer plane position (offset up to 25 A). Corrected counts used throughout (compound 2: 22 -> 23 of 24). Clash-free, dimer and reach counts unchanged.
6. Strain: matched-stereo reference energies vary 5.7-14.1 kcal/mol across seeds -> strain differences not interpretable.

## Manuscript
Abstract, Methods, Results, Discussion/limits, tables, figures, Data availability revised. Figures redrawn at final size (fig_exit_scan 4-panel, fig_gallery2 two designs). fig_reach and the controls table were removed for space (data now in text/Table 2). 10 pages (with ~10 lines spare locally).

## Unresolved weaknesses
- Decoy test: one degrader, 30 decoys, no known negatives.
- 30-design dog screen is one realisation (Python hash seeding); replicate not completed (only 2 designs of process A finished). Tilt-direction flags in that screen used the old plane.
- C5-PEG14 matched-stereo strain not finished; strain not converged.
- Heat map of 30 designs not restored (data from old plane convention).
- Membrane is a single plane; dog-based compound 1; one E3.
