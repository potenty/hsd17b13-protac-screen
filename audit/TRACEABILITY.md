# Traceability: every number in the reach table and lead statements

Source: `results/*.json` through `audit/stats_audit.py` (output `audit/stats_audit.json`). Placements found in more than one run (identical per-lysine distance profile, same label/attachment/linker) are counted once.

| Design | Human k/n (as first pooled) | Human k/n (de-duplicated) | Wilson 95% | Median nearest Lys (A) | Dimer-direction placements | Dog k/n | Result files |
|---|---|---|---|---|---|---|---|
| C5-PEG5 | 17/27 | 17/27 | 44-78% | 14.0 | 0 | -- | scan2_humF, scan2_humG |
| C5-PEG8 | 8/25 | 8/25 | 17-52% | 17.0 | 1 | 7/11 | scan2_humF, scan2_humG, scan_dog |
| C5-PEG14 | 11/78 | 9/50 | 10-31% | 20.5 | 1 | 1/22 | degr_runs, scan_humF, scan_humG, scan_dog |
| F7-PEG5 | 6/12 | 6/12 | 25-75% | 14.6 | 2 | -- | scan2_humF, scan2_humG |
| F7-PEG8 | 5/29 | 5/29 | 8-35% | 18.9 | 2 | 5/15 | scan2_humF, scan2_humG, scan_dog |
| F7-PEG11 | 9/32 | 9/32 | 16-45% | 20.8 | 4 | 3/14 | scan_humF, scan_humG, scan_dog |
| F7-PEG14 | 9/73 | 5/46 | 5-23% | 22.9 | 12 | 1/24 | degr_runs, scan_humF, scan_humG, scan_dog (dog in degr_runs) |
| F7-PEG17 | 5/66 | 3/42 | 2-19% | 23.1 | 8 | 2/23 | degr_runs, scan_humF, scan_humG |
| C12-PEG8 | 4/21 | 4/21 | 8-40% | 16.3 | 0 | -- | scan2_humF, scan2_humG |
| C12-PEG11 | 8/37 | 8/37 | 11-37% | 18.0 | 0 | -- | scan_humF, scan_humG |
| C13-PEG11 | 2/18 | 2/18 | 3-33% | 19.9 | 4 | -- | scan_humF, scan_humG |
| C15-PEG11 | 2/15 | 2/15 | 4-38% | 22.6 | 1 | -- | scan_humF, scan_humG |

Rows whose first-pooled and de-duplicated counts differ (C5-PEG14, F7-PEG14, F7-PEG17) were double-counted in the earlier draft because `degr_runs.json` re-ran, with the same seed, placements already in `scan_hum*.json`.

Lead C5-PEG8: 15/36, Wilson [27, 58]%. Fallback F7-PEG11: 12/46, Wilson [16, 40]%. Both unchanged by de-duplication (each draws from one file per chain).

Long-linker share (human + dog, de-duplicated): C5-PEG14 10/72 (14%), F7-PEG14 6/70 (9%), F7-PEG17 5/65 (8%): the paper's "8 to 14%".

Other tables: Table 1 (controls) from `results/controls.json`, `controls_vhl.json` and `project/results/notebook.ipynb` cells 121-138 (dBET6 481/600, dBET23 15/600 after the warhead was fixed, MZ1 33 and 24 of 600). The three-carbon negative control (notebook cell 130) embedded 0 conformers. Exit-scan counts from `exit_scan.json` / `exit_scan_full.json`; the 30-design screen from `design_screen.json`. MW, cLogP and formulae of the drawn designs: `audit/design_structures_recomputed.json`.
