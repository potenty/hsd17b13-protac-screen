# v5: visualization pass (v4 kept as fallback)
- Fig. 1 now has panel (c): compact pipeline overview (fig_workflow2.pdf; make_fig_workflow2.py), stacked under the warhead panels.
- Fig. 2 gains panel (e): replication across crystal copies (8 compound 2 chains, 8G89, 8G93 A/B; any-direction and dimer-direction survival, tests without a survivor). Data: validation/copy_replicate_summary.json; script validation/make_fig_exit_scan2.py. Panels c-e re-laid out in one row.
- Prose trimmed (Methods duplicates of the pipeline, 3.1, 3.3, 3.5, Data availability) to stay at 10 pages; all limitations and qualifications kept.
- Corrections: exact Mann-Whitney for 8 vs 3 copies with complete separation is two-sided p=0.012 (v4 text gave 0.006, which is one-sided); removed unused PDB 8G84 from the data list; stray space after "ligand"; Data-availability URL no longer overfull.
- Decoy-distribution panel NOT added: ~10 lines of margin remain, and a panel would use ~7. Data: validation/decoy_dBET6.json.
- Local build: 10 pages including references, ~10 lines spare (filler test passes up to ~6 extra sentences).
