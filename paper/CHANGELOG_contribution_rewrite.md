# Contribution-focused rewrite (v4)
Fallback preserved: iccabs_v3_before_contribution_rewrite.tex / ICCABS_v3_fallback.pdf (and audited_v1).

Strongest defensible finding: in the planar-membrane model, the membrane, not CRL4 sterics, excludes the original compound 2 (tolyl-methyl) exit.

New independent verification (validation/copy_replicates.py, 60,000 trials, per-direction planes, other seeds): exit scan repeated on the other seven 8G9V chains and both 8G93 chains plus 8G89.
- Compound 2, 8 copies: 165/188 tests with no survivor; 9 of 12,734 clash-free placements survive the dimer direction; median any-direction survival 0.5% (range 0-3.7%).
- Original exit C7: zero survivors in primary + 5 copies where tested (2,479 further clash-free placements).
- Compound 1, 3 copies: 12-22% any direction. Complete separation 8 vs 3 copies (exact p=0.006, descriptive: chains share one crystal).
- Depth: compound 2 exit atoms median 4.4 A below plane vs 12.4 A (compound 1); Spearman rho -0.59 (22 atoms); depth not sufficient.
Caveats stated in paper: chains G, B, F show 2-3.7% any-direction survivors; other compound 2 atoms show occasional tilt-only survivors; copies share one crystal; C7 not among candidates in chains D, E.

Manuscript: abstract, results 3.2 (replication + geometric explanation), discussion (four evidence tiers), new Conclusion with falsifiable prediction. Text trimmed elsewhere to stay at 10 pages; limitations kept.
