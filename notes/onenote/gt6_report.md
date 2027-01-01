# gt6 report (S10, S11, S12): notes/onenote/gt6.tex
32 qa blocks (S10: 8 -> ch36; S11: 15 -> 7 in ch35, 8 in ch36; S12: 9 -> ch36). Figures: ch36_gt_corr, ch35_gt_comp, ch36_gt_wscross, ch36_gt_klein (scripts/fig_gt6_*.py). Labels ch36:gt-10-k, ch35/ch36:gt-11-k, ch36:gt-12-k.
Overlap handled (also gt11 GT23#7-8 Kleinberg/greedy; gt7 GT14#12 DC-SBM, pointed to in words): GT1#14 and GT7#4 (friendship paradox), GT9#12 (rich club), GT28#16-19 and GT28#22 (thresholds, giant, Molloy-Reed, generating functions, Watts-Strogatz) were already staged by gt1/gt3/gt4/gt5; my blocks add different angles and link in words.

## S10 Degree correlations, assortativity, mixing
1 ch36:gt-10-1 | 2 ch36:gt-10-2 | 3 ch36:gt-10-2 | 4 ch36:gt-10-2 | 5 ch36:gt-10-3 | 6 ch36:gt-10-1 | 7 ch36:gt-10-1 | 8 ch36:gt-10-3 | 9 ch36:gt-10-3 | 10 ch36:gt-10-4
11 ch36:gt-10-5 | 12 ch36:gt-10-6 | 13 DUP ch36:gt-9-12 (gt5.tex, rich club) | 14 ch36:gt-10-7 | 15 ch36:gt-10-8 (new angle: node-average proof, majority counterexample, generalised paradox, immunisation; base derivation DUP ch35:gt-1-14, ch36:gt-7-4)
(existing context: ch36:assort covers r definition and rewiring)

## S11 Random graph theory
1 ch35:gt-11-1 | 2 ch35:gt-11-1 | 3 DUP ch35:erdeg (+ ch35:gt-11-2 for G(n,p) vs G(n,m)) | 4 ch35:gt-11-2 | 5 DUP ch35:erdeg, ch36:gt-7-7 (+ ch35:gt-11-3 independence/covariance/max degree) | 6 ch35:gt-11-3
7 DUP ch35:giant, ch35:gt-28-17 (+ ch35:gt-11-4) | 8 DUP ch35:connect, ch35:gt-28-16 | 9 ch35:gt-11-4 (critical exponents, window) | 10 ch35:gt-11-4 (component sizes) + DUP ch35:connect (isolated nodes)
11 ch35:gt-11-5 | 12 DUP ch36:config + ch36:gt-11-8 | 13 ch36:gt-11-9 | 14 ch36:gt-11-8 | 15 ch35:gt-11-6
16 DUP ch36:gt-28-22 | 17 DUP ch36:gt-28-22 | 18 ch36:gt-11-10 (+ DUP part in ch36:gt-28-18) | 19 DUP ch36:gt-28-22
20 ch36:gt-11-11 (exploration-walk proof; DUP for branching proof: ch36:gt-28-18, ch36:percolation) | 21 ch35:gt-11-7 (spectral density: DUP gt3/gt8 Kesten-McKay)
22 ch36:gt-11-12 | 23 ch36:gt-11-13 (detectability DUP ch35:sbm, ch36:sbm) | 24 ch36:gt-11-14 | 25 ch36:gt-11-15

## S12 Small-world networks
1 ch36:gt-12-1 | 2 ch36:gt-12-1 | 3 ch36:gt-12-2 (+ DUP ch36:smallworld, ch36:gt-28-19) | 4 ch36:gt-12-2 | 5 ch36:gt-12-2, ch36:gt-12-3 | 6 ch36:gt-12-3 (C(p), L(p): DUP ch36:smallworld, ch36:gt-28-19) | 7 ch36:gt-12-3
8 ch36:gt-12-4 | 9 ch36:gt-12-5 | 10 DUP ch36:gt-23-8 (gt11.tex, Kleinberg model) + ch36:gt-12-6 (finite-size test of the exponents) + ch36:gt-12-7 | 11 DUP ch36:gt-23-8 + ch36:gt-12-6 | 12 DUP ch36:gt-23-7, ch36:gt-23-8 + ch36:gt-12-7 (WS ring greedy, stretch, why social networks are navigable) | 13 ch36:gt-12-8 | 14 ch36:gt-12-9

## Caveats
- GT12#1 (Milgram 64/296, Backstrom 4.74, Dodds-Muhamad-Watts attrition) and GT12#8 (original Watts-Strogatz Table 1 values) are quoted from memory of the papers, flagged as such in the text; everything else numerical was computed (networkx 3.7, numpy).
- networkx.random_regular_graph gave 1.65 triangles for d=3 (uniform value 4/3; exact rejection sampler 1.341+-0.018): reported as an observation, cause not investigated (GT11#6, #7, #8).
- Kleinberg simulation (L<=512) cannot separate r=1 from r=2; stated in GT12#6. The Newman-Moore-Watts closed form for L(p) was tried and did not match my simulation, so it is not quoted.
- GT10#7 assortative rewiring (m=2 BA, N=4000) disconnects a few nodes (largest comp 0.966N); stated.
