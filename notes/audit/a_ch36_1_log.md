# Audit log a_ch36_1 (chapters/ch36_complex_networks.tex, qa blocks 1-45)
## Substantive errors (listed first)
- Q16 (ch36:sbm): detectability threshold for mean degree 4 was given as a-b=2*sqrt(8)=5.66; correct value from (a-b)^2=2(a+b)=16 is a-b=4. Text, sentence on finite-size rounding and the figure line fixed. Figure regenerated with the same seed (numbers in text unchanged): scripts/fig_audit_ch36_sbm_detect.py -> figures/ch36_audit_sbm_detect.pdf (old figures/ch36_sbm_detect.pdf and scripts/fig36_c_comm.py left untouched; the same 5.66 error appears in ch35 line ~286-299, ch17/23/29/30/44 hits for "5.66" were not checked, outside my range).
- Q7 (ch36:config): "a double link is likely" for expected 0.71 links overstated; now Poisson estimate 0.16. Excess-degree notation q_{k-1} clarified.
- Q2: "mean number of links ... plus one" for <k^2>/<k> was wrong/muddled; now mean degree of the node at the end of a random link.
- Q41: descent step is exactly 2|h_i| (not "at least"); "5% stuck at 22/23" corrected to 4% (85/2000).
- Q29: gradient sign wording (minus the gradient is the force); lattice-distance sentence fixed.
- Q22: I-P is the random-walk Laplacian (similar to the normalised one), not the normalised Laplacian itself.
- Q24: stray phrase "not transitive-free" removed.
- Q5: removed claim of an "exact link" between L and lambda_2.
## Per question
1 GLOSS+1 (Dirichlet energy); numbers verified (eigenvalues, tr A^3). 
2 FIXED (friendship paradox sentence) GLOSS+1.
3 GLOSS+2 (log-likelihood, KS distance).
4 CLARIFIED (master equation rate per step) GLOSS+1; exact p_k, P(k>=K), simulation numbers checked.
5 FIXED (exact-link claim) GLOSS+1 (transitivity); C(0), L(0), p-counts checked.
6 OK (karate r=-0.476 verified).
7 FIXED GLOSS+1 (configuration ensemble); clustering 0.0076 verified.
8 OK (all table values, karate rankings, correlations 0.92/0.91 verified).
9 GLOSS+1 (Perron--Frobenius); eigenvector/Katz table verified.
10 GLOSS+1 (irreducible/aperiodic); iteration counts and example PageRank verified.
11 GLOSS+1 (singular vectors); sigma_1^2=6.505, hub/authority table, PageRank vector verified.
12 GLOSS+1 (NP-hard); Q=0.389, 0.364, karate 0.391 and Louvain 0.445 (sizes 5,6,11,12) verified.
13 OK (algebra of ring of cliques verified).
14 OK (gain formula derivation verified).
15 GLOSS+1 (Rayleigh quotient); lambda_2=1.187 and single mismatch node 8 verified.
16 FIXED (threshold 4, not 5.66) GLOSS+1 (bulk) FIG regenerated ch36_audit_sbm_detect.
17 OK (H(p)=4.704, factions 4.462, Louvain 4.334 verified; SBM q=4 limit 0.51 verified).
18 GLOSS+1 (giant component); f_c formulas verified.
19 GLOSS+1 (quasi-stationary state); not re-simulated (quoted lambda_1 values and SIS prevalences not recomputed).
20 CLARIFIED (S = fraction infected in large outbreak, probability S) GLOSS+1 (bond percolation).
21 GLOSS+1 (Lyapunov exponent); ring/star eigenvalue ratios checked; MSF Lambda(0)=0.072 (text 0.079), negative at alpha=0.5-4, positive at 5: consistent; window edges not recomputed.
22 FIXED (random-walk Laplacian); path/ring lambda_2 and times checked.
23 OK (window 1.02<z<5.76 verified; simulation numbers not recomputed).
24 FIXED (phrase) GLOSS+1 (multiple testing); thresholds 0.124, 0.260, Bartlett numbers verified.
25 GLOSS+1 (Poisson process with intensity dy/y); derivation checked.
26 OK (period-2 maxima 4.92/6.00 at c=3, permutation entropies 0.830/0.968/0.999 verified).
27 GLOSS+1 (circular shift); TE 0.0549, 0.181, 0.182, 0.262, 0.0167, conditional 0 verified.
28 OK (6786 pairs; sparsification numbers quoted from author's run, not recomputed).
29 FIXED (gradient sign wording, lattice distance) GLOSS+1 (L-BFGS).
30 CLARIFIED (explicit non-transitive example).
31 OK (spectrum split verified analytically).
32 CLARIFIED (C_k, rank) GLOSS+1 (Betti numbers).
33-37 OK (Gephi procedure; hedged by the author, not verifiable here).
38 GLOSS+1 (log-binned); Poisson peak and BA cap numbers sanity-checked.
39 OK (Jacobian, eigenvalues -13.85, 0.094+-10.19i, e^{Jt}_{13} values, C8 spectrum verified).
40 GLOSS+2 (mutual information, transfer entropy); simulation table quoted, not recomputed.
41 FIXED (see above) GLOSS+1 (Hopfield network).
42 OK. 43 OK (L=23/15, E=0.756, path 7/3, 4/15 verified). 44 OK. 45 OK (cross-reference to Chapter 23 left as is).
## Totals
Errors fixed: 9 (1 major figure/threshold). Rewritten/clarified sentences: ~6. Glosses: 26. Figures: 1 regenerated (no new).
Also added \providecommand{\glossa}[2]{#1} after the first \end{keybox}.
