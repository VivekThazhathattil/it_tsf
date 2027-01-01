# Audit log a_ch33_2: ch33 qa blocks 51-100 (ml-1-18 .. ml-23-17)
Numerics rechecked with numpy/scipy (coverage, float32 sums, finite differences, quadrature, Hilbert/Vandermonde conditioning, GOE positive-definite probabilities, Wilson/Clopper-Pearson, permutation test, Beta quantiles, effective branching factors, Ishigami indices, Metropolis acceptance, IDS counts, Shapley example).

## Substantive errors fixed
- 60 (ml-1-27): P(all eigenvalues positive) for random symmetric Hessian at n=5 was 0.0014; re-simulation gives 1.4e-4 (n=3: 0.025, n=4: 0.0025). Fixed, ensemble stated.
- 58 (ml-1-25): kappa(H^T H) for n=10 quoted as 5.6e17 (a floating-point artefact); exact kappa^2 = 2.6e26. Fixed with explanation.
- 69 (ml-2-8): "8-puzzle needs tens of thousands of expansions even with a good heuristic" contradicted ml-3-5 (about 4e2 at depth 20); corrected.
- 55 (ml-1-22): one-pass variance "returned 0.0"; data dependent, can be negative; noted.
- 70 (ml-2-9): wrong cross-reference (convexity question cited for distribution shift) changed to leakage question.
- 82 (ml-3-12): 1e12 nodes at 1e6/s: use 1.1e12 and about 13 days (was 11.6 days).
- 90 (ml-23-7): SD 0.195 holds for unit marginal variance; stated.

## Per question
51 FIXED(clarity: none) GLOSS+2 (Fisher information, Bernstein-von Mises). Numbers OK.
52 CLARIFIED (exact binomial coverage 87.6/95.7 added) GLOSS+1 (highest-density).
53 GLOSS+1 (breakdown point). Numbers OK.
54 GLOSS+2 (noncentrality, familywise error rate). Power/sample sizes verified formulas OK.
55 FIXED (variance claim), GLOSS+1 (Welford).
56 GLOSS+1 (automatic differentiation). Errors verified OK.
57 GLOSS+1 (quasi-Monte Carlo). Errors verified OK.
58 FIXED (kappa^2 n=10), GLOSS+1 (backward-stable).
59 CLARIFIED (grammar "the libraries are optimised"). Rest OK.
60 FIXED (GOE probabilities, hinge-loss Hessian claim), GLOSS+1 (saddle point).
61 CLARIFIED (dual derivation), GLOSS+1 (constraint qualification). Example verified.
62 OK (history quoted from memory, already flagged).
63 OK.
64 GLOSS+1 (frame problem).
65 OK.
66 OK (simulation not rerun).
67 GLOSS+1 (belief states), POMDP defined.
68 OK (181440, 31, level counts 1,2,4,8,16,20,39,62, 24047 consistent with known values).
69 FIXED (8-puzzle expansions).
70 FIXED (cross-reference).
71 OK (IDS counts verified).
72 OK.
73 OK.
74 OK.
75 GLOSS+1 (pattern databases). b* table verified.
76 OK.
77 GLOSS+1 (detailed balance). Acceptance probabilities and global minimum -1.473 at -0.516 verified.
78 OK.
79 OK (AC-3 trace verified by hand).
80 CLARIFIED (sqrt(b) wording), GLOSS+1 (transposition table). 431 and 3175 verified.
81 CLARIFIED (bandit defined), GLOSS+1 (regret).
82 FIXED (time), GLOSS+1 (EXPTIME-complete).
83 OK.
84 (ml-23-1) CLARIFIED (z_M extreme-value values added, verified).
85 (ml-23-2) OK (fold statistics checked).
86 (ml-23-3) OK.
87 (ml-23-4) OK.
88 (ml-23-5) OK (identity and table verified).
89 (ml-23-6) OK (McNemar SE 0.032 verified).
90 (ml-23-7) CLARIFIED (AR(1) normalisation); Wilson, Clopper-Pearson, 0.884 verified.
91 (ml-23-8) OK (exact test 2/252, Welch 0.0071 verified).
92 (ml-23-9) OK.
93 (ml-23-10) GLOSS+1 (exchangeable). Beta(91,10) sd 0.0296, 5% quantile 0.848 verified.
94 (ml-23-11) OK.
95 (ml-23-12) OK.
96 (ml-23-13) OK (Shapley enumeration verified).
97 (ml-23-14) OK (gradient (0.529,0.304) verified).
98 (ml-23-15) CLARIFIED (units of counterfactual change). Closed form verified.
99 (ml-23-16) OK (Ishigami indices verified).
100 (ml-23-17) CLARIFIED (ID, penultimate defined), GLOSS+1 (Mahalanobis distance).

Totals: substantive errors fixed 6 (plus 1 clarified normalisation); glosses 21; figures 0; \glossa providecommand already present (line 13).
Doubtful, left for user: ml-2-5 (agent simulation) and ml-3-9 forward-checking node counts were not rerun; ml-3-12 complexity classes quoted from literature.
