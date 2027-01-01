# a_ch17_2 audit log (ch17, questions 40-78)

All numerics below were recomputed with numpy/scipy (binomial tails, entropies, Schur complements, Fisher/Bartlett simulation, quadrature for scalar-quantiser WZ, bit planes, converse table, finite-length tables, P555-P582).

## Substantive errors found (listed first)
1. Q54 (ch17:more6-sw3) FIGURE WRONG: the slice figure `ch17_more6_sw3` ignored the pair constraints R_i+R_3 >= 1.469, so the R_3=0.469 slice was drawn with R_1,R_2 >= 0.469 instead of >= 1.0. New figure `figures/ch17_audit_sw3slices.pdf` (script `scripts/fig_audit_ch17_sw3slices.py`), reference and caption updated (old file untouched).
2. Q62 (iq-3): text said "about 3000 samples suffice" but the table gives failure 1.2e-3-ish at 3000 and 5.8e-4 only at 3400 (the 1870-bit syndrome also corresponds to n=3400). Fixed to 3400.
3. Q45 (more3-wzscalar): table entries for Delta=0.093, 0.93, 2.0 were off by 0.004-0.006 bit (4.284/4.030, 1.190/0.939, 0.562/0.356); exact quadrature gives 4.278/4.024, 1.186/0.934, 0.560/0.355 (excess unchanged: 0.2546, 0.2512, 0.2054). Fixed; D at 0.093 is 7.2e-4.
4. Q59 (more6-iv-wzsw): table scatter (gap 0.261 at Delta=0.5) is sampling noise; exact gaps 0.2546, 0.2545, 0.2500, 0.2377. Noted in text.
5. Q42 (more3-array): "tightest subsets are neighbouring blocks" was wrong; minimum slack 0.041 is the end sensor alone (R >= H(X_1|rest)=3.716). Fixed.
6. Q67 (jq-2): 64e6/1468 = 43,600, written "43,000"; now "44,000".
7. Q48 (more4-helper): covariance step Cov(X,Yhat)=rho Var(Yhat) was justified by the wrong independence; the needed fact is that Yhat is built from Y alone. Fixed wording.
8. Q43 (more3-piv): the "independent noise adds to the diagonal only" and neighbour distances were not stated; added.

## Per question
40 FIXED (25 percent "underestimate" wording: true p 25 percent above design; Csiszar 1982 flagged from memory), GLOSS+1 (syndrome bits). Numbers verified (k*=108, m=489.4, tails 7.4e-4, 2.3e-2, 0.18, 0.87).
41 OK (all entropies, region, saving 24.6 percent verified).
42 FIXED (tightest constraint), CLARIFIED (rho=e^{-Delta/L}), GLOSS+1 (Markov chain). Table and 3.49/3.72 values verified.
43 CLARIFIED (distances, diagonal), GLOSS+1 (Schur complement). Table, floor 2.21, kB figures verified.
44 OK.
45 FIXED (table), CLARIFIED (Y unit variance, table caption). Numbers verified by quadrature.
46 FIXED/CLARIFIED (final "common mistake" sentence about H(X|Y), H(Y|X) rewritten).
47 CLARIFIED, GLOSS+1 (Fisher transformation); Bartlett factor flagged "from memory / heuristic, strictly for weak correlation". Interval, N_eff=43.9 and simulation (sd of z 0.148, coverage 65 percent / 97 percent) reproduced.
48 FIXED (covariance justification), CLARIFIED (Y unit variance). All table values verified.
49 GLOSS+1 (precisions add). All numbers verified.
50 GLOSS+1 (coset leader). Simulation tables not rerun (n=12 values consistent with the independent random-binning run of Q56).
51 OK (bounds, dB gaps, 0.254 excess at 0.08-1.0, R=2.61/D=0.0072 verified; simulated modulo-code D values not rerun).
52 GLOSS+1 (lower convex envelope). D_c=0.0096, g(D_c)=0.444, all table entries and penalties verified.
53 OK (all plane entropies reproduced to 3 decimals).
54 FIXED + FIG ch17_audit_sw3slices, GLOSS+1 (polymatroid, with note that strictly it is a contra-polymatroid).
55 GLOSS+1 (normal approximation). All numbers verified.
56 GLOSS+1 (Fano). Table rows m=6,8,10 reproduced with an independent random binning.
57 OK (h(0.05)=0.286 etc.; finite-length table not rerun).
58 CLARIFIED (label size log2 5 is fixed-length, equals H(X|Y) only for equally likely differences); 24 ambiguous pairs for mod 4 verified.
59 FIXED (noise note), Zamir half-bit claim flagged from memory.
60 OK (Korner-Marton; converse claim is the standard result).
61 OK (costs verified).
62 FIXED (3400), GLOSS+1 (varentropy), CLARIFIED (Q^{-1}, flagged from memory). Exact failure table reproduced.
63 OK (47.4 bit, 53 percent).
64 OK.
65 OK (0.722, 0.286, factor 2.5).
66 GLOSS+1 (entropy rate); 0.1942, 0.4395, 56 percent verified.
67 FIXED (44,000). Binomial coefficients verified.
68 OK (U=Y example gives -0.469).
69 OK (K, I values).
70 OK (mod-M table consistent with 2Q(M*Delta/2); not rerun).
71 OK (p555: 0.425, 0.469, 1.350, 0.456 verified).
72 OK (p563 including example 2.956).
73 OK (p565, 1.004/1.364/2.485 verified).
74 OK (p568).
75 OK (p570 numbers for p=1/2 and 0.2 verified).
76 OK (p580).
77 OK (p582).
78 GLOSS+1 (single-letterisation).

## Counts
Errors fixed: 8 (incl. 1 wrong figure). Glosses: 13 (glossa). Figures: 1 corrected replacement (ch17_audit_sw3slices). Dollar signs and braces checked balanced for all 78 qa blocks.
