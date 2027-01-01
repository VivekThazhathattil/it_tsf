# Audit log a_ch12_2: ch12_rans_closures.tex, questions 39-76 (order of \begin{qa})

## Substantive errors found (fixed)
- Q55 (rate-distortion of a turbulent field): the original script divided the distortion by 2 twice, so "energy lost" (table and left panel of the figure) was understated by a factor 2 and the active shells/dof/bits were far too small (e.g. 10 % loss: 26 shells, 1.6e5 bit; correct 56 shells, 1.3e6 bit). Recomputed by reverse water-filling with D = sum dof * min(sigma^2, theta)/2 (K = 0.2334, eta = 0.228 mm, 523 shells / 1.2e9 dof at k*eta = 1.5 verified). New table, Reading (i)-(iii) rewritten (cost factors 50, 7, 4; 0.9-2.1 bit/dof; 70x compression). New figure `figures/ch12_ratedist_fixed.pdf` (script `scripts/fig_audit_ch12_ratedist.py`); old `ch12_more3_ratedist.pdf` untouched, reference updated.
- Q45 (turbulent Prandtl number): the Intuition said a scalar is mixed LESS efficiently than momentum (Pr_t > 1) and in the next sentence that Pr_t < 1; contradictory. Rewritten: pressure fluctuations act on momentum but not on a passive scalar, so scalar mixes slightly more efficiently, Pr_t of order 1 and often below (flagged from memory).
- Q59 (rotating shear): growth window of the Rotta-IP model was misquoted ("-0.05 to 0.3" and "decay for <-0.1 or >0.4", which is inconsistent with 0.3 decaying). Re-integrated: growth for about -0.08 < Omega/S < 0.28, symmetric about 0.1 (lambda = 0.193, 0.245, 0.093 S at 0, 0.1, 0.25 confirmed).
- Q42 (wall function): table recomputed with Spalding's law: errors -62, -34, -21, -8.7, -1.8, -0.4 % (were -61, -33, -21, -8.8, -1.9, -0.4).
- Q40: limiter factor 9e-3/4.17e-4 = 21.6, written "22" (was 21).
- Q47: "G_n per unit shear" corrected to the products G_n (S tau)^2 (S tau = 5.6); signs of the secondary-flow vorticity equation checked and the "signs depend on convention" hedge replaced by the actual derivation rule.
- Q48: Green function sign (-1/(4 pi r)).
- Q66: histogram mutual information re-estimated 0.755 bit (was quoted 0.77), now "0.76".
- Q58: confusing sentence on the 0.57 bit difference rewritten (numbers were right).

## Verified numerically (no change needed)
Q39 Fubini coefficients/numbers; Q40 realizability numbers; Q41 sigma_eps, kappa, C_eps2; Q43 decay exponents; Q44 inlet values and decay (5% -> 2.1 %/0.8 %); Q45 similarity solution, half-width ratios 1.10/1.24; Q46 and Q47 LRR-IP homogeneous shear (b11 .193, b12 -.185, Sk/eps 5.65, P/eps 2.09), CR = 9 RDT contraction b = diag(-.33,.165,.165) by Monte-Carlo RDT; Q48 Lumley invariants and boundaries, Rotta decay; Q49 mesh numbers (34/13 cells); Q50 URANS numbers; Q51 nut max and near-wall values; Q52 SST ratios; Q53 jet inlet/spreading numbers; Q54 k-omega backward design; Q56 growth rates; Q57 lambda_1 = 0.0205 (FV eigenvalue); Q58 Bayes table (grid); Q60 Burgers a priori (re-run with another random seed: C_s .270, R^2 .965/.974, 81 % backscatter points, 0.5 % of int|Pi|); Q61 grid-convergence table reproduced to <= 0.02 % with an independent FV code, GCI/p arithmetic checked; Q62 table; Q63 algebra; Q64 table; Q65 Favre numbers; Q67 eigenvalues/invariants; Q68 SA constants; Q69, Q70, Q71, Q72, Q73 (exact/closed toy means and third moment), Q74-76.

## Per question
39 GLOSS+2 (triadic interaction, method of characteristics); forward reference to Burgers equation fixed
40 FIXED (22) ; GLOSS+1 (positive semi-definite)
41 CLARIFIED (kappa statement); GLOSS+1 (log layer)
42 FIXED (table); GLOSS+1 (wall function)
43 OK
44 GLOSS+1 (hydraulic diameter)
45 FIXED (Pr_t physics); GLOSS+1 (stream function)
46 GLOSS+1 (pressure-strain correlation); verified by integration
47 FIXED (G_n notation, signs, citation flagged from memory); GLOSS+1 (secondary flows of Prandtl's second kind)
48 FIXED (Green function sign); GLOSS+1 (rapid distortion theory)
49 CLARIFIED (Darcy friction factor, cyclone claim flagged); GLOSS+1 (wall-resolved mesh / y+)
50 GLOSS+1 (phase average); spectral gap clarified
51 GLOSS+1 (Taylor expansion near wall)
52 CLARIFIED (Bradshaw citation flagged from memory); GLOSS+1 (adverse pressure gradient)
53 GLOSS+1 (potential core)
54 CLARIFIED (Intuition sentence)
55 FIXED (factor-2 error, new table + figure ch12_ratedist_fixed); GLOSS+1 (rate-distortion theory)
56 CLARIFIED (growth rate vs blob width notation, examples flagged from memory); GLOSS+2 (Hadamard criterion, flame brush)
57 GLOSS+1 (modes / eigenvalue problem)
58 CLARIFIED (0.57 bit sentence); GLOSS+1 (relative entropy)
59 FIXED (growth window)
60 GLOSS+2 (backscatter, a priori tests)
61 CLARIFIED (observed orders from modulus); GLOSS+1 (Richardson extrapolation)
62 GLOSS+1 (wake component)
63 GLOSS+1 (Cayley-Hamilton; "10 / 3 tensors" flagged from memory)
64 GLOSS+1 (Taylor microscale)
65 OK
66 FIXED (0.76 bit); GLOSS+1 (mutual information)
67 OK
68 GLOSS+1 (working viscosity)
69 CLARIFIED (residual refers to kappa = 0.41 profiles); GLOSS+1 (constant-stress layer)
70 GLOSS+1 (slender-plume approximation)
71 OK
72 OK
73 GLOSS+1 (second-order closure)
74 CLARIFIED (structure of the eps equation, dimensional analysis "up to a constant")
75 CLARIFIED (typo "and and")
76 OK

Totals: 8 numerical/physical fixes (Q55 major), 19 glosses added in 22 questions ... (see per-question list; 25 `\glossa` in total), 1 new figure (replacement, new file name).
Doubtful items left: Q51 model peak 0.082 u_tau*delta (damped mixing-length profile, not re-run); Q55 conventions (Pope spectrum constants from memory); Q47 Pope 1975 and Q63 tensor counts flagged from memory; Q50 Re_crit = 47, St = 0.2 from memory; Q56 counter-gradient examples from memory.
