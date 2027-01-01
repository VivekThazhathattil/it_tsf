# Audit log a_ch15_1 (ch15, questions 1-44)
Added `\providecommand{\glossa}[2]{#1}` after the first keybox (ch15 had no \gloss line). No figures added or changed.
## Substantive errors (fixed)
- Q2, Q4: sign convention of dissipation. For upwind-biased schemes Im k~ < 0 (damping rate -c Im k~); Q4 said Im k~ > 0 and Q2 "rate c Im k~". Fixed (consistent with Q8 and Fig. modwave).
- Q3: tolerance table recomputed (solve 1 - sin(t)/t = tol exactly): theta 0.245/0.55/0.79, PPW 25.6/11.4/8.0 (was 0.25/0.56/0.80, 25/11/7.8); table had an empty extra column, removed.
- Q7: PPW table recomputed numerically: 2nd c. 25.6/11.4, 4th c. 8.4/5.5 (others confirmed: 5.7/4.2, 5.6/3.9, 4.0/3.1).
- Q12: the per-step loss numbers (QG factor, "erased after 1000 steps") describe only the literal re-reconstruct variant; in the Euler form there is no such loss, the drain comes from the relaxation term. Labelled as a caricature.
- Q22: plain Smagorinsky does not give nu_SGS ~ y at a wall; it gives a non-zero value (finite wall strain). Fixed; dynamic model "approximately y^3".
- Q34: f_c D/U0 = 2.8, 1.4, 0.55 (recomputed 0.6*0.46/(2 dx/D); text had 2.7, 0.54).
- Q44: caption value for n=1.2 is 0.34 (was 0.35). Q1: 2nd-order error at N=128 is 1.6e-3 (was 2e-3).
- Q32: the "check of the example" is circular (confirms arithmetic of B_u=0.589/S, not B_u=5.9 itself); reworded.
## Verified by recomputation (no change needed)
Q1 numbers; Q6 Pade derivation, error constants -h^4 f5/180 and -h^6 f7/2100 (sympy), boundary closure; Q8 upwind damping numbers; Q10, Q11, Q13 Gaussian-filter/ADM numbers; Q14 Pade filter values 0.9996/0.975/0.714 and T=0.5 positions 0.77/0.82/0.87/0.94, KH sigma_max; Q15 Tikhonov gains and deconvolution errors (script rerun: 421, 0.069, 0.023); Q16 time-step numbers; Q18 Mach-2 jumps; Q19 Sod states (consistent with standard values); Q20 Pao derivation; Q23 Lilly constant 0.173 and the example; Q24 cusp numbers; Q25 high-pass factors; Q27 Choi-Moin factors (1.9e5, 5e3, 100); Q28 halo fractions; Q29 cost ledger; Q30 k_max eta; Q31 skewness example (-2.67); Q32 Gaussian momentum integral and example; Q37, Q38, Q39 (table), Q40 (A-S correlation, Re_x, decay lengths), Q41, Q44.
## Flagged "from memory" in text
Q21 backscatter fraction (30-50%); Q22 dynamic-model cost 10-20%; Q32 B_u, S and self-similarity distances; Q33/Q37 convection velocity 0.6 U_c; Q42 development length 10-20 delta; Q43 spanwise box >= 3 delta. Not recomputed: Q19 Rusanov smearing "~20/~4 cells" and the Burgers-skewness numbers in Q31 (come from the chapter's own scripts).
## Per question
1 FIXED (1.6e-3, digits per doubling), CLARIFIED (f^(p+1)), GLOSS+1 (spectral accuracy)
2 FIXED (dissipation sign), GLOSS+2 (implicit LES, Nyquist limit)
3 FIXED (table)
4 FIXED (Im k~ sign)
5 CLARIFIED (DFT, Gibbs on interpolant), GLOSS+1 (Gibbs), blank lines
6 OK
7 FIXED (PPW table), GLOSS+1 (infinite stencil)
8 GLOSS+1 (modified-equation view), CLARIFIED
9 OK
10 OK
11 GLOSS+1 (van Cittert)
12 FIXED (caricature caveat)
13 CLARIFIED (two terms, two jobs)
14 CLARIFIED (hat notation), GLOSS+1 (ill-posed)
15 OK (numbers rerun)
16 GLOSS+2 (CFL, A-stability)
17 OK
18 CLARIFIED ([q] jump notation, entropy fix), GLOSS+1 (Lax-Wendroff theorem)
19 GLOSS+1 (Godunov's theorem), CLARIFIED
20 OK
21 GLOSS+1 (backscatter), FLAGGED memory
22 FIXED (wall behaviour), GLOSS+1 (Germano identity), FLAGGED memory
23 CLARIFIED (closing sentence)
24 GLOSS+1 (EDQNM)
25 CLARIFIED (meaning of the percentages)
26 CLARIFIED (wording)
27-31 OK
32 FIXED/CLARIFIED (circular check), FLAGGED memory
33 CLARIFIED, GLOSS+1 (Taylor's hypothesis)
34 FIXED (f_c values)
35 CLARIFIED (typos, caption formula)
36 OK
37 CLARIFIED (U_c meaning)
38,39 OK
40 GLOSS+1 (bypass transition)
41 OK
42, 43 FLAGGED memory
44 FIXED (caption 0.34), CLARIFIED (integral scale grows)
Totals: 17 glosses, 0 figures.
