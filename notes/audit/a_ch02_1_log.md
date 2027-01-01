# Audit log a_ch02_1 (ch02_dependent_sources_types.tex, questions 1-50)
All numbers recomputed with numpy/scipy/mpmath (scratchpad scripts); everything not listed as FIXED reproduced.

## Substantive errors found (fixed)
- Q35 (riffle shuffle table): D(P_12||U) was printed 0.001 bit, exact value is 0.0005 bit. Fixed.
- Q15 (universal code remark): claim "Krichevsky-Trofimov code is about one bit better" is wrong; computed gap two-part minus KT is 0.12 bit (n=100), 0.09 bit (n=1000). Rewritten ("about 0.1 bit").
- Q18 (random binning, remark c): said the encoder needs P; it only needs a rate R > H, the decoder needs P (typical set). Fixed.
- Q41: 4.81 -> 4.82 bits (4.815). Q42: D(Q||P)=0.81 -> 0.80 nat. Q47: Z=4.443 -> 4.444. Q49: Gaussian estimate e^-56.25 = 3.7e-25 (was 3e-25), ratio 2e10 (was 1e10). Q25: 0.058 -> 0.0585 (consistent with Q26/Q27).
- Q50 vs Q37: two different normalisations of squared Hellinger (max 1 vs max 2) were used without comment; note added in Q50.
- Q34 pitfall: "narrower start always sees H rise, broader always falls" softened to "typically / much narrower".
- Q39: J formula mixed ln with bits; units stated.
- Q21: n=101 for beta<=1e-6 verified for the non-randomised NP test (1.1e-6 at n=100); stated explicitly. P0 << P1 spelled out.

## Per question
1 OK (checked numbers 0.811/0.572/0.692/..., HMM rate 0.7666, settles after 5-6 symbols)
2 GLOSS+1 (Markov's inequality); proof steps 1-5 re-derived, OK
3 OK
4 GLOSS+2 (Borel-Cantelli, martingale convergence); numbers OK
5 GLOSS+2 (irreducible, Lyapunov exponent); weather chain Pi, entropies verified
6 OK
7 OK
8 OK
9 OK
10 OK
11 OK (lemma proof re-derived; n_a=0 edge case ignored as in source)
12 OK
13 CLARIFIED (stray reference to "the notes" removed), GLOSS+1 (I-projection); exact 3.9e-5 verified
14 GLOSS+1 (sufficient statistic)
15 FIXED (KT claim; forward reference to "notes' last bullet" replaced), GLOSS+1 (redundancy); Miller-Madow 0.0151 vs 0.0144 and const -0.31 verified
16 FIG audit_condred (figures/ch02_audit_condred.pdf, scripts/fig_audit_ch02_condred.py), GLOSS+1 (concave)
17 OK (tau*=0.146, D*=0.0151 verified)
18 FIXED (remark c), GLOSS+1 (union bound)
19 OK
20 OK
21 CLARIFIED (P0<<P1, n=101 statement), GLOSS+1 (Neyman-Pearson lemma); D values, alpha=0.085, beta=1.4e-3 verified
22 GLOSS+1 (supporting hyperplane)
23 OK (Bern asymmetry 0.737/0.531 verified)
24 CLARIFIED (stray "notes" sentence replaced by one-line reason)
25 FIXED (0.0585)
26 OK
27 OK
28 OK
29 OK (binning table 0.073/0.225/0.278/0.299, limit 0.2996 verified)
30 OK
31 CLARIFIED (last sentence was garbled)
32 OK
33 OK
34 CLARIFIED (soften pitfall; Lyapunov function and doubly stochastic), GLOSS+2
35 FIXED (table), GLOSS+1 (cutoff phenomenon); TV and D for k=1..12 recomputed exactly (Eulerian numbers)
36 OK
37 OK (JS=0.102, Hellinger 0.211 etc. verified)
38 OK
39 FIG audit_jeffreys (figures/ch02_audit_jeffreys.pdf, scripts/fig_audit_ch02_jeffreys.py), FIXED (units)
40 CLARIFIED (TV invariance reason, stray "notes' next question" reference)
41 FIXED (4.82), GLOSS+2 (OU process, differential entropy)
42 FIXED (0.80)
43 GLOSS+1 (Cramer-Rao); all numbers verified
44 GLOSS+1 (Kolmogorov-Sinai entropy); Lyapunov values 1.000/0.716/0.512 bit verified
45 CLARIFIED (|A|-1 exponent in statement), GLOSS+1 (Stirling)
46 OK (simulated; infinite-run fractions agree within sampling noise of 400 runs)
47 FIXED (Z), GLOSS+1 (Lagrange multiplier); exact tail by convolution verified
48 CLARIFIED (named Bretagnolle-Huber)
49 FIXED (Gaussian estimate), GLOSS+1 (Legendre transform)
50 CLARIFIED (Hellinger normalisation, overlap wording)

## Totals
glosses 22, figures 2, errors fixed 10 (numerical/factual), clarifications ~10.
## Left for the user
- Q4 cites "Cover-Thomas S16.8" and Barron/Breiman/Chung references from memory (Barron 1985 Ann. Probab. 13(4):1292-1303 is correct to my knowledge); not independently checked online.
- Q44 states Pesin/KS identity for the logistic map at r=3.9, 3.7 as a "textbook result"; numerics agree to 0.01 bit but periodic windows are not excluded.
- Figures not compiled into the PDF (no builds allowed); please check the two new figure environments render.
