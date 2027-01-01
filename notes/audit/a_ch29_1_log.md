# Audit log: ch29 (turbulence theory and cascade), qa blocks 1-41
Recomputed numerically (numpy/scipy, scratch scripts, not kept in repo): Pope-model closure and dissipation fractions, E22/E11 and E11/E at Re_lambda=120, scale-ratio table, SL and log-normal exponent table, GOY energy/helicity invariants and flux formula, Burgers Cole-Hopf dissipation (0.1005, 0.1048, eps0=0.1052), Onsager shock/smooth fluxes (0.73...0.81, 592), L/eta=300 model: flux, S2 compensated, hot-wire filter fractions. All quoted numbers reproduced except those listed below.
## Substantive errors found (fixed)
- Q8: "all models are tangent to K41 at p=3" is false (slopes differ there: beta-model (D-2)/3, log-normal 1/3-mu/6); they all pass through the K41 line (zeta_3=1). Fixed.
- Q29 (two vortices example): merging time t~a^2/Gamma=0.03 s contradicted the text ("few turnover times"; core turnover 1.3 s, co-rotation period 4 s). Recomputed, now 4-8 s.
- Q31: dimensional equation for increments written as 1=2a-b (metres); correct is 1=2a+b (result a=b=1/3 unchanged).
- Q36: flux stated to be computed "from the second form"; the quoted values (0.9993, 0.988, 0.908, 0.752, 0.284) actually come from the first form, eps_nominal - cumulative dissipation. Corrected the statement (second form gives values lower by 0.983).
- Q4: "du_x/dt ~ -u_x^2" was dimensionally wrong; replaced by the Riccati equation da/dt=-a^2 for the gradient a=du/dx.
## Minor corrections
- Q2 example reworded (it compared probe pairs confusingly). Q4 example title (jet -> wind tunnel). Q6 "unbounded moments" -> unbounded support. Q8 measure "dmu(h)" (clashed with mu) -> dh. Q15 2/3 rule: strict inequality |k|<N/3, folded modes |p+q-N|>N/3. Q17 "exact toy model" softened. Q24 spectrum normalisation made explicit (one-sided). Q25 g~0.5 flagged as quoted from memory. Q40 "statement of symmetry" -> approximation. Q11/Q32: added note that L=k^{3/2}/eps (Q11) and L=0.5u'^3/eps (Q32) differ by 3.7, explaining the different ratio tables. Q11 L11/L: my check gives 0.52 vs quoted 0.51 (3%), left as is. Q21 GOY: clarified epsilon (model parameter) vs varepsilon. Q23 example title.
## Per question
1 CLARIFIED (epsilon defined), GLOSS+1
2 FIXED (example), GLOSS+1
3 CLARIFIED, GLOSS+2
4 FIXED (steepening), CLARIFIED (S3, Taylor), GLOSS+1
5 CLARIFIED (L, F), GLOSS+2
6 FIXED (support), CLARIFIED (A), GLOSS+1
7 CLARIFIED (PDF, flatness), GLOSS+1
8 FIXED (tangent, dmu), GLOSS+2
9 CLARIFIED (log-Poisson), GLOSS+1; table recomputed OK
10 CLARIFIED (L, eta), GLOSS+1; numbers OK
11 CLARIFIED (L definition), GLOSS+1; table OK
12 CLARIFIED (E11 factor 2), GLOSS+1; numbers OK
13 CLARIFIED, GLOSS+1
14 GLOSS+2
15 FIXED (2/3 rule strictness), CLARIFIED (U), GLOSS+1
16 CLARIFIED (k_tke notation); table and example OK
17 FIXED (wording), CLARIFIED (n_s), GLOSS+1
18 CLARIFIED, GLOSS+1
19 CLARIFIED (u, L), GLOSS+1
20 GLOSS+1 (k-epsilon); exponents recomputed OK
21 CLARIFIED (epsilon), GLOSS+2; invariants/flux formula re-verified OK
22 CLARIFIED (E_n convention), GLOSS+1
23 CLARIFIED (rho_L), GLOSS+1
24 FIXED (one-sided spectrum convention), GLOSS+1
25 CLARIFIED (g from memory), GLOSS+1
26 CLARIFIED (symbols, order of magnitude), GLOSS+2
27 CLARIFIED, GLOSS+1
28 CLARIFIED, GLOSS+1
29 FIXED (merging time example), CLARIFIED (duplicate sentence), GLOSS+1
30 CLARIFIED, GLOSS+1
31 FIXED (sign), CLARIFIED
32 CLARIFIED (L definition)
33 CLARIFIED, GLOSS+1
34 GLOSS+2; numerics OK
35 CLARIFIED, GLOSS+1; R_p-1 values OK
36 FIXED (which form of flux), GLOSS+1; numbers OK
37 CLARIFIED, GLOSS+1; 0.3286, 1.3151, S2 table OK
38 CLARIFIED, GLOSS+1; numerics OK
39 CLARIFIED, GLOSS+1; wire fractions reproduced OK
40 FIXED (symmetry claim), GLOSS+1
41 GLOSS+1; all numbers OK
No figures added (existing figures cover the needs); no figure files touched.
Left for the user: Q21 threshold of epsilon for inverse cascade (author's own flag, not checked); Q26 Cantwell/Ooi and Q25 g~0.5, Q24 C0~6, Q19/Q20 literature values are from memory (flagged where the text already said so); Q23 "jet" example numbers are illustrative.
