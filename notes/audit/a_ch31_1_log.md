# a_ch31_1 log (ch31, qa blocks 1-35; ids by order of \begin{qa})

## Substantive errors found (all fixed)
- Q18 (ch31:L): sign error, `-B/P = -z/L` should be `B/P = -z/L` (since L = -u*^3 theta/(kappa g Q_H)).
- Q34 (more-jetfit): apparent decay constant with x0 ignored: expected B_app = B/(1-x0/x) = 8.0 (x/D=12) and 6.4 (x/D=50), not 7.8/6.9 "error 14%"; the quoted numbers were one noisy realisation (7.8, 6.9, noise 2.5 sigma at 50D). Now error ~6%.
- Q33 (more-tprofile): "y+=500 is mid-height at Re_tau=1000" wrong (centreline is y+=1000); "thermally developing region" wrong for a constant-flux layer; sensitivity "5-8%" corrected to 4-7% (from the quoted +-19%/+-13% for +-29% change in Pr_t); duplicated phrase fixed.
- Q14 (flamespeed): sqrt(1+(u'/S_L)^2) area ratio presented as equal to Damkohler's 1+u'/S_L; reworded (same large-u' behaviour, different forms).
- Q17 (ri): Ri=0.07<1/4 declared "unstable"; Miles-Howard is only a necessary condition; reworded.
- Q7 (jetprof): example used velocity half-width 0.1x (25 mm); measured round jet ~0.085x (21 mm); dye half-width 31 mm -> 26 mm.
- Q4 (spectra): figure caption said Batchelor wavenumber ~Sc^{1/2}/eta "here k eta ~16" (that is 0.5 Sc^{1/2}, the cut-off used in the script); caption clarified.
- Q27 (taylor54): u* = sqrt(f/8) U = 0.045, not 0.05; K = 0.045 m^2/s, ratio 4.5e7, sigma 9.5 m (was 0.05, 5e7, 10).
- Q32 (more-ramp): |S| = 0.5-1 corresponds to q = 0.27-0.37 (was 0.3-0.4).
- Q19 (most): "stable layer more coupled with the faster wind aloft" replaced by correct physical explanation.
- Q9 (plume): reason for narrower cone than jet was dubious; reworded.

## Verified numerically OK (no change): Q2 scales/DNS cost, Q3 mixing times, Q5 strain solution and delays 3.45/5.76/8.06, Q6 beta numbers (Y_F, Y_O2 means 0.280/0.085, 0.262/0.010, 0.2593/2e-5), Q7 width ratios, Q8 MTT algebra, Q9 plume coefficients and fire numbers, Q10 b/z table and hot-jet example, Q11 z_n=3.28-3.29, alpha scaling (3.67 at 0.08, 3.00 at 0.12), Q12 Da/Ka/Re_t, Q15 Z_st, Q16 chi_st=0.0247 a_s, Q18-20 examples, Q21 Gaussian plume maxima (B 14.3@300, D 9.7@810, F 3.7@4.1km with Briggs open-country B: sy=0.16x, sz=0.12x), Q22 table exponents consistent, Q23-25, Q26 Taylor algebra, Q28-30, Q31, Q35 trajectory numbers (66/193/33/96/165/482 m).

## Per question
1 CLARIFIED (nu_t defined) GLOSS+1 (gradient diffusion)
2 CLARIFIED (wording of last sentence) GLOSS+1 (strain)
3 GLOSS+1 (cascade of scalar variance)
4 FIXED (caption) GLOSS+1 (wavenumber)
5 OK
6 GLOSS+2 (presumed PDF, Jensen inequality); Jensen reversed for concave added
7 FIXED (example; x0, Theta_0 defined) GLOSS+1 (eddy viscosity)
8 GLOSS+2 (inflow velocity at the edge / entrainment, top-hat profile)
9 FIXED (reasoning sentence) GLOSS+1 (virtual origin)
10 OK
11 CLARIFIED (N defined; dF/dz=-N^2 Q reasoning rewritten)
12 CLARIFIED (delta_L value in example)
13 GLOSS+1 (flamelet)
14 FIXED (Damkohler vs area ratio) GLOSS+1 (mean flame brush); A_mean, rho_u defined
15 GLOSS+1 (conserved scalar)
16 GLOSS+1 (counterflow)
17 FIXED (necessary vs sufficient) GLOSS+1 (potential temperature); c_p defined
18 FIXED (sign) GLOSS+1 (buoyancy production)
19 FIXED (explanation of higher wind in stable case) GLOSS+1 (roughness length)
20 CLARIFIED (theta_* defined) GLOSS+1 (free-convection regime)
21 GLOSS+1 (Pasquill-Gifford class)
22 CLARIFIED (lambda defined, Nu=1 meaning)
23 GLOSS+1 (internal waves)
24 CLARIFIED (temperature-only assumption stated; Gamma variation flagged as from memory) GLOSS+1 (diapycnal)
25 OK
26 OK
27 FIXED (u*, K, ratio, sigma)
28 GLOSS+1 (Lagrangian autocorrelation)
29 CLARIFIED (t=10 s only ~2 t0)
30 OK
31 GLOSS+1 (Gaussian copula)
32 FIXED (q range)
33 FIXED (mid-height, constant-flux wording, sensitivity, duplicated phrase) GLOSS+1 (turbulent Prandtl number)
34 FIXED (B_app numbers) GLOSS+1 (virtual)
35 CLARIFIED (wrong "pressure-driven 2D flow" analogy replaced) GLOSS+1 (line thermal)

Added `\providecommand{\glossa}[2]{#1}` after the first \end{keybox}. No figures added (existing chapter figures already cover the geometry/curves). Doubtful: Q22 Grossmann-Lohse table is "from the model of the script" (checked only for internal consistency of exponents); Q10/Q11 numerics reproduced; Q33 tables (mixing-length model) not recomputed, only Kader values and sensitivity percentages checked.
