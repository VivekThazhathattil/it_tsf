# a_ch32_1 log: ch32 questions 1-47 (order of \begin{qa}; ends with ch32:more-sensors)

Added `\providecommand{\glossa}[2]{#1}` after the first `\end{keybox}`.

## Substantive errors fixed
- Q12 (taylorlimits): fast eddies are compressed (not stretched) in the record; slow ones stretched.
- Q33 (superres): dissipation ratio written as 29.5/484; correct expression 39.3/644 (ratio 6.1% unchanged).
- Q28 (resolvent): peak |u| = 14.8 (was 14.9); G_max at t=40.5 (was 40.6).
- Q35 (mlrisks): "first exceeds total kinetic energy" corrected to: exceeds the sum of the three normal stresses (2k).
- Q42 (more-poddmd): signal rms with decay is 0.55 (0.74 was the rms without decay).
- Q17 (leslayers): 10^(3x2.64) = 8.5e7 (was 8e7); DNS/LES coarsening factors 6-12 and 4-7 (was 6 and 5).
- Q23 (dealias): padding needs M > 3K (strict); dangling reference to schemes question replaced by the one-line reason.
- Q4 (ldv): data-rate rule of thumb flagged "from memory"; fixed-interval sampling statement made precise.
- Q6 (pivlimits): St<0.1 rule flagged from memory.
- Q13 (schemes): "even orders conserve kinetic energy" corrected (non-dissipative; energy conserving only in skew-symmetric form).

## Per question
1 king: GLOSS+1 (Nusselt), h defined. numbers verified.
2 hwfreq: GLOSS+1 (-3 dB), CLARIFIED symbols. verified.
3 hwspatial: GLOSS+1 (box filter). OK.
4 ldv: FIXED (see above), GLOSS+1 (slotted autocorrelation).
5 piv: GLOSS+1 (cross-correlation), CLARIFIED sub-pixel formula symbols. verified.
6 pivlimits: CLARIFIED (d_tau, 1D vs 2D), GLOSS+1 (tracing error), flagged St rule.
7 wallshear: CLARIFIED (Preston y+), GLOSS+1 (Burgers). derivation verified.
8 uncertainty: GLOSS+1 (coverage factor), CLARIFIED. verified.
9 converge: GLOSS+1 (autocorrelation coefficient). verified.
10 welch: CLARIFIED (two-sided), GLOSS+1 (leakage). verified.
11 aliasing: GLOSS+1 (sampling copies spectrum), 257 vs 250. verified.
12 taylorlimits: FIXED, CLARIFIED.
13 schemes: FIXED, GLOSS+1 (modified equation). verified.
14 cfl: CLARIFIED (CFL sentence), GLOSS+1 (stability region), implicit/CN explained. verified.
15 projection: GLOSS+2 (Lagrange multiplier, Helmholtz-Hodge), CLARIFIED (Fourier notation). verified.
16 dnscost: OK (table, grids, memory verified).
17 leslayers: FIXED, CLARIFIED. verified.
18 des: CLARIFIED, GLOSS+1 (mixing-length).
19 wallfn: OK (Spalding solve, log-law errors recomputed: u_tau=1.278, -33/-8.3/-1.7/-0.3%).
20 wallmodels: GLOSS+1 (van Driest damping).
21 numvsmodel: CLARIFIED (|S|, order-of-magnitude caveat).
22 vv: GLOSS+1 (GCI). numbers verified.
23 dealias: FIXED, CLARIFIED.
24 inflow: OK (integral scale n verified analytically).
25 pod: OK (SVD of worked example recomputed, all numbers match); no gloss.
26 galerkin: OK.
27 dmd: GLOSS+1 (Koopman operator).
28 resolvent: FIXED, GLOSS+1 (energy amplification). ||R(0)||=1667 verified.
29 balanced: CLARIFIED (u,y not velocities), GLOSS+1 (Lyapunov). verified.
30 mlclosure: GLOSS+1 (anisotropy tensor), k, eps defined.
31 pinn: GLOSS+1 (automatic differentiation), FIXED overstatement on collocation points.
32 fiml: GLOSS+1 (adjoint), FIXED unfinished sentence ("ratio of the wall distance to...").
33 superres: FIXED, GLOSS+1 (data-processing inequality).
34 sindy: GLOSS+1 (sparse matrix). counts verified (20 terms, 51 zeros).
35 mlrisks: FIXED, GLOSS+1 (realizability). Lumley numbers verified.
36 eigenspace: OK (numbers verified).
37 pce: GLOSS+1 (orthogonal polynomials). coefficients, variance fractions, binomials verified.
38 control: GLOSS+1 (LQR). delay numbers verified.
39 adjoint: GLOSS+1 (Lyapunov exponent). derivation and 0.7477 verified.
40 infobits: GLOSS+1 (Markov/OU). all bit values verified.
41 compress: GLOSS+1 (reverse water-filling). table recomputed (theta, 33%, 0.29, 3.5 bits) matches.
42 more-poddmd: FIXED (rms). POD fractions and DMD eigenvalues recomputed, match.
43 more-noisefloor: GLOSS+1 (white noise). arithmetic verified.
44 more-epsest: CLARIFIED (first-person wording removed), GLOSS+1 (structure function).
45 more-dnsres: CLARIFIED (kD(k) peak), first-person unaffected. counts verified.
46 more-ae: CLARIFIED (first person removed). POD errors, 15/19 modes recomputed, match.
47 more-sensors: GLOSS+1 (pivoted QR). experiment numbers (random seeds) not reproduced; taken from original.

No figures added. Doubtful: Q4 data-rate rule and Q6 St<0.1 rule quoted from memory; Q47 and Q43/44 simulation numbers (not reproduced).
