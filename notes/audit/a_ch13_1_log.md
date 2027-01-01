# a_ch13_1 audit log (ch13_kolmogorov_dns.tex, questions 1-44)
Added `\providecommand{\glossa}[2]{#1}` after the first `\end{keybox}` (no `\gloss` providecommand in this chapter). No new figures (existing ones already cover the geometry/curves; none judged necessary).

## Substantive errors found
- Q6 (#148): Lamb--Oseen pressure deficit coefficient was 1.68; recomputed numerically (int v^2/r dr, vmax at r=1.121 rc): 1.70. FIXED (3 places, "200 Pa" unchanged).
- Q21 (#163): "in decaying turbulence k drops faster than eps and lambda_g grows" was wrong (eps decays faster in power-law sense, k/eps ~ t). FIXED.
- Q25 (#167): "profiles with an inflection point are inviscidly unstable" overstated (Rayleigh's inflection point is necessary only). FIXED.
- Q33 (#175): da Silva claim (viscous superlayer ~ lambda) is likely mixed up (superlayer ~ eta, turbulent sublayer ~ lambda); reworded and flagged from memory. FIXED.
- Q33/Q39: two different "wind-tunnel" cases (lambda_g=6.7 mm vs 4 mm) conflicted; relabelled as hot-wire case. CLARIFIED.
- Q42 (#184): "self-similarity of the second kind" for intermittency corrections replaced by neutral wording. FIXED.

## Per question
1 (#144) GLOSS+1 (characteristics); Fubini series, harmonic numbers, Taylor series, t_s recomputed OK.
2 (#145) GLOSS+1 (analytic in a strip); 0.382, 6.6e-5, 3e-13, Gibbs 0.0895 recomputed OK; triad equation sign checked.
3 (#146) OK (numbers recomputed).
4 (#147) GLOSS+1 (dissipative anomaly); tanh solution and 2U^3/3 verified OK.
5 (#186) OK.
6 (#148) FIXED (1.70), GLOSS+1 (Lagrange multiplier); Poisson/Q relation and Green-function sign verified.
7 (#149) OK (2.7 tau0, 9 halvings checked).
8 (#150) OK.
9 (#151) GLOSS+1 (singular perturbation); 27 micrometre OK.
10 (#152) CLARIFIED (stray "(for example"); 0.43 factor flagged from memory; numbers OK.
11 (#153) GLOSS+1 (intermittency); 0.03 exponent flagged from memory; eta, u_eta values OK.
12 (#154) OK (88, two decades, caption Re_lambda ~ 600 verified).
13 (#155) OK (table rows recomputed).
14 (#156) CLARIFIED: vortex-tube diameter flagged from memory (was "5-10 eta").
15 (#157) OK (1.3 PB verified).
16 (#158) OK.
17 (#159) OK (8.1e-4, 0.045, 12%, C1=0.49 verified).
18 (#160) OK (0.024, 0.15 m/s verified).
19 (#161) OK.
20 (#162) OK.
21 (#163) FIXED (decaying-turbulence statement); lambda_g 6.7 mm, 30 m^2/s^3 verified.
22 (#164) CLARIFIED: DNS box ">= 8 L11" flagged from memory.
23 (#165) OK (3pi/(4k) formula, exponential/Gaussian checks verified; L11/L=0.43 from memory).
24 (#166) OK (g=f+rf'/2 derivation checked; 0.661, 0.427 verified; L11=1.636a, L22=0.818a recomputed).
25 (#167) FIXED (Rayleigh necessary condition), GLOSS+1 (Kelvin--Helmholtz), jet St_theta values flagged from memory; 0.19 at 0.44 and 700 Hz OK.
26 (#168) GLOSS+1 (ergodic); example numbers OK.
27 (#169) OK.
28 (#170) OK.
29 (#171) CLARIFIED (example mislabelled as property (i)); 7.1 mm OK.
30 (#172) OK.
31 (#173) OK (5.7 mm).
32 (#174) OK.
33 (#175) FIXED/CLARIFIED (see above); 15^{1/4}, 133 etc OK.
34 (#176) OK.
35 (#177) OK.
36 (#178) OK (43 ms, kappa eta = 1.4 verified).
37 (#179) OK.
38 (#180) OK (sign; 11% noise example verified).
39 (#181) CLARIFIED (relabelled example); 15A derivation, 3.5, 0.18 mm, 22.7 verified.
40 (#182) OK (table rows recomputed).
41 (#183) OK (two-wave example verified).
42 (#184) FIXED (wording); 8e-4 verified.
43 (#185) OK (dimensional check of (eps nu^5)^{1/4}, constants from Pope quoted from memory).
44 (#187) GLOSS+1 (adaptive mesh refinement); counts 1e8 vs 1e12 OK.
