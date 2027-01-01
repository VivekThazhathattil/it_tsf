# Audit log a_ch41_1: ch41 qa blocks 1-46 (P688 ... Q400)
Verified numerically (numpy/scipy/sympy): P688-P693 tables and program, Q232 iteration counts, Q350-Q362, Q368-Q369, Q373-Q375, Q378, Q380-Q381, Q385-Q386, Q398-Q400.

## Substantive errors found (fixed)
- 4 (P691): element load vector `h_e/2 (f1,f2)` is for constant f, not linear f; linear f gives `h_e/6 (2f1+f2, f1+2f2)`. Also the variable-D error table (0.0088...) was not reproducible; replaced by recomputed values with explicit f.
- 6 (P693): program used `time` without importing it; added. Density variation quoted as +-3% was wrong in a rerun (-5.5% to +0.8%); corrected.
- 33 (Q386) and 45 (Q399): the u_xxxxxx coefficient of the modified equation was wrong (naive substitution u_tt=alpha^2 u_xxxx is not valid at that order). Correct coefficients (series of ln G/dt): FTCS `a dx^4/360 - a^2 dt dx^2/12 + a^3 dt^2/3`, BTCS `a dx^4/360 + a^2 dt dx^2/12 + a^3 dt^2/3`. Displays now mark it O(...) and give the correct value.
- 10 (Q352): h~0.02 for 1e-4 error with central difference is really ~0.03; "viscosity of a viscous liquid" for 5e-3 m^2/s corrected to a comparison with water.
- 26 (Q378): r=0.6 table entries (1.5, 7.7e6, 3.2e35) not reproducible; replaced by recomputed 0.84, 4.3e6, 1.8e35 with note that they are round-off seeded.
- 46 (Q400): quoted test (332 steps, 3e-3, 2e-4) not reproducible; replaced by rerun (N=50: 126 accepted steps, no rejections, max dt 2e-2) and note that counts depend on tolerance/grid/norm.
- 19 (Q368): explanation "2N=320 steps" only fits N=160; clarified for N=160 and N=320.

## Per question
1 P688 CLARIFIED, GLOSS+1 (test one mode; symbols G, k, i defined)
2 P689 GLOSS+1 (Thomas algorithm)
3 P690 CLARIFIED (added definition of the schemes used in (b): implicit Euler, Crank-Nicolson); numbers all verified OK
4 P691 FIXED, GLOSS+1 (weak form)
5 P692 GLOSS+1 (upwind); numbers verified OK
6 P693 FIXED (import time; density range); program rerun reproduces u_min=-0.2002 at y=0.475, blow-up of sigma=2.0 after 155 steps
7 Q232 GLOSS+1 (characteristics); numbers OK
8 Q350 OK
9 Q351 CLARIFIED, GLOSS+1 (undetermined coefficients)
10 Q352 FIXED
11 Q353 OK
12 Q354 CLARIFIED (Courant number, theta, G defined)
13 Q356 OK (all coefficients and error constants verified)
14 Q357 CLARIFIED (cross-reference), GLOSS+1 (Lax equivalence)
15 Q358 CLARIFIED (ghost value accuracy needs u_xxx=0 at the wall)
16 Q360 GLOSS+1 (modified equation); derivation and numbers verified
17 Q361 OK
18 Q362 OK
19 Q368 FIXED/CLARIFIED (step counts), stability defined in the Lax statement
20 Q369 OK (25.6 and 8.3 points per wavelength, factor 6, order 1.5 verified)
21 Q373 OK
22 Q374 OK (observed orders verified)
23 Q375 OK
24 Q376 GLOSS+1 (maximum principle)
25 Q377 FIG ch41_heat_amp (FTCS G(theta) for several r; G(pi) vs r for FTCS/BTCS/CN)
26 Q378 FIXED (table)
27 Q380 OK
28 Q381 OK
29 Q382 GLOSS+1 (stiffness)
30 Q383 OK
31 Q384 OK
32 Q385 OK
33 Q386 FIXED (u_xxxxxx coefficient), CLARIFIED (correction note reworded as sign check)
34 Q388 OK
35 Q389 OK
36 Q390 GLOSS+1 (L-stability)
37 Q391 OK
38 Q392 OK
39 Q393 OK
40 Q394 OK
41 Q395 OK
42 Q396 OK
43 Q397 OK
44 Q398 OK (numbers verified)
45 Q399 FIXED (u_xxxxxx coefficient)
46 Q400 FIXED (test numbers), CLARIFIED (note reworded)

`\providecommand{\glossa}` added after the keybox. Figure script: scripts/fig_audit_ch41_heat_amp.py; PDF figures/ch41_heat_amp.pdf; label ch41:fig-audit-heat-amp.
Left unverified: Ghia et al. benchmark values in P693 (already flagged "from memory" by the author).
