# a_ch10_1: ch10 questions 1-46 (turbulence basics, RANS, free shear flows, round jet entrainment)

All numbers were recomputed (scales table, DNS cost, pipe friction factors, Taylor-Green pressure, averaging-time formulas, eigenvalues of the Reynolds-stress example, wake Gaussian closure, mixing-layer tanh constants, jet profile integrals I1, I2, V/Uc extrema 0.019/-0.024 and sign change at xi=1.35, momentum-flux and energy-flux examples). Everything not listed below checked out.

## Substantive errors / inconsistencies (fixed)
- Q6: hot-wire analogy was inverted (a signal is meaningless if the wire is LARGER than the eddies); rewritten.
- Q18: viscous share at y+=100 with kappa=0.4 is 1/(40)=2.5% (was 2.4%); clarified it is relative to tau_w (2.8% of the total stress 0.9 tau_w).
- Q9: "few tenths of a second of unpredictability" contradicted the computed 90 ms; now "about a tenth of a second of predictability".
- Q2: transition x for Re_x=3-5e5 at 20 m/s is 0.2-0.4 m (was 0.4 m).
- Q4: rocket-plume DNS grid count is 4.5e16 (was 4e16).
- Q46 (jet energy flux example, file Q45): 0.084 W is 7% of 1.27 W (was 6%).

## Per question
1 OK (checked mixing times, speed-up). 
2 FIXED (transition x), GLOSS+2 (dissipation anomaly, Kelvin's theorem).
3 OK.
4 FIXED (4.5e16).
5 GLOSS+2 (Knudsen number, DSMC); numbers OK.
6 FIXED (hot-wire sentence).
7 CLARIFIED: "10^5 in quiet experiments" flagged as from memory; numbers OK.
8 CLARIFIED: n(Re) quoted from memory (Nikuradse; n=10 at Re>=3e6 rather than 1e7); GLOSS+1 (friction velocity).
9 FIXED (predictability time), GLOSS+1 (pressure Poisson equation); Taylor-Green check verified.
10-14 OK.
15-17 OK.
18 FIXED (2.5%).
19 OK.
20 GLOSS+1 (realisability).
21-22 OK (eigenvalues 0.382/0.068, angle -15.5 deg verified).
23 CLARIFIED (typeset range "-0.4 to -0.5").
24 OK.
25 CLARIFIED (spreading-rate 0.18 flagged from memory), GLOSS+1 (Rayleigh-Fjortoft).
26 OK (tanh constants, Michalke 0.89 / 0.19 verified from memory of tanh result, consistent with notes).
27 GLOSS+1 (intermittency).
28 OK.
29 CLARIFIED (removed undefined \tilde U, replaced by explicit advecting velocity).
30 OK.
31 CLARIFIED (plane-jet constant 2.4 flagged from memory, range 2.4-3.5).
32 CLARIFIED (constant 1.63 flagged from memory); Gaussian closure and cylinder example verified.
33-37 OK.
38 GLOSS+1 (formation number); Widnall rule flagged from memory.
39 GLOSS+1 (Reynolds-number similarity).
40-41 OK (table values of P&L and Hussein et al. are as in the notes, not independently verified).
42 GLOSS+1 (virtual origin).
43-44 OK (all profile numbers verified).
45 FIXED (7%).
46 OK.

## Figures
None added (chapter already has figures for every geometry/regime/curve in this range).
