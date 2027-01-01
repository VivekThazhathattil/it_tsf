# Audit log a_ch26_2: ch26, qa blocks 39-76 (ch26:more-wing-example ... ch26:cy-55)

## Substantive errors (listed first)
- Q41 (more-squeeze-film): "pulling apart" example gave F=1.8 N; correct value is 1.8 kN (3 pi mu V R^4/(2h^3) = 1838 N). Fixed; text now says the 196 N atmospheric limit applies in practice.
- Q48 (more-r3-resist): drag-crisis C_D after the crisis quoted as 0.6, inconsistent with WK#40 (0.3); changed to 0.3-0.6 (textbook range). H Blasius 2.60 -> 2.59, theta/delta99 0.134 -> 0.135 (0.6641/4.91).
- Q70 (wk-41): "net force about 1.2 N/m from front +60 Pa and rear -60 Pa" was wrong (stagnation overpressure acts at one point only); rewritten: rear suction alone 1.2 N/m, total 1.44 N/m.

## Verified numerically (numpy/scipy), no change needed
Q39 (all numbers), Q40 (Spalding values), Q42 (Prandtl/derived/Blasius f, water-main example), Q43, Q44 (two-fluid system), Q45, Q46 (Re^-1/5 = 0.0451, delta* ~4.1-4.2 mm), Q47, Q50 (table), Q51 (Nu coefficients all four Pr), Q52 (JH table via BVP), Q53 (table), Q54, Q55, Q56, Q58 (lambda, 103.1 deg), Q59 (pump root, split, sensitivities), Q60, Q61, Q62, Q63, Q64 (Falkner-Skan H at beta=1, .5, 0, -.1, -.18), Q69, Q74, Q75 (saddle positions and eigenvalues +-1.756), Q76.

## Per question
39 GLOSS+1 (natural transition); numbers OK
40 GLOSS+1 (overlap layer); OK
41 FIXED (1.8 kN), GLOSS+1 (Poiseuille flow)
42 CLARIFIED (kappa, B, u defined), GLOSS+1 (wake)
43 OK
44 OK
45 CLARIFIED (0.0592 vs 0.0576 note), GLOSS+1 (wall units)
46 CLARIFIED (model drag inputs, horizontal buoyancy)
47 CLARIFIED (te, U_te, theta_inf defined), GLOSS+1 (control volume)
48 FIXED (C_D after crisis, H, theta/delta), CLARIFIED (C_D, H defined), GLOSS+1 (drag crisis)
49 CLARIFIED (volume-flux wording, "momentum deficit" was wrong word)
50 GLOSS+1 (momentum integral equation); table OK
51 CLARIFIED (kappa, k, h, T defined); OK
52 GLOSS+1 (reduced Reynolds number); OK
53 OK
54 GLOSS+1 (Moody chart); OK
55 CLARIFIED (Omega defined, slope analogy), GLOSS+1 (lubrication approximation)
56 CLARIFIED (force balance written correctly)
57 GLOSS+1 (Goldstein singularity); OK
58 GLOSS+1 (Hiemenz profile); OK
59 CLARIFIED (symbols defined), GLOSS+1 (head)
60 OK
61 OK
62 OK
63 OK
64 CLARIFIED (delta* of Hiemenz stated cleanly), GLOSS+1 (local similarity)
65 GLOSS+1 (Coanda effect); OK
66 OK (qualitative, literature citations from memory unchanged)
67 OK
68 OK (table values flagged in text as textbook/from memory)
69 OK
70 FIXED (force statement)
71 OK
72 OK (order-of-magnitude example already flagged as assumed)
73 CLARIFIED (force balance sentence)
74 OK
75 GLOSS+1 (saddle-type stagnation point); OK
76 GLOSS+1 (Poincare-Hopf theorem); OK

No figures added. Doubtful, left: Q66/Q72/Q73 are qualitative momentum-balance arguments (not verified quantitatively); Q57/Q58 numerical march results (x_s=0.121, 105.2 deg) taken from the author's earlier runs, not recomputed (Thwaites values recomputed and agree).
