# Audit log a_ch11_3 (ch11 questions 79-117)
Numerics recomputed in the audit (numpy/scipy): Q80 quadrature, Q81 table, Q83 table, Q84 MI (histogram), Q85 offset fits, Q88, Q89 table, Q90, Q98-99, Q104, Q106, Q103, Q86 power ratios. Q82 toy-model numbers not rerun (flagged in text).
## Substantive errors found (first)
- 89 (law of the wall table): U+ and nu_t values slightly off (U+(y+=1) was 0.985, should be 1.00; 0.0006->0.0007; 12.68->12.63; 8.5->8.3; 16.05->16.08; 36->37). FIXED.
- 80: log profile called "convex"; it is concave (U''<0). FIXED.
- 84: histogram check at rho=0.7 said 0.485, rerun gives 0.483 (bias a few 1e-3); gamma example 0.217/0.604 -> 0.218/0.605; claim "neither a bound nor an estimate" softened to the example (no general inequality claimed). FIXED.
- 98: "take-off at lower altitude: grooves too large" was wrong for take-off (lower speed); replaced by sea level at same speed (s+=38, computed) and compressibility caveat. FIXED.
- 100: pipe stress written tau_w(1-r/R) with r ambiguous; now y wall distance; Dean's correlation Re_b and C_f defined (and flagged from memory). FIXED.
- 109 (P148): comparison laminar vs turbulent u_tau/U was illogical; rewritten with numbers (laminar at Re=1e5 would give 0.0077). FIXED.
- 114 (P153): claim that pseudo-dissipation is the k-epsilon wall boundary condition mixed up with Launder-Sharma epsilon-tilde; reworded, flagged from memory. FIXED.
- 96: U(y+=10)~10 u_tau corrected to ~8 u_tau (Spalding value 8.3). FIXED.
- 87: air density rho=1.2 kg/m3 was used for tau_w but never stated. FIXED.
- 90: figure caption velocity fractions (60-70 %, 5-15 %) replaced by values at y/delta=0.02-0.1 (57-72 %, 3-16 %). FIXED.
- OUTSIDE MY RANGE (question 118, notebook P163, ch11:cp-p163): f at R/s=1000 was 0.0196, correct 0.0170 (1/sqrt f=7.67); fixed in place, also constants comment (1-2 %). The owner of 118+ should not undo it.
## Per question
79 GLOSS+1 (displacement thickness); numbers verified (14.5/25.8/45.9, 20.4/30.0/44.0).
80 FIXED (concave), GLOSS+1 (Stein's lemma); 0.944/0.826/0.606 verified.
81 CLARIFIED (S,T defined), GLOSS+1 (damped mixing length); table verified.
82 CLARIFIED (toy-model numbers flagged not rerun), GLOSS+1 (Lagrange multiplier).
83 GLOSS+1 (bracketing/bisection/Brent); table verified.
84 FIXED, GLOSS+1 (entropy of a Gaussian).
85 OK (all table entries and noise statistics reproduced: -0.77/-0.89/..., free fit +0.14 %, offset est 0.146 mm, scatter 0.37 %).
86 GLOSS+1 (roughness length); numbers verified (0.985 power ratio).
87 FIXED (rho), GLOSS+1 (shooting method); numbers verified.
88 OK (C_F=0.002552, A=1673, drag 41.3/39.8 N verified).
89 FIXED (table, column explanation added).
90 FIXED (caption), GLOSS+1 (Falkner-Skan); beta=-0.1988, 0.118, 0.34, 0.035/0.49 verified.
91 OK.
92 flagged from memory (Hunt-Graham factor 1.5).
93 OK (illustrative model, already labelled).
94 OK (all arithmetic verified).
95 CLARIFIED ("Where it occurs" sentence repaired, flagged from memory), GLOSS+1 (Stokes layer); phase-lag algebra verified.
96 FIXED (U~8 u_tau).
97 OK.
98 FIXED/CLARIFIED (see above); Cf, u_tau, nu/u_tau, s verified.
99 OK (183.4 / 6.78 Pa/m, 3.42 verified).
100 FIXED/CLARIFIED.
101 OK (all numbers verified).
102 OK (already flagged from memory).
103 CLARIFIED (T^+ -> T conversion); N_s=51, T^+=7.5e3 verified.
104 OK (table reproduced).
105 OK.
106 GLOSS+1 (Morkovin hypothesis); 1.087/1.248/1.338, T_w/T_e verified.
107 OK (Re_theta=7100, Cf=2.70e-3, sizes verified).
108 OK.
109 FIXED.
110 OK.
111 OK (derivation checked).
112 OK.
113 OK (0.244, 0.218 verified).
114 FIXED.
115 CLARIFIED ("negligible" -> "small").
116 OK.
117 OK (f=0.0327/0.01212, y+=50/1848 verified).
No figures added (existing figures cover the needs).
