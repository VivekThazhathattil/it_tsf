# Audit log a_ch31_3 (ch31, qa blocks 71-104)
All numbers recomputed (numpy/scipy) unless noted. Substantive errors first.
## Substantive errors fixed
- 78 (IQ31#1): cup is 0.04 m but diffusion time used 0.03 m; now 0.04 m (1.6e6 s, 19 days). Speed-up claimed "nine orders of magnitude" is actually ~six (1.6e6 s vs 1 s); fixed.
- 101 (Q1944): "Q/Q0 = 0.30 z/d, within 8% of 0.32" wrong; with b_T=0.160z the result is 0.32 z/d (computed); fixed.
- 88 (JQ31#3): the explanation of why L_f is independent of U_j was muddled; rewritten (entrained air and fuel flux both scale with U_j). Hydrogen/other flame-length scatter softened to "factor 2 or more, from memory".
## Per question
71 OK (Ec, S_ij forms, numbers verified)
72 OK (Dittus-Boelter 115, h=60, 1.2 kW/m2 verified)
73 OK (surface-renewal h=63 verified)
74 OK (times, delta_T, delta_p verified)
75 CLARIFIED (worked numbers use l^2/D; stated)
76 OK (kinetic estimate, growth factors verified)
77 OK (eddy-diffusivity example, Batchelor scale verified) GLOSS+1 (Batchelor scale)
78 FIXED (see above), CLARIFIED (eddy size vs cup)
79 OK (0.099 m/s, 20 s, Fr 0.71, 0.70 m/s verified)
80 OK (Ekman depth 31 m, 0.043 m/s, transport 0.95 m2/s, directions verified) GLOSS+1 (complex velocity)
81 OK (F, 58 m verified)
82 OK (33D and 143D, j values, tau verified)
83 OK (4.64, 10, 1e5, 32 s, 70 s verified)
84 OK (exponents, 0.27 m/s verified)
85 OK (sigma=7.85/s, 0.59 s, h=2.5 m verified)
86 OK (1.396, table, d=10 m ratio 1.50 verified) GLOSS+1 (roughness length)
87 OK (L_f 2.57 m, z0 0.16, constants 25 and 1.03, table verified)
88 FIXED/CLARIFIED (see above; table 67/103/47 verified)
89 OK (phase 0.080, group 0.138 m/s, angles 8.1/2.7/0.8 deg verified); softened "critical slopes are those of the continental shelf" GLOSS+1 (critical slope)
90 OK (B0, 313, ranges, 320, 2960 verified); wording of energy balance clarified
91 OK (k660 values, 13.7 days, 0.57/0.48 verified) GLOSS+1 (piston velocity)
92 OK (R, h, g'h table verified); "final speed" wording fixed
93 OK (Ito/Fokker-Planck, drift, table consistent with 1/K equilibrium: 3.05, 0.82, 17.6%) GLOSS+1 (Fokker-Planck)
94 CLARIFIED (defined D-bar/Dt in the question; derivation re-derived and correct)
95 OK (60 W/m2)
96 OK (L=-11 m) GLOSS+1 (Obukhov length)
97 OK (0.886, K=0.89, 4.2 m)
98 OK (L_M coefficient 0.94, example verified)
99 CLARIFIED (crossover prefactor 2 not derived: now "of order"); z_max 2.40 (jet) and 4.32 (plume) verified by integrating MTT with alpha=0.1; 16 m, 72 m verified
100 OK (2.55 coefficient, 1.18, 200 m verified)
101 FIXED (see above); alpha_T 0.080, alpha_G 0.056 verified
102 OK (A^3 = 25(1+lambda^2)F/(24 pi alpha^2) re-derived; 1.07, 0.89 verified)
103 CLARIFIED (why plume alpha is larger for a given cone width)
104 OK (0.71 verified)
## Totals
Errors fixed: 3 substantive plus ~6 wording/consistency items. Glosses: 8. Figures: 0.
## Doubtful, left
- 88: Thring-Newby-type flame lengths (hydrogen shortest) not checked against data; 93 simulation table not rerun (checked against analytic equilibrium); cross-references to other questions ("question on separated flow", "measuring alpha") not verified.
