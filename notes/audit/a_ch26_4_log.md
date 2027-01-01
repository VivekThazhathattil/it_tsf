# a_ch26_4 log (ch26, qa blocks 115-152)
Numerics re-checked with scipy/sympy: Navier-slip Couette-Poiseuille solution, sphere Stokeslet+doublet field (zero on r=a, divergence-free), rheometer torque (3.24e-3 and 3.02e-3 N m), Blasius constants (C=-1.7208, B=0.2337, ratio 0.955), Falkner-Skan H values, all Jeffery-Hamel tables (Re_c(alpha), flux table, converging-flow shears, F_min, maximum flux 20.49 at Re=67), Beta-function limit 10.31, narrow-wedge differences at Re=100,1000 and Stokes-parabola 0.0058.

## Substantive errors
- 143 (Q1723): attached solution for R_Q=15 is at Re~29.4, not 31 (R_Q(31)=15.5). FIXED.
- 131 (Q1692): "sphere drag 13% above Stokes at Re~1" unsupported; replaced by ~15% (Schiller-Naumann, Re on diameter, flagged quoted from memory). FIXED.
- 142 (Q1722): typo rU_r -> ru_r. FIXED.
- 136 (Q1704): "steady G would start up as in the first problem" was inaccurate; reworded. FIXED.
- 152 (Q2043): symbol clash Gamma (=r u_theta) vs Lamb-Oseen circulation; renamed Gamma_0. FIXED.
- 147 (Q1727): error-ratio statement did not match the table (4.2, 3.97, 3.99 in second column); reworded. FIXED.

## Per question
115 GLOSS+2 (d'Alembert's paradox, Oseen length) | 116 OK | 117 OK | 118 CLARIFIED (why pipe ratio/exponent differ) | 119 GLOSS+1 (slip length) | 120 GLOSS+1 (Reynolds equation), CLARIFIED (5772 sentence, Re definition) | 121 OK | 122 OK | 123 OK | 124 OK | 125 CLARIFIED (Re_D defined) | 126 OK | 127 OK | 128 OK | 129 OK | 130 GLOSS+1 (Stokeslet) | 131 FIXED | 132 OK | 133 OK | 134 OK | 135 OK | 136 FIXED | 137 OK | 138 OK | 139 OK | 140 GLOSS+1 (Goldstein singularity) | 141 OK | 142 FIXED | 143 FIXED, GLOSS+1 (fold bifurcation) | 144 OK | 145 OK | 146 OK | 147 FIXED | 148 OK | 149 OK | 150 OK | 151 OK (the 0.87 at Re=3000, alpha=0.01 not re-verified; 0.030 and 0.359 confirmed) | 152 FIXED
No figures added (none needed).
