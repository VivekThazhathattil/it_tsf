# a_ch12_1 audit: ch12 questions 1-38 (#105-#142)
Added `\providecommand{\glossa}[2]{#1}` after the first keybox. No figures added; existing ones kept. 28 glosses.
## Substantive errors fixed
- Q13 (#117): time scale tau=k/eps has dimensional form k^{-1/2} l, not k^{1/2} l.
- Q33 (#137): mixing length from eps is l = C_mu^{3/4} k^{3/2}/eps (not C_mu^{-3/4}); added check.
- Q35 (#139): claim "source is non-zero only when normal stresses differ" wrong (shear stress <v'w'> also sources); Boussinesq argument restated (terms proportional to secondary velocities, no independent source).
- Q36 (#140): "adds 5.6 times more" -> multiplies; caption "decade of Re = one decade of k" -> 0.75 decade.
- Q7 (#111): "blows up within a millisecond" overstated -> e-fold per 0.5 ms (x1000 in 3.5 ms); wavenumber renamed q (clash with von Karman kappa).
- Q2 (#106): flatness 9.8 is 3.3x Gaussian (not 3x); k wavenumber vs TKE clash fixed.
- Q6 (#110): "incompressibility implies v' ~ u'" is not true; now an explicit assumption.
- Q8 (#112): rotation rate Omega clashed with invariant Omega -> Omega_0.
## Verified by recomputation (OK)
Mixing-length channel Re_b, c_f (5659/40947/256636; 0.0081/0.0048/0.0033); Pope-spectrum stats of Q2 (half E at kL=8.9, 2% E / 90% eps above k eta=0.1, peaks ~500 apart); LRR-IP homogeneous shear numbers; jet nu_hat formulas (algebra + numerics); Tollmien constant 0.0284; grid-stretch tables; k-eps constants (kappa=0.433, n=1.087, P/eps=2.09); k-omega kappa=0.408; SST gamma1,gamma2; SA c_w1=3.239; all boundary-layer numbers (u_tau 1.19, eta, etc.).
## Per question
1 GLOSS+2 (ensemble, BBGKY), CLARIFIED (pseudo-dissipation). 2 FIXED, GLOSS+2. 3 GLOSS+1. 4 GLOSS+1, CLARIFIED (omega). 5 GLOSS+1 (momentum flux), CLARIFIED. 6 FIXED, GLOSS+1 (Van Driest), memory-flag (0.09 delta, 0.07 b). 7 FIXED, GLOSS+1. 8 FIXED, memory-flag Baldwin-Lomax constants. 9 GLOSS+1. 10 GLOSS+1. 11 GLOSS+1. 12 CLARIFIED. 13 FIXED, CLARIFIED, GLOSS+1. 14 GLOSS+1. 15 GLOSS+1. 16 GLOSS+3, memory-flag (measured P/eps 1.4-1.9). 17 GLOSS+1. 18 CLARIFIED x2, GLOSS+1. 19 OK. 20 OK. 21 GLOSS+1. 22 GLOSS+1, memory-flag FS values. 23 memory-flag WMLES. 24 GLOSS+1, scaling caveat. 25 FIXED table (jet anomaly cell misplaced), CLARIFIED. 26 CLARIFIED (S, omega convention, CD_komega), GLOSS+1. 27 OK. 28 OK. 29 OK. 30 GLOSS+1, wording. 31 GLOSS+1. 32 memory-flag. 33 FIXED. 34 GLOSS+1. 35 FIXED, GLOSS+1. 36 FIXED, GLOSS+1. 37 CLARIFIED (k = wavenumber). 38 OK.
## Left for the user
Facts only from memory: Baldwin-Lomax outer-layer constants, round-jet anomaly ~40%, Falkner-Skan f''(0) values, homogeneous-shear P/eps range, duct-secondary-flow 1-3%, relaminarisation K=3e-6, Millionshchikov/Ogura-Tatsumi negative spectra. Venturi duct experiment (Q35) still unverified.
