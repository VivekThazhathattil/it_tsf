# a_ch11_2: ch11_wall_flows.tex, questions 40-78 (#88 ... Stokes layer)
Recomputed with numpy/scipy (van Driest/Nikuradse channel and Couette, Colebrook, Prandtl pipe law, Blasius ODE, gamma entropy, Spalding fit, power-law fits, heat Pr table, Reichardt, APG integral, grid counts).

## Substantive errors
- Q53 (#101) / Q55 (#103) corrnote: mean-flow dissipation shares 0.58/0.51/0.37 recomputed as 0.57/0.50/0.37 (Re_tau 180/395/5200); water example mixed DNS U_b=0.6875 with the model share: now stated, powers 0.54+0.54 W/m2.
- Q54 (#102): local mean speed at y+=100 was 0.56 m/s; log law gives 0.65 m/s (21 -> 23 distances y).
- Q59 (more-diag): Reichardt diagnostic function at y+=100 is 2.39, not 2.41; overlap "half a decade" is 0.2 decade (factor 1.6).
- Q62 (more-grid): DNS count at Re_tau=180 is 1.35e6 -> 1.3e6.
- Q64 (more-matching): Reichardt intercept 5.65 -> 5.62 (also Q68).
- Q67 (attached eddies): claim that w'^2 is constant softened (refined models give a weaker log term; from memory).
- Q71 (probe): wrong direction: finite wire length makes the near-wall peak of u_rms+ read too LOW at high Re, not high; rewritten.
- Q72 (entropy): H(y+=1)=3.94 not 3.95; negentropy at y+=1000 is 0.02 (the "<=0.005 in the log layer" holds for 30..300).
- Q73 (power law): max deviations 2.6/5.4% -> 2.7/5.5%.
- Q75 (separation): skin-friction ratio 6 -> 7 (6.7 computed earlier in the chapter).
- Q42 (#90): grid-turbulence anisotropy "a few per cent" -> 10-20% (from memory). Q48 (#96): "decays by an order of magnitude" overstated -> appreciable decay.
- Q44 (#92): note that k=2.72 uτ² (illustrative) vs k≈3.3 uτ² used later (ratio 0.3).
- Q74 (MDL): "approaching the log law from above" was ambiguous; now stated for the local slope.

## Per question (by order)
40 (#88) OK (eigenvalues 3.91/0.33, angle 17 deg, 1.56 Pa recomputed).
41 (#89) OK; GLOSS+1 (realizability). Lumley invariants for the example recomputed (0.17, 0.16).
42 (#90) FIXED (grid-turbulence anisotropy flagged from memory).
43 (#91) OK (nu_T=41 nu recomputed).
44 (#92) CLARIFIED (k=2.72 vs 3.3).
45 (#93) OK (3.4 Pa recomputed).
46 (#94) OK.
47 (#95) FIG ch11_audit_stress (scripts/fig_audit_ch11_stress.py); force 0.156 m/s2 recomputed.
48 (#96) FIXED (decay overstatement).
49 (#97) OK (eps 0.29, eta 0.33 mm, l/eta 150 recomputed).
50 (#98) CLARIFIED (u_i = U_i+u_i' defined in the energy decomposition). C_mu=0.09 derivation checked.
51 (#99) OK.
52 (#100) GLOSS+1 (enstrophy); Poiseuille balance 6.7e-3 W/m2 recomputed.
53 (#101) FIXED (shares, U_b source), GLOSS+1 (RANS equation).
54 (#102) FIXED (0.65 m/s); tke equation incl. dissipation/transport remark checked algebraically.
55 (#103) FIXED (corrnote shares), GLOSS+1 (energy cascade); eta=64 um, 2.5 wall units, 1.6/2.3 decades recomputed.
56 (#104) GLOSS+1 (backscatter); P+ peak 0.245 at y+=10.6 recomputed.
57 (more-fik) CLARIFIED (assumed Cf); FIK algebra and table consistency checked (6/Re_b, Cf=2/Ub+^2).
58 (more-utau) GLOSS+1 (Newton iteration); Re_tau=1604 recomputed.
59 (more-diag) FIXED, GLOSS+1 (mesolayer); Reichardt constants/limit checked.
60 (more-bl) GLOSS+1 (momentum thickness); 0.371, 0.0576, example numbers recomputed.
61 (more-liftup) GLOSS+1 (non-normal); 253/93/63/23/1013/373 recomputed.
62 (more-grid) FIXED, GLOSS+1 (wall-modelled LES); table recomputed.
63 (more-rough) CLARIFIED (k_s range from memory); 1.99/1.71, Colebrook 0.0145/0.0179 recomputed.
64 (more-matching) FIXED, GLOSS+1 (Coles wake parameter); 25.7, ranges checked.
65 (more-budget) OK (11.38+9.10=20.47, peak 0.245 at 10.6 recomputed; y+P+ at y+=100: 2.33).
66 (more-apg) OK (integral, 23.3 vs 18.9, p+ = beta_C/delta*+ recomputed).
67 (more-attached) FIXED (w'^2 statement flagged); A1=1.26 stays "from memory"; MC numbers = lambda0 ln(delta/y).
68 (more-clauser) FIXED (5.62), accuracy flagged from memory; Newton step checked.
69 (more-vandriest) OK (all example numbers recomputed with the Nikuradse cap: 18.7/15.7, 23.2/20.5, 27.3/24.6, g(30)=0.116).
70 (more3-pipecell) OK (f=0.01316, 41.1 Pa, 0.203 m/s, 4.93 um, 1645 Pa/m, 64.6 W, 19 layers, centres 1, 3.2, 5.8, 9.0, 12.8).
71 (more3-probe) FIXED (direction of the probe-resolution artefact); numbers recomputed.
72 (more3-entropy) FIXED, GLOSS+1 (Kullback-Leibler divergence).
73 (more3-power) FIXED (deviations); n=6.3/7.0/7.4/8.4, y+=130 recomputed.
74 (more3-mdl) CLARIFIED; Spalding fit 0.384/4.17, sigma 0.086, table 221/53, 301/133, 394/226 recomputed.
75 (more3-separation) GLOSS+1 (shape factor), flagged separation-H values from memory; H=2.591, profiles, ratios recomputed.
76 (more4-couette) OK (whole table recomputed with pure van Driest).
77 (more4-heat) OK (18.1/53.8/298.8, 1.22/0.41/0.074, 290 recomputed; 2*pi/(3 sqrt3), 100^(1/12)=1.5 checked).
78 (more4-stokes) OK (all Stokes numbers recomputed).

## Left for the user / doubtful
- Q57/Q58 use a mixing-length model with a different outer cap than Q65/Q69 (U_b+ 20.0 vs 20.5 at Re_tau=1000); each is self-consistent, I did not unify them.
- Q77 claims (crossover near Pr~1.2, local slope 0.74) and Q57's table were not recomputed with the original script.
- Figures not regenerated: existing figures unchanged; captions still agree with the text.
