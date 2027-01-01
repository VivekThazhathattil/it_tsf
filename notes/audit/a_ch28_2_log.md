# Audit log: ch28, qa blocks 43-84 (a_ch28_2)

All numerical claims recomputed with numpy/scipy (script in session scratchpad) unless marked "not rechecked".

## Substantive errors found and fixed
- Q43 (gyre): Stommel interior flow at mid-basin is -0.45 cm/s (exact solution), not -0.52 cm/s (that is the Sverdrup value, reached only near the east wall); wall boundary current 0.44 m/s (text said 42 cm/s). Text and sanity check (ii) corrected. Peak transport 21.3 Sv at 238 km confirmed.
- Q59 (blowdown): isentropic tank temperature at 1.92 bar is 187 K, not 155 K (155 K is the value at 1 bar).
- Q50 (tracer): slip (Cunningham) lowers the drag and lengthens the relaxation distance; the text said it shortens it. Fixed; also added that the relative Mach number at entry is 0.96 so Schiller-Naumann is only indicative.
- Q45 (bubbly): the asymptote c = sqrt(kappa p/(alpha rho_l)) was quoted up to alpha = 0.5 and in "what to remember" (20 m/s at 50 %); with the factor (1-alpha) it reproduces 20.1 m/s and the table. Validity range corrected to alpha >~ 1e-3.
- Q76 (P52): Kn = 0.44 is the transitional regime, not free-molecular.
- Q66: Rossiter phase constant "gamma" clashed with the ratio of specific heats; renamed gamma_R, symbols defined, marked "from memory".

## Per question
43 FIXED (above) + Step 5 reasoning for the western boundary layer rewritten, GLOSS+2 (stretching of planetary vorticity, vertical velocity out of Ekman layer). All other numbers OK.
44 OK (entropy table 0.0104/0.105/0.472/1.61/4.02 bits and weak-shock coefficient verified); CLARIFIED diatomic remark (k_B per molecule); GLOSS+1 (Shannon entropy).
45 FIXED (above), CLARIFIED spring/mass sentence, GLOSS+1 (compressibility). Table verified.
46 OK (exact two-layer speeds 19.81 and 0.3833 m/s, periods 16.83 min and 14.49 h; added); CLARIFIED the simulation sentence (grammar, "I integrated"); GLOSS+2 (reduced gravity, Wedderburn number).
47 OK (all numbers verified); GLOSS+1 (inertial circle).
48 OK (all numbers and the Bernoulli trap verified).
49 CLARIFIED (alpha_T, rho_0, T_0 defined); GLOSS+1 (isopycnals). Numbers 3.8 and 3.3 m/s per km verified.
50 FIXED (above), CLARIFIED (PIV defined). Table of x95 verified exactly.
51 CLARIFIED (surface tension gamma vs gamma ratio, k_h, k_z, |omega|); GLOSS+1 (buoyancy frequency). Table verified.
52 OK.
53 OK (M_r = sqrt 3, 15 p1, table verified); GLOSS+1 (Rankine-Hugoniot). The mention of "the script" is the original author's and was not rechecked.
54 OK (dry and wet bed table verified); CLARIFIED characteristic wording; GLOSS+1 (Riemann invariants).
55 OK (all table entries verified); GLOSS+1 (geostrophic balance).
56 OK (positions 0.440/0.385, total 0.552/0.5085 verified); CLARIFIED domain and boundary conditions; GLOSS+1 (weak solution).
57 OK (algebra and numbers verified); GLOSS+1 (linearised Bernoulli).
58 OK (ring-exchange energies verified); GLOSS+1 (epicyclic frequency).
59 FIXED (above), GLOSS+1 (choked). tau = 124.4 s, unchoke 33.1 s, 45.0 s, 50.6 s, 4.675 kg verified.
60 OK (0.6847, 0.117 kg/s, 0.561 verified).
61 OK.
62 CLARIFIED (stagnation temperature rise is not viscous heating); GLOSS+1 (passive scalar).
63 OK; GLOSS+1 (adverse pressure gradient). Critical S about 0.6 is a literature value, not rechecked.
64 GLOSS+1 (Benjamin's conjugate flow).
65 CLARIFIED (symbols of the mode definition); GLOSS+1 (precessing vortex core).
66 FIXED symbol clash (above), CLARIFIED, GLOSS+1 (convective Mach number). Rossiter f1 = 1175 Hz verified.
67 OK; GLOSS+1 (indirect noise).
68 OK.
69 OK; GLOSS+1 (entropy/vortical blob).
70 CLARIFIED (matrix A(k) and the eigenvalue problem made explicit). Eigenvalues 0.355, 1.678, -0.968 checked by hand.
71 OK.
72 CLARIFIED (the quoted peaks 0.63 and 0.41 are the maxima of the probe signal for a spot starting 1.2 upstream; recomputed 0.634 and 0.414).
73 GLOSS+1 (Taylor's frozen-turbulence hypothesis).
74 OK (N = 2.45e25, 2.0e-4 verified).
75 OK (Eady cutoff 2.399, max 0.3098 at 1.607, 3.91 L_R, 9.3e-6 s^-1 verified); GLOSS+2 (available potential energy, baroclinic torque).
76 FIXED (above), GLOSS+1 (Knudsen number). Kn values 0.44, 0.015, 0.0044 verified.
77 OK (63 Pa, 0.15 m/s, 1715 Hz verified); GLOSS+2 (acoustically compact, varicose).
78 OK (area ratios 1.024, 1.092, 1.464 and Ka = 2.5, 0.2 verified); GLOSS+1 (Markstein length).
79 GLOSS+1 (Hamilton-Jacobi). Cusp time 0.253 verified; the numerical level-set numbers were not rechecked.
80 OK (fold at tau_c about 22.1, three table entries recomputed within 0.01); CLARIFIED the "I found" sentence; GLOSS+1 (Damkohler number).
81 OK (c = 1191 m/s, 2.38 MPa, 1.68 s verified by hand).
82 OK (1.10e-6 and 5.1e-7 m/s^2, 0.357 m, 0.54/0.25 m verified); GLOSS+1 (quadrupole).
83 OK (14.7 mm ... 147 m, 10.3 m, -0.88 MPa, 1.44 MPa verified); GLOSS+1 (metastable).
84 CLARIFIED (the shared-film configuration is not the tube configuration); GLOSS+1 (Ostwald ripening).

## Totals
Substantive errors fixed: 6 (incl. symbol clash). Questions with rewriting/clarification: about 14. Glosses added: 35. Figures added: 0 (existing figures already cover the questions that need one).
