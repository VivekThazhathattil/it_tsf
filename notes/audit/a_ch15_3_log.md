# a_ch15_3 log (ch15, questions 89-132 by order of \begin{qa}; 89 = more5-spectra, 132 = cp-q2044)
Recomputed (numpy): 91 viscdt table, 93 Chebyshev table/numbers, 94 MMS table, 95 CN/BE numbers, 96 order table, 97 upwind-3 symbol and damping, 109 compact thresholds, 112 Galerkin errors; hand checks of the rest. Not re-run: 89 ensemble spectra (values quoted from original run), 90 FFT timings (machine dependent), 113 iteration counts, 98 CFL simulation table.

## Substantive errors / wrong statements (fixed)
- 96 (more6-order): claim that dt ~ h^(ps/pt) balances errors "at lower cost" was wrong (it needs smaller dt); rewritten.
- 93 (more6-cheb): wall spacing is smaller than uniform 2/N by 4N/pi^2 = 0.4N (text/caption said N and N/2); fixed.
- 102 (sponge): "sigma halves the amplitude" wrong wording; replaced by exp(-sigma dt) argument.
- 103 (20241215#1): odd/even null space (constant + checkerboard) corrected; "same stencil width" claim corrected; odd boat analogy replaced; duplicated phrase removed.
- 124 (P188): (108/38)^3 = 22.96, not 23.3 (23.4 with unrounded cutoffs).
- 127 (P211): 3.7e4 -> 3.5e4 modes for L0=3.4L. 126 (P208): misleading remark on damping (van Driest gives y^2, not y^3) corrected.
- 90: "50-80 ns" vs "52-70 ns" inconsistency fixed.

## Per question
89 CLARIFIED, GLOSS+2 (effective resolution, split form)
90 FIXED (ns range), GLOSS+1 (Neumann condition)
91 CLARIFIED (diffusion rate nu/h^2, eigenvalue sign), GLOSS+1 (RK stability), eddy-viscosity ratio softened
92 CLARIFIED (notation, virtual origin, delta~theta, Limits rewritten), GLOSS+1 (momentum thickness)
93 FIXED (0.4N factor), GLOSS+2 (spectral radius, non-normality)
94 CLARIFIED (plateau explanation), GLOSS+1 (observed order)
95 CLARIFIED, GLOSS+2 (L-stability, maximum principle)
96 FIXED (balance claim), GLOSS+1 (modified wavenumber)
97 CLARIFIED (real/imag parts of upwind-3 symbol), GLOSS+2 (dealiasing, implicit LES)
98 CLARIFIED (symbols defined), GLOSS+1 (domain of dependence)
99 OK
100 CLARIFIED (removed reference to unseen source equation; uniform boundedness step), GLOSS+1 (closed graph)
101 GLOSS+1 (adjoints)
102 FIXED (amplitude wording), CLARIFIED ("as in the notes"), GLOSS+1 (Rayleigh friction), blank lines inserted
103 FIXED (see above), blank line inserted
104-107 OK (Taylor series, operator forms, numbers checked)
108 OK (compact coefficients, pivots, RHS checked)
109 OK (1% thresholds recomputed: 1.12, 0.75, 0.245)
110 GLOSS+1 (entropy-violating)
111 CLARIFIED (FTCS growth fastest near 4 points per wavelength)
112 CLARIFIED (Nyquist mode treatment stated, numbers verified)
113 GLOSS+1 (multigrid)
114 OK (Amdahl and halo numbers recomputed)
115 OK
116 OK (qualitative, already flagged)
117 OK (Rhie-Chow -h^2/4 d3p verified by hand)
118 OK (numbers verified)
119 GLOSS+1 (synthetic inflow); Coles-Fernholz values verified
120 CLARIFIED (R_ij, overbar and brackets defined)
121 CLARIFIED (spectral-bend wording, factor 50); table verified
122 OK
123 CLARIFIED/flagged (turbulence Lyapunov prefactor from memory), GLOSS+1 (Lyapunov exponent)
124 FIXED (22.96)
125 OK
126 FIXED (van Driest remark), FIG ch15_audit_wallstress (scripts/fig_audit_ch15_wallstress.py)
127 FIXED (box count)
128 CLARIFIED (removed "compliant wall" caveat), GLOSS+1 (dynamic procedure)
129 GLOSS+1 (modified equation)
130 CLARIFIED (aspect-ratio statement)
131 GLOSS+1 (wall stress/wall functions); numbers verified
132 FIG ch15_audit_nscbc (scripts/fig_audit_ch15_nscbc.py), Poinsot-Lele form flagged as from memory, symbols defined
