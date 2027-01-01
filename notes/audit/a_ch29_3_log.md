# Audit log: ch29, qa blocks 83-123 (batch a_ch29_3)

No numerical errors found. All numbers recomputed (numpy/scipy): triad-generation counts 13/41/145, Burgers sin3x+sin5x modal energies, Pao-closure peaks, Pope-spectrum widths, Weierstrass slopes, random beta-model zeta_p, D(h), kappa_p, spectral/compact/central derivative errors, |sin x| rms error, binomial-cascade exponents and top-volume fractions, all tables of the LEC/PS questions.

## Substantive inconsistencies fixed (first)
- 111 (C2-Tp015-2): item (a) said T<0 "below the spectral peak", contradicting Q94 (gain at very low k). Reworded: T<0 around the peak, small opposite sign far below it.
- 95 (LEC-p1#1): "opposite of a flat equipartition spectrum" is wrong; equipartition spectrum is k^2 (flat per mode). Fixed.
- 94 (202602171132): Kraichnan "1967" for absolute equilibrium of 3D Euler changed to 1973 (as in Q96), flagged "quoted from memory".
- 123 (PS#P71): lambda_g used before being defined and "transverse microscale lambda_f^2=2 lambda_g^2" ambiguous; defined g(r), lambda_g and its relation to lambda_f explicitly.

## Per question
83 FIXED caption "compensated spectrum" -> "shell spectrum" (plotted quantity is not compensated); GLOSS+1 (shell model)
84 GLOSS+1 (Taylor frozen turbulence); numbers OK
85 OK
86 CLARIFIED GLOSS+1 (triad); counts and Burgers energies verified
87 GLOSS+1 (eddy-viscosity model)
88 OK
89 FIXED typo ("Production a Gaussian bump"); GLOSS+1 (Pao closure); closure numbers verified
90 GLOSS+1 (Ozmidov scale, N defined); Pope-width numbers verified
91 OK (figure and numbers verified)
92 OK
93 OK
94 FIXED citation year; GLOSS+1 (absolute equilibrium)
95 FIXED equipartition statement; GLOSS+1 (closure problem)
96 GLOSS+2 (Liouville's theorem, flatness)
97 OK (F(1)=21.3, 10-sigma density, skewness checked)
98 GLOSS+1 (Hoelder exponent)
99 OK (slopes 0.333 and 0.665 reproduced)
100 OK
101 OK (zeta_p, D(h), D_max=2.907 at h=0.311 reproduced)
102 OK (kappa_2,4,6 = 1.000, 2.135, 3.380 reproduced)
103 GLOSS+1 (aliasing); DFT examples verified
104 OK
105 OK
106 GLOSS+1 (Leray projector)
107 OK (error table reproduced)
108 OK (100 and 6859 pair counts verified)
109 OK
110 OK (algebra re-derived)
111 FIXED (see above)
112 OK
113 OK
114 OK
115 OK
116 OK
117 OK (She-Leveque values verified)
118 OK (flatness exponent 0.125, moments verified)
119 OK (top-volume fractions 14% and 6% verified)
120 OK
121 OK
122 OK
123 FIXED/CLARIFIED (see above)

Totals: errors/inconsistencies fixed 4 (+2 minor wording), glosses 12, figures 0.
Doubtful (not re-verified): Q87 Burgers backscatter fractions and flux ratios, Q111 Burgers T/flux numbers (random-seed simulations that cannot be reproduced exactly); Q83 GOY shell energies taken from the author's run.
