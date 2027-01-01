# Audit log a_ch26_3 (ch26, qa blocks 77-114)

Substantive errors (all small): #97 wrong physical statement (upper more viscous liquid "carries most of the speed"; actually the thin less viscous lower layer takes 75% of the velocity change); #91 viscous-scaling number 50w inconsistent with the Re definition used (25w with wa/nu=Re/2); #109 "the nozzle above" referred to nothing; #94 symbol rho used for r/a clashing with density.
Numerically rechecked (OK): rain table (#81), rectangular-channel bracket and Dp (#83), pipe spin-up c1, tau99 and table (#85), Colebrook exponents (#87), bridge network (#88), alpha/beta (#94), P670 series values, Blasius f at 1.399 (#102), shear-layer shooting values (#106, #107), plus hand checks of all other formulas.

77 GLOSS+1 (Burgers thickness)
78 GLOSS+1 (Lamb--Oseen)
79 GLOSS+1 (kinematically reversible); simulation figures quoted from the original text, not rerun
80 CLARIFIED (effective width is an integral, not an average)
81 OK
82 OK
83 GLOSS+1 (hydraulic Ohm's law)
84 CLARIFIED (why KC is 1e-3 of d^2) ; GLOSS+1 (superficial velocity)
85 OK
86 GLOSS+1 (Peclet number); CLARIFIED (50 um object is a radius)
87 GLOSS+1 (Darcy friction factor)
88 OK
89 OK
90 GLOSS+1 (Hele-Shaw cells)
91 FIXED (50w -> 25w, convention stated); GLOSS+1 (Dean vortices)
92 GLOSS+1 (bulk temperature)
93 OK
94 FIXED (rho -> xi symbol clash)
95 GLOSS+1 (irrotational flow)
96 OK
97 FIXED (viscosity/velocity-drop statement)
98 GLOSS+1 (Stokeslet)
99 GLOSS+1 (Stokes' paradox)
100 OK
101 OK
102 OK
103 OK
104 CLARIFIED (scaling remark)
105 GLOSS+2 (point bar, thalweg)
106 OK
107 OK
108 GLOSS+1 (strain-rate components)
109 FIXED (undefined "nozzle above"); GLOSS+1 (vena contracta)
110 OK
111 OK
112 OK
113 GLOSS+1 (fully developed)
114 GLOSS+1 (stretching term)

Totals: 4 errors fixed, 4 clarified, 19 glosses, 0 figures.
