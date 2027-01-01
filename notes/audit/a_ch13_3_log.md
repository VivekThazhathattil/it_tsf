# a_ch13_3 audit log (ch13_kolmogorov_dns.tex, questions 89-132)
Recomputed with numpy: Pope model spectrum numbers (Q114-119, 118, 120), random-vector mean, bistable runs, all worked-example arithmetic.

## Substantive errors fixed
- Q90: example flow u=U sin kx is compressible and eps=2 nu S_ij S_ij would be 2 nu (u_x)^2, not nu (u_x)^2. Replaced by the shear flow (U sin ky,0,0); results unchanged.
- Q98: solid-body rotation Q was given as Omega^2/2; correct Q=1 (angular velocity 1). Also pseudo-vector remark in Q99 fixed (they do not flip under inversion).
- Q124: block-mean rule actually first holds from block 3, not block 2 (0.114 > 3 s.e. = 0.102).
- Q115: "ratio D/Pi = 10% at k eta=0.1" was the fraction, the ratio is 12%; figure caption D(k) clashed with D(k)=2 nu k^2 E, now D_<(k).
- Q99: numerical check values replaced by an actual reproducible run (seed 1).
- Q101: broken fraction formula for Re(l) repaired.
- Q111/Q106: "destroyed 6667 times" corrected to "turns over 6667 times".

## Per question
89 FIXED (blank line, Re_lambda>~100 flagged from memory) GLOSS+1 (cascade)
90 FIXED (above), C_inf flagged from memory
91 CLARIFIED (scalar flux, isotropic relation flagged from memory, S tau estimate)
92 CLARIFIED (k, delta, b_ij defined)
93 CLARIFIED (converse stated, half-turn)
94 CLARIFIED (N, cost factor) GLOSS+1 (pseudo-spectral dealiased)
95 CLARIFIED (E defined, 0.3 value checked: model 44%) GLOSS+1 (flux)
96 CLARIFIED (u(l), dissipation spectrum sentence)
97 CLARIFIED (E, Pi, D defined)
98 FIXED (Q), GLOSS+1 (Q criterion), vortex-tube size flagged from memory
99 FIXED
100 OK
101 FIXED
102 OK (numbers checked: lambda 6e-8 m, eta 0.43 mm)
103 CLARIFIED (C)
104 OK
105 CLARIFIED (production coupling argument softened, symbols) GLOSS+1 (local in scale)
106 FIXED/CLARIFIED (4/5 law added, wording)
107 CLARIFIED (u_tau, order-of-magnitude, eps~P local equilibrium)
108 OK
109 OK
110 OK
111 CLARIFIED, GLOSS+1 (fractal dimension), zeta_6 defined
112 CLARIFIED, FIG ch13_audit_relocal (script scripts/fig_audit_ch13_relocal.py)
113 OK
114 CLARIFIED GLOSS+1 (intermittency), skewness/flatness flagged from memory
115 FIXED
116 CLARIFIED (peak wavelength vs L_eps and L11; Saffman/Batchelor flagged from memory)
117 CLARIFIED (f, k_tke, jet size and pipe scale flagged)
118 CLARIFIED GLOSS+1 (Pao closure)
119 OK (L11/L_eps 0.53/0.45/0.43 reproduced)
120 CLARIFIED (octave share of order)
121 CLARIFIED (dW; re-run 76%, 0.76)
122 CLARIFIED (symbols, stationary x-momentum)
123 OK
124 FIXED
125 OK
126 CLARIFIED (independence assumption)
127 CLARIFIED (rho, forcing statement softened, blank line)
128 OK
129 CLARIFIED (Levi-Civita)
130 OK
131 CLARIFIED (random-field value flagged as not recomputed)
132 CLARIFIED (TG transfer reason, e(k), random-field values flagged)

Totals: glosses 8, figures 1, errors fixed 7. Not recomputed: random-field numbers in Q131/Q132, LDA bias numbers in Q130, existing figures.
