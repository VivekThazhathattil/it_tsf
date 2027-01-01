# Audit log: ch25, qa blocks 81-125 (ps-t12 ... cp-p653)

## Substantive errors / doubtful items (first)
- 87 (iq-3): the rolled-up vortex spacing b'=pi b/4 was described as the centroid of the half-wing *circulation* distribution; it is the centroid of the shed vorticity (-dGamma/dy). Fixed (numbers were right).
- 89 (iq-5): finite-segment formula was written (cos th1 - cos th2) while cos th = s/sqrt(s^2+h^2) gives cos th2 - cos th1. Angle definition made explicit and sign corrected in 4 places (derivation, infinite filament, polygon sides, summary).
- 95 (jq-3): energy velocity relative to the line was given as c_g - U (wrong sign convention); now U - c_g downstream, argument spelled out. Conclusions unchanged.
- 115 (P641): "mirror image with arrows reversed" for x<0 was wrong (arrows are mirrored, omega still points inwards in R and towards -x); also the closing remark was vague, replaced by the true statement (vortex lines perpendicular to streamlines).
- 98 (jq-6): the quoted amplification factors were not reproducible and implied a cleaner N=3/N=4 separation than a fresh run shows. Re-ran with seed 1: N=3 4..3e3, N=4 19..2e9; text rewritten honestly (statistical, not clean at six samples).
- 83 (cy-29): "derivatives amplify noise so measured components are biased upwards unless resolution reaches Kolmogorov scale" is one-sided; now states both biases (noise up, spatial averaging down).
- 90 (iq-6): "Stokes 1880: 0.1412" mis-attributed; now Stokes (120 deg crest) / Michell (0.1412), flagged as from memory.
- 86 (iq-2): hump positions lambda=L/(2n+1) presented as fact; hedged (from memory, hull dependent).
- 114 (P640): "quasi-steady because 25 m/s small compared with 58 m/s" softened (factor only 2-3).
- 94 (jq-2): symbol clash (g used for Gamma/4 pi U and gravity) renamed s; angle/sign convention of u_theta stated.

## Per question
81 GLOSS+2 (Lamb-Oseen, cavitation), CLARIFIED (symbols); numbers rechecked OK
82 GLOSS+2 (free shear layers, base-pressure coefficient); numbers rechecked OK
83 FIXED (bias statement), CLARIFIED (mode B defined), GLOSS+1 (mode B)
84 GLOSS+1 (Burgers thickness), CLARIFIED (mode B, gamma - nu beta^2 flagged as rough scaling)
85 GLOSS+2 (group velocity, stationary in ship frame); derivation rechecked OK (19.47 deg)
86 FIXED (hedge hump positions), CLARIFIED; hull-speed numbers rechecked OK
87 FIXED (centroid wording), GLOSS+2 (Kutta-Joukowski, Crow instability), CLARIFIED (Gamma_0/nu); numbers rechecked OK
88 FIXED/CLARIFIED (Kutta paragraph: edge at trailing edge, circulation adjusts), GLOSS+1 (analytic function / complex potential)
89 FIXED (angle/sign convention), CLARIFIED (r defined), GLOSS+1 (vortex filament); polygon values rechecked OK
90 FIXED (attribution), CLARIFIED (k, omega), GLOSS+1 (shoaling); table of lambda/Miche limits recomputed with scipy: OK
91 FIXED ("y-force" wording), CLARIFIED (C_L, Re definitions), GLOSS+2 (spin parameter, drag crisis); numbers rechecked OK
92 CLARIFIED (symbols), GLOSS+1 (lock-in); numbers OK
93 GLOSS+1 (added mass); OK
94 FIXED/CLARIFIED (symbol clash, sign convention)
95 FIXED (sign of energy velocity), CLARIFIED, FIG ch25_audit_capgrav (fig-audit-capgrav); roots 39.7 and 3387 m^-1, c_g/U 0.51 and 1.49 recomputed OK
96 GLOSS+1 (equipartition); numbers OK
97 CLARIFIED (omega', envelope), GLOSS+1 (wave packet); numbers OK (sigma growth, 503 s, 314 m)
98 FIXED (numerical test text), GLOSS+1 (integrable)
99 GLOSS+1 (cavitation number); numbers OK (13.2 m/s, 9.8 m/s)
100 CLARIFIED (mu, a), GLOSS+1 (potential flow); derivation rechecked OK
101 GLOSS+1 (Q-criterion); identities OK
102 GLOSS+1 (Green's function); OK
103 OK (checked Hermitian identity)
104 OK
105 OK
106 GLOSS+1 (stream function), CLARIFIED
107 OK (stream function and vorticity checked)
108 GLOSS+1 (Stokes' theorem); three circulation sums rechecked OK
109 GLOSS+1 (Levi-Civita)
110 OK (quadrature 12.566 recomputed)
111 OK
112 OK
113 OK
114 CLARIFIED (R, 0.1% agreement), softened quasi-steady remark, GLOSS+1 (gauge pressure)
115 FIXED (arrows), CLARIFIED
116 GLOSS+1 (multiply connected region)
117 OK
118 CLARIFIED (symbols, stray capital after colon); numeric check OK
119 GLOSS+1 (d'Alembert's paradox); integral of the exact derivative recomputed (~1e-12) OK
120 OK (existing figure kept)
121 CLARIFIED (removed reference to a non-existent "problem statement"), FIG ch25_audit_rankine (fig-audit-rankine); x_s=1.279, h=0.638 recomputed OK
122 GLOSS+1 (method of images); pressure and force formulas rechecked OK (-2.284)
123 OK
124 CLARIFIED (missing figure of the original problem), GLOSS+1 (Milne-Thomson circle theorem)
125 OK

## Totals
Errors/inaccuracies fixed: 10. Blocks clarified/rewritten: about 25. Glosses added: 32. Figures: 2 (scripts/fig_audit_ch25_capgrav.py -> figures/ch25_audit_capgrav.pdf; scripts/fig_audit_ch25_rankine.py -> figures/ch25_audit_rankine.pdf). No qa blocks, labels or tags changed. \glossa providecommand was already present.
Doubtful, left for user: Mode B onset Re, Crow wavelength 8.6 b', peak swirl speeds (all flagged "from memory" in text); the claim in 84 that real cross-annihilation limits streamwise vorticity is a rough scaling.
