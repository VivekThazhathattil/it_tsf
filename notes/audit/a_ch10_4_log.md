# a_ch10_4 audit log (ch10, questions 139-183)
Numbers recomputed (numpy/scipy): Gaussian/sech^2 I2, I1 and max difference (0.049 at eta=1.9), tanh/erf theta and 10-90 thicknesses and max difference (0.018), variance ratios for rho=(1+t)^-alpha, quadrant Monte Carlo (0.1667, 0.3335), E1/E2 table, Q1938 profile ratios, jet/wake examples. All agree with the text.
## Substantive errors found
- Q175 (Q1921) and Q176 (Q1924): thin-wake equation had the wrong sign of the Reynolds-stress term (U_inf dU_d/dx = -d<uv>/dy); correct is +d<uv>/dy (from U=U_inf-U_d). In Q1924 the closure was also written with the wrong sign (-<uv>=nu_T dU_d/dy); corrected to the equivalent <uv>=nu_T dU_d/dy. Scalings unaffected.
- Q171 (Q1916): U_s/U_0 = 1.63(theta/x)^{-1/2} had the wrong exponent sign (should be +1/2); the numbers were already right.
- Q140 (P109): claim that the i=1,3 components are "trivially satisfied" was wrong: they give d<uv>/dy=0, d<vw>/dy=0 (stresses constant, hence zero, in the irrotational region). Fixed; also first/second equality explanation.
- Q161 (Q1894): "M=4/3 U_c^2 b exactly for sech^2" holds only if b is the length in sech^2(y/b), not the half-width (then 1.513). Clarified.
- Q152 (Q1766): claim that incompressibility forces a negative lobe was unsupported; replaced by the correct isotropic relation g=f+r f'/2, int g=L/2.
- Q155 (Q1803): TKE budget "with convection included" was ambiguous; now U_j d_j k = P - eps + T explicitly.
## Per question
139 CLARIFIED + GLOSS+1 (gradient-diffusion model, turbulent Prandtl number). Maths verified.
140 FIXED (see above). 
141 GLOSS+1 (local isotropy). Numbers verified.
142 GLOSS+1 (ejections and sweeps). MC checked.
143 OK. 144 OK (numbers verified). 145 OK. 146 OK (ellipse algebra and semi-axes verified).
147 CLARIFIED (dimensional remark rewritten; blank line before Check / What to remember).
148 GLOSS+1 (flatness/skewness).
149 CLARIFIED (stress vs force) + GLOSS+1 (Boussinesq closure).
150 CLARIFIED (c_p stated). Identities and example verified.
151 CLARIFIED (which epsilon: pseudo-dissipation). Wall values (eps+ ~0.17, P+ peak 0.25 at y+~12) match standard channel DNS, quoted from memory.
152 FIXED + FIG ch10_audit_fg (f, g, Taylor microscale).
153 OK. 
154 CLARIFIED, GLOSS+1 (anomalous exponents; zeta_6~1.8 flagged from memory), softened "strongest near walls".
155 FIXED (budget wording).
156 OK.
157 CLARIFIED (VLSM lengths flagged from memory). Variance numbers verified.
158 GLOSS+1 (phase averaging). Numbers verified.
159 OK.
160 FIG ch10_audit_growth (log-log slopes). Exponents verified.
161 FIXED (Bickley factor); jet-region figure not added (an existing figure of the plane jet is in another question).
162 FIG ch10_audit_jetprofiles. Numbers verified.
163 OK (verified). 164 CLARIFIED (sign convention sentence); ODE and solution re-derived by hand.
165 OK (n_app numbers verified). 166 OK. 167 OK (max of F f = 0.437, production 4K/27 verified).
168 CLARIFIED (tanh slope; undefined symbol a removed); table verified.
169 CLARIFIED (epsilon is not dissipation; literature value flagged from memory; "Correction" paragraph reworded as a check).
170 CLARIFIED (heuristic flagged; Dimotakis sign from memory). Edge balances re-derived.
171 FIXED (exponent sign), constants flagged as literature values. Table exponents verified.
172 OK (stability factors, U_c, ratios verified; M_c numbers flagged "typical" by author).
173 GLOSS+1 (mixing transition).
174 FIG ch10_audit_wakeregions.
175 FIXED (sign; scaling argument rewritten clearly). 176 FIXED (sign). 
177 OK (numbers verified). 178 CLARIFIED (U_v defined). 179 OK (verified). 180 OK (Q1938 ratios verified).
181 CLARIFIED (caveat on co-flow estimate; Ricou-Spalding 0.32 and Craya-Curtet remain "from memory"). 
182 GLOSS+1 (Coanda effect).
183 CLARIFIED (orientation and sign of Delta U).
## Totals
Errors fixed: 7 (sign x3, exponent sign x1, "trivially satisfied", Bickley factor, lobe claim, budget wording counted separately: 8). Glosses 11. Figures 4 (ch10_audit_fg, ch10_audit_growth, ch10_audit_jetprofiles, ch10_audit_wakeregions; scripts scripts/fig_audit_ch10_*.py).
