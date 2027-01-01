# Audit log ch25, qa blocks 171-200 (Q1569 ... interview AQ2D#6)
Numbers recomputed (numpy/scipy): Burgers pressure integral 2 ln2, 0.871 ratio, 0.44 Pa; Rankine energy 0.3864; ring speeds 11.0/8.7/7.4 cm/s; f at 45N and PV numbers; Lamb-Oseen deficit 0.0878; r_max=0.501; horseshoe downwash and elliptic comparison; tanh Rayleigh values (known literature, not re-solved).

## Substantive errors / doubtful claims
- 175 (Q1582): "downwash diverges logarithmically at the tips" is wrong; on the span line w=Gamma b/(pi(b^2-4y^2)), a 1/distance divergence. FIXED.
- 177 (Q1587): "rotational kinetic energy per volume ∝ omega^2" is really enstrophy. FIXED.
- 192 (Q1614): claim that slug model "overestimates" Gamma is unverified/likely opposite; softened to "quoted from memory, measured values somewhat larger".
- 174 (Q1574): Constantin-Iyer statement imprecise; flagged "from memory", martingale wording.
- 173 (Q1572): Gamma_s used but undefined. FIXED.
- 188 (Q1609): sign convention of omega vs sheet-strength inconsistent with 186; clarified.
- 198 (Q1621): synthetic-jet at formation number claim softened ("from memory").

## Per question
171 GLOSS+1 (baroclinic torque); math checked OK
172 GLOSS+1 (vector area); derivation checked OK
173 FIXED (Gamma_s defined), GLOSS+2 (Kutta condition, Ekman layer); numbers OK
174 CLARIFIED (lambda, omega_a in Ertel), FIXED (Constantin-Iyer flagged), GLOSS+2 (Holder, one-form)
175 FIXED (tip divergence), CLARIFIED (alpha_i, U, D_i; trailing vorticity sentence), GLOSS+1 (control points)
176 CLARIFIED (energy symbols), GLOSS+1 (local induction approximation)
177 FIXED (enstrophy), GLOSS+1 (enstrophy)
178 CLARIFIED (AR, C_Di, core remark), GLOSS+1 (Crow instability)
179 OK
180 OK (numbers verified)
181 GLOSS+1 (Green's function)
182 OK
183 FIXED (DNS claim flagged from memory), GLOSS+1 (cyclostrophic balance)
184 OK
185 CLARIFIED (integral 2 ln2 derivation), GLOSS+1 (cyclostrophic balance); numbers OK
186 OK (sign/orientation verified)
187 GLOSS+1 (principal value)
188 CLARIFIED (sign convention); Rayleigh numbers consistent with literature
189 OK
190 FIXED (filament does not undergo KH roll-up; codimension wording)
191 OK
192 FIXED (slug-model remark softened), GLOSS+1 (slug flow)
193 GLOSS+1 (binormal); derivation verified
194 GLOSS+1 (impulse)
195 CLARIFIED, GLOSS+1 (pinch-off)
196 CLARIFIED (strain-field sentence), GLOSS+1 (Widnall instability)
197 CLARIFIED (Widnall reference)
198 FIXED (synthetic-jet claim softened), GLOSS+1 (overpressure/added-mass)
199 CLARIFIED (a/R caveat; numbers verified), GLOSS+1 (Hill's vortex)
200 CLARIFIED (Q>0 iff u u'>0 exactly; closed form 0.0878)
No figures added.
