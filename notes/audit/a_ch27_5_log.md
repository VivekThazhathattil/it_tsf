# a_ch27_5 audit log (ch27, questions 173-214; CY#59 ... user Q4)
Numbers recomputed (python): logistic-map multipliers, tanh/broken-line growth rates, SH/Eckhaus bands, hexagon amplitudes, Darcy and Rayleigh-Benard neutral curves, Galerkin (1,2,3 terms: 1749.98/1708.55/1707.76 reproduced), Gaster model (exact vs approximate k_i reproduced), Ginzburg-Landau and BiGlobal 1-D eigenvalues (0.450, -0.35, 0.35, 1.85 reproduced), imperfect pitchfork roots, Ma/Ra numbers. \glossa already present in chapter. No figures added.
## Substantive errors fixed
- 185 (IQ27#5): title said wind speed "much lower" than the shedding resonance speed; quasi-steady galloping needs it much higher (text and example already assume that). Fixed.
- 184 (IQ27#4): parcel argument said heat leaks "in" from colder surroundings; the displaced (warmer) parcel loses heat to the colder surroundings. Fixed.
- 205 (cp-q1910): k_nu/k_n = Re_delta/2 = 1700 was wrong; k_nu/k_n = Re_delta/4 = 830. Damping ratio 1.3e-3 -> 1.2e-3.
- 196 (JQ27#8): susceptibility dA/dh written 1/(r-3A^2) (wrong sign); correct 1/(3A^2-r).
- 183 (IQ27#3): "nu'>g/2" for the competition coefficient was wrong; rolls are stable only if nu'>g (consistent with threshold c^2 g/(nu'-g)^2). "Rayleigh's experiment" corrected to Benard's.
- 186 (IQ27#6): sign convention for RT acceleration (g "points from light to heavy") described the stable case; clarified as acceleration of the interface, effective gravity from heavy to light.
- 189 (JQ27#1): "growth requires c_r=0" misstated; replaced by the antisymmetry argument.
- 190 (JQ27#2): "v amplitude grows 26-fold but energy only 26-fold" was confusing (v energy 676-fold); rewritten.
- 193 (JQ27#5): Ra_z transition range sentence muddled (it quoted Gr range as Ra range); fixed and flagged from memory.
- 197 (JQ27#9): chaotic-shedding Re "of order 10^3" softened to "a few hundred and beyond, from memory".
- 204 (cp-q1682): Rm used eta (already radius ratio); now eta_m. 214: saturation formula with "Re ell" for complex coefficient replaced by sqrt(sigma/ell).
## Per question (by order)
173 OK (CY59; all numbers verified)
174 GLOSS+1 (e-folding number); N=0.38 sqrt(Re) values verified
175 GLOSS+1 (Floquet theory); logistic 2-cycle values/multiplier verified
176 OK
177 OK
178 GLOSS+1 (Hilbert envelope); Rayleigh CoV 0.523 verified
179 FIXED/softened ("within ~1D" flagged from memory)
180 GLOSS+2 (multiplier, triads); triad count 3K^2+3K+1 verified
181 GLOSS+2 (supercritical pitchfork, Eckhaus band); bands, A(1)=0.36515 verified
182 CLARIFIED (mu, z-hat defined), GLOSS+1 (Darcy's law); Ra=4pi^2, dT_c=10 K verified
183 FIXED (nu'>g, Benard), GLOSS+1 (subcritical); amplitudes verified
184 FIXED (heat leaks out), GLOSS+1 (double-diffusive); width 9.2 mm verified
185 FIXED (title), GLOSS+1 (quasi-steady); U_g=4.2 m/s verified
186 FIXED/CLARIFIED (RT sign convention), GLOSS+1 (baroclinic torque); A=0.669, rate 21 m/s verified
187 CLARIFIED (surface-tension sentence), GLOSS+1 (continuous dependence)
188 CLARIFIED, GLOSS+1 (group velocity); exact-vs-Gaster numbers verified
189 FIXED (c_r wording), GLOSS+1 (kink); c^2, sigma_max=0.2012, cutoff 0.639 verified
190 FIXED (v amplitude vs energy), GLOSS+1 (non-normality)
191 CLARIFIED (added comparison relative to critical values: d about 9 mm); Ra=98, Ma=632 verified
192 GLOSS+1 (Galerkin); 1749.98/1708.55/1707.76 and R=Ra/16 verified
193 FIXED (Ra range sentence), GLOSS+1 (Grashof number); z_c=0.32 m verified
194 CLARIFIED (Re definition, non-normal growth wording)
195 GLOSS+1 (lift-up)
196 FIXED (susceptibility sign), GLOSS+1 (fold); roots verified
197 CLARIFIED, FIXED (chaotic range softened), GLOSS+1 (Hopf bifurcation)
198 GLOSS+1 (convective/absolute)
199 GLOSS+1 (non-reciprocal); all Re values verified
200 CLARIFIED (strain statement), GLOSS+1 (Rayleigh's criterion)
201 OK
202 GLOSS+1 (epicyclic); kappa^2=-4/3 Omega_i^2 verified
203 GLOSS+1 (Rayleigh inflection criterion)
204 FIXED (eta_m), flagged Rm figure from memory
205 FIXED (ratio 830, damping 1.2e-3); growth rate 0.1897 and k_n=400 verified (values near kh=0.9, 0.99 are quoted from the earlier run; my collocation was not converged there, left as is)
206 GLOSS+1 (inflectional); Poiseuille c verified
207 GLOSS+1 (Briggs-Bers pinch); k=1.086-0.398i and omega_0,i=-2 verified
208 GLOSS+1 (lift-up); 8% streak example verified
209 GLOSS+1 (secondary instability); Re_x=9.1e4 verified
210 GLOSS+1 (non-normal); 6% change verified
211 GLOSS+1 (adjoint); GL eigenvalue 0.450, x=+-7.1, wavemaker -0.1 reproduced
212 GLOSS+1 (limit cycle)
213 GLOSS+1 (BiGlobal); 1-D model eigenvalues -0.35, 0.35, 1.85 reproduced
214 FIXED (saturation formula), GLOSS+1 (Stuart-Landau)
