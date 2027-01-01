# Audit log a_ch32_5: ch32, qa blocks 189-235 (rbf-62 ... ai2d-1)
Numbers re-computed (numpy/scipy): iq-2 (advection-diffusion errors), ml-22-11 / cy-27 (POD mode counts, overlaps), wk-33 (Hilbert errors), gm-1 (Burgers Fourier/POD projection errors and energy fractions), plus hand checks of rbf-62 orders, filter factors, Amdahl/Gustafson, particle response, Pitot, periodic correlation, hot-wire, Kolmogorov scales. All agreed.

## Substantive errors / corrections first
- 189-ish gm-1: "degrades by a factor of 20 to 160" contradicted the text's own r=10 numbers (0.006 vs 1e-6, factor ~6000): FIXED to "20 to several thousand".
- ml-22-18 (PDE-FIND): library description "{1,u,u^2} x {1,d_x,...} minus duplicate constant" gave 11 or 12 terms inconsistently and did not match u^p d_x^q u: FIXED to the 12 columns u^p d_x^q u.
- iq-1 (Pitot): "corrections of +M^2/8, +TI^2/2" ambiguous in sign: FIXED to say the formula over-estimates and the effects must be subtracted.
- iq-5 (PIV seeding): 10 um oil droplets (St=0.23) called "marginal" while the guideline is St<0.1: FIXED.
- ai2d-1 (c): "sub-micron wires with l~30 um give l+<=20" was wrong (30 um = 23 wall units); wire averages spanwise, not streamwise: FIXED (l<=26 um), hedged as from memory.
- rbf-65: "full strength = 1 at Nyquist" was wrong/confusing (filter gain is 0 there): FIXED; Gustafsson parabolic claim marked as quoted from memory.
- ml-22-14: reason for spread underestimation ("update shrinks spread") not correct for the perturbed-observation EnKF: FIXED (sampling and model error).
- cy-10: "real Floquet multipliers" made precise (modes A and B, defined).
- jq-3: stray colon in text removed.

## Per question (index = order of \begin{qa} in file)
189 rbf-62 GLOSS+1 (unisolvence), orders table verified
190 rbf-63 OK (numbers verified by arithmetic)
191 rbf-64 OK (flop counts verified)
192 rbf-65 FIXED + GLOSS+1 (hyperviscous)
193 rbf-66 OK
194 wk-19 GLOSS+1 (mutual information); numbers consistent
195 wk-33 OK (Hilbert errors recomputed)
196 cy-10 CLARIFIED
197 cy-27 OK (mode counts recomputed)
198 cy-26 OK
199 gm-1 FIXED (factor), Burgers table and energy fractions recomputed
200 gm-3 OK (references from memory already flagged)
201 gm-4 OK (0.095 Re^0.67 = 35.8 verified)
202 kp-1 OK
203 kp-2 OK (derivations checked by hand)
204 ml-22-11 OK
205 ml-22-12 GLOSS+1 (realizability)
206 ml-22-13 OK
207 ml-22-14 FIXED
208 ml-22-15 OK
209 ml-22-16 OK
210 ml-22-17 OK
211 ml-22-18 FIXED
212 iq-1 FIXED
213 iq-2 OK (recomputed)
214 iq-3 OK
215 iq-4 OK
216 iq-5 FIXED
217 iq-6 OK
218 iq-7 OK
219 iq-8 OK
220 jq-1 GLOSS+1 (Germano identity)
221 jq-2 OK
222 jq-3 FIXED (typo)
223 jq-4 OK
224 jq-5 GLOSS+1 (block resampling)
225 jq-6 OK
226 jq-7 GLOSS+1 (nudging)
227 jq-8 OK
228 jq-9 OK
229 cp-q1749 OK
230 cp-q1774 OK
231 cp-q1782 OK
232 cp-q1872 OK
233 cp-q1950 OK
234 cp-q2024 OK
235 ai2d-1 FIXED
Also GLOSS+1 in kp-2 (infinitesimal generator), counted in block 203. No figures added.
