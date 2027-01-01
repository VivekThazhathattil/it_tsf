# Audit log a_ch33_6: ch33 qa blocks 251-300 (ML14#10 ... ML15#19)
Numbers recomputed (numpy/scipy): leapfrog energy errors, reverse/forward KL of Gaussian fits to bimodal target, GP log-evidences, alarm-network posteriors and I(B;E|A), 4x4 Ising lnZ/magnetisation/correlation, path-graph precision/covariance, EI checks, Newton errors, BFGS example, GOE positivity n=2,3,4, float variance, SH/Hyperband budgets, airline ACF, CUSUM Siegmund formulas, local-level Kalman gain, credible-interval coverage, VAR impulse response. All agree with the text except the items below.

## Substantive errors (fixed)
- ML20#17: number of equivalent minima for h=50 was 3.4e82; correct h! 2^h = 3.4e79.
- ML20#3: looseness of the O(1/k) bound quoted as factors 34-92; actual ratios 3.1/0.092, 0.31/0.015, 0.031/3.4e-4 = 34, 21, 91 -> now "21-91".
- ML14#16: coverage 0.795 at mu=1 -> exact value 0.80 (0.991, 0.981, 0.17 confirmed).
- ML20#10: hinge subdifferential at yz=1 written [-y,0], wrong for y=-1; now conv{0,-y}.
- ML15#6: garbled weakness list of classical decomposition (missing verb) rewritten.

## Per question (order number: block)
251 ML14#10: GLOSS+2 (symplectic, ESS; ESS was used undefined)
252 ML14#11: GLOSS+1 (mean field)
253 ML14#12: OK
254 ML14#13: GLOSS+1 (evidence/marginal likelihood)
255 ML14#14: GLOSS+1 (Gram matrix)
256 ML14#15: CLARIFIED (epistemic "121^2" meant sd 121)
257 ML14#16: FIXED (0.795 -> 0.80)
258 ML14#17: OK
259 ML14#18: GLOSS+1 (d-separation)
260 ML14#19: GLOSS+1 (partition function)
261 ML20#1: OK
262 ML20#2: OK
263 ML20#3: FIXED (bound looseness 21-91)
264 ML20#4: OK
265 ML20#5: OK
266 ML20#6: OK
267 ML20#7: GLOSS+1 (Krylov space)
268 ML20#8: OK
269 ML20#9: OK
270 ML20#10: FIXED (hinge subdifferential)
271 ML20#11: GLOSS+1 (complementary slackness)
272 ML20#12: OK
273 ML20#13: OK
274 ML20#14: GLOSS+1 (central path)
275 ML20#15: OK
276 ML20#16: OK
277 ML20#17: FIXED (3.4e82 -> 3.4e79)
278 ML20#19: OK
279 ML20#21: OK
280 ML20#22: OK
281 ML20#23: OK
282 ML15#1: OK
283 ML15#2: OK
284 ML15#3: GLOSS+1 (root on the unit circle)
285 ML15#4: OK
286 ML15#5: CLARIFIED (why pre-whitened peak equals raw peak 0.86; noise variance ~9% of x variance)
287 ML15#6: FIXED (garbled sentence)
288 ML15#7: GLOSS+1 (spectral kernel / leakage)
289 ML15#8: OK
290 ML15#9: OK
291 ML15#10: OK
292 ML15#11: OK
293 ML15#12: OK
294 ML15#13: OK
295 ML15#14: GLOSS+1 (innovation)
296 ML15#15: OK
297 ML15#16: OK
298 ML15#17: OK
299 ML15#18: OK
300 ML15#19: OK

Totals: 5 errors fixed, 2 clarified, 13 glosses, 0 figures.
Not re-run (simulation numbers quoted as in the text, only structural/analytic parts checked): HMC 50-d test, ABC/IS runs, ensemble networks, conformal, DF quantiles, Rosenbrock scipy iteration counts, HMM/CUSUM/PELT simulations, forecasting experiments.
