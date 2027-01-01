# Audit log a_ch34_5 (ch34, qa blocks 197-245: ML12#22..#27, ML19#1..#22, ML13#1..#21)
## Substantive errors (fixed)
- 230 (ML13#6): grid check used ||V1-V0||=10, but the quoted a-priori bounds (70.2, 46.1, 27.2, 9.5, 1.15) correspond to 7.8; text corrected to 7.8 (recomputed 0.9^k/0.1*7.8).
- 239 (ML13#15): Baird table, ||w|| at sweep 0 is 10.34 (10.5 is after one sweep); changed to 10.3 (recomputed; sweeps 10/100/1000 reproduce 14.0/187/7.3e8).
- 202 (ML12#27): "all but 1% of energy" contradicted "relative norm error <1%"; reworded (table recomputed, matches).
- 215 (ML19#13): K=256 k-means MSE 0.0122 is a training error with ~20 pts/cell; independent rerun 0.0156; caveat added.
- 218 (ML19#16): prior precision called lambda_0 but estimate used lambda; unified.
- 209 (ML19#7): "boltzmann" -> "Boltzmann" (typo).
## Per question
197 GLOSS+1 (ELBO); numbers recomputed (score est sd 5.48, var ratio 7.5): OK
198 GLOSS+1 (Wasserstein-1), CLARIFIED (sigmoid/logit)
199 GLOSS+1 (bootstrapping); factors 0.364/2.69/107 recomputed OK
200 GLOSS+1 (condition number); kappa, 7.2e6 iterations OK
201 GLOSS+1 (aliasing); OK
202 FIXED (see above), GLOSS+1 (Kolmogorov width); table recomputed
203 GLOSS+1 (naive Bayes); LDA algebra OK, experiment table not rerun (quoted)
204 GLOSS+1 (dequantisation); density numbers OK
205 GLOSS+1 (teacher forcing); OK
206 OK (temperature table recomputed: entropies 0.66/1.48/2.16 bits, kept mass 0.867, 0.953)
207 GLOSS+1 (amortisation gap); KL/ELBO values OK
208 OK (growth 1.6446, 0.608 recomputed analytically)
209 FIXED (typo)
210 OK
211 GLOSS+1 (ancestral sampling); DDIM variances recomputed 2.86/3.75 OK, alpha_bar_T=4.0e-5 OK
212 OK
213 CLARIFIED (which mode has which weight)
214 OK (C values, exponents OK)
215 FIXED/CLARIFIED, GLOSS+1 (straight-through)
216 OK (CLIP numbers not rerun, quoted)
217 OK (table recomputed)
218 FIXED (notation), CLARIFIED (MAP)
219 OK
220 OK (collapse factors recomputed analytically)
221 OK (Good-Turing sim reproduced 0.333 vs 0.336)
222 OK
223 OK (Clopper-Pearson, 1067 comparisons OK)
224 OK
225 OK (horizons 44/458/4603)
226 GLOSS+1 (Neumann series); V=(5.0858,3.9938,0) reproduced
227 OK (tiger numbers OK)
228 OK
229 OK
230 FIXED (see above)
231 OK (first/every-visit expectations derived analytically: -0.5 and -1)
232 OK
233 OK
234 OK (E[max of 10 N(0,1)]=1.5388)
235 OK (UCB proof sums check; simulation numbers quoted)
236 OK
237 GLOSS+1 (importance weights); E[rho^2]=1.64^T OK
238 OK
239 FIXED (see above); eigenvalues of M and on-policy 9.06 reproduced
240 OK
241 OK (variances re-simulated within sampling noise of 4e4 samples, heavy tailed)
242 OK
243 OK
244 OK
245 OK (DPG vs finite differences reproduced to 8 digits)
## Figures: none added. Glosses: 14. Not re-run (quoted): ML19#1 table, ML19#14 CLIP loss, ML19#18, ML13#7-#13 simulations, ML13#17 baseline numbers.
