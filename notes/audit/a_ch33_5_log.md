# Audit log a_ch33_5: ch33 qa blocks 201-250 (ML8#6 .. ML14#9)

## Substantive errors (fixed)
- 201+ (ML9#7, GMM): parameter totals for d=2,K=3 were "11,14,12,20"; correct (sklearn count) is 11,14,11,17 (tied covariance 3, full 9 parameters). Also BIC remark "simplest wins" corrected (spherical and tied tie).
- ML9#10 (fuzzy c-means): quoted centres/memberships were wrong (1.42/4.58, 0.76/0.24, m=4: 1.97/4.03, m=1.1: 0.92). Recomputed from several starts: m=2 centres 1.16/4.84 (u(x=0)=0.95, u(x=3)=0.5); m=4 1.08/4.92 (u(0)=0.73); m=1.1 near-hard, 1.50/5.00 or 1.00/4.50 depending on start. Text rewritten, figure added.
- ML8#17: "e^{3s} gave 0.7928" contradicted the 0.7734 sample; replaced by a verified run (0.7673 for both s and e^{3s}).
- ML8#8: "equal to the single-feature total" (0.281 vs 0.278) softened to "close to".
- ML8#11: calibration sentence about boosted trees was vague/unsupported; rewritten.
- ML9#8: log-likelihood numbers in two-coins example omit binomial coefficients; now stated. Closing "common mistake" sentence reworded.
- Verified numerically OK: ML8#6,#12,#13,#14,#16,#19,#20 (to sampling noise), ML9#1 (distances, concentration), ML9#4, #5 (algebra), #12 (ARI 0.357, RI numbers), #13, #14 (c(256)=10.25), #15 (8 pairs, 4 triples, lifts), ML10#1 (Condorcet table), #4 (0.368 values), #7 (3 rounds, alphas, Z), #8 (gains), ML14#1 (evidence -11.068, predictive), #2 (Laplace numbers, exact tail 0.029), #6 (coin Bayes factors), #9 (Gibbs ESS).
- Not re-run (seeds/data unknown, left as quoted): breast-cancer tree numbers, SVM/moons tables, ensemble experiments, DBSCAN/HDBSCAN counts, polynomial evidence tables, ML14#3/#4 numbers, ML14#7/#8 MCMC tables.

## Per question
201 ML8#6 GLOSS+2 (conditional independence, Dirichlet prior); numbers OK
202 ML8#7 GLOSS+1 (exclusive or); OK
203 ML8#8 FIXED (equal->close to), GLOSS+1 (data manifold)
204 ML8#9 GLOSS+1 (complementary slackness)
205 ML8#10 CLARIFIED (bootstrap, random subspaces defined)
206 ML8#11 FIXED (calibration), GLOSS+1 (Newton step)
207 ML8#12 OK
208 ML8#13 OK
209 ML8#14 CLARIFIED (S_B,S_W defined), GLOSS+1 (generative)
210 ML8#15 OK
211 ML8#16 OK
212 ML8#17 FIXED (e^{3s} numbers)
213 ML8#18 CLARIFIED (when to use ROC; noise of 20-positive estimate)
214 ML8#19 GLOSS+1 (proper scoring rule)
215 ML8#20 OK
216 ML9#1 GLOSS+1 (whitening); Sigma defined
217 ML9#2 CLARIFIED (ARI defined)
218 ML9#3 CLARIFIED (DTW expanded)
219 ML9#4 OK
220 ML9#5 CLARIFIED (ARI defined)
221 ML9#6 CLARIFIED (ARI defined)
222 ML9#7 FIXED (parameter counts, BIC remark)
223 ML9#8 FIXED (log-likelihood note, closing sentence), GLOSS+1 (Jensen)
224 ML9#9 GLOSS+1 (eigengap)
225 ML9#10 FIXED (example numbers), FIG ch33_fcm_membership (scripts/fig_audit_ch33_fcm.py, label ch33:fig-audit-fcm)
226 ML9#11 OK
227 ML9#12 OK
228 ML9#13 CLARIFIED (MAD), GLOSS+1 (breakdown point)
229 ML9#14 CLARIFIED (harmonic number defined)
230 ML9#15 OK
231 ML10#1 GLOSS+1 (Condorcet)
232 ML10#2 OK
233 ML10#3 CLARIFIED (out-of-fold defined)
234 ML10#4 OK
235 ML10#5 OK
236 ML10#6 OK
237 ML10#7 OK
238 ML10#8 OK
239 ML10#9 OK
240 ML10#10 OK
241 ML10#11 OK
242 ML10#12 OK
243 ML14#1 GLOSS+1 (conjugacy)
244 ML14#2 GLOSS+1 (Jacobian)
245 ML14#3 OK
246 ML14#4 OK
247 ML14#6 OK
248 ML14#7 GLOSS+1 (detailed balance)
249 ML14#8 OK
250 ML14#9 OK

Totals: substantive errors fixed 6 (2 numerical blocks wrong), glosses 14, figures 1, clarifications 9.
