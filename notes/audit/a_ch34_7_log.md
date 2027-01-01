# Audit log a_ch34_7: ch34 qa blocks 295-343 (ML17#2 ... JQ34#1)
## Substantive errors (fixed)
- ML17#11 (AP): 11-point AP was 0.679; recomputed 0.695 (5 pts at 1, 2 at 0.75, 2 at 0.571, /11). Also COCO described as "all-point area" -> COCO uses 101-point sampling (flagged from memory); a TP with IoU 0.6 counts at 3 of 10 thresholds (0.5,0.55,0.6), not 2.
- ML18#2 (GAT): common-neighbour set {0,1,2,3,7,13} and the listed rankings contained non-neighbours (5,6,8,4); recomputed with networkx on the karate graph (common neighbours incl. self-loops {0,1,2,3,7,13,17,19,21}); new rankings for GAT (identical for both queries) and GATv2 (different).
- ML18#3 (barbell): R=1.25 and influence 0.034-0.037 were labelled "far ends"/node 16, but they are for clique node 0 vs the bridge node; far ends have R=2.5 and influence 0.0005-0.012. Text corrected.
- ML17#2: "nine tenths of the structure gone" -> variance drops by 86% (reproduced 0.246 -> 0.0347; energy 32%).
- IQ34#7: separable-conv "channel mixing only on output channel" was wrong (pointwise weight depends on input and output channel); reworded.
- IQ34#8: "larger beta_2 ... 0.95" contradictory (0.95 is smaller than 0.999); fixed.
- IQ34#9: limit Pr[pi>1/2] at rho=0.1 is 0.736 (was 0.73).
- IQ34#11: parameter share 8% -> 7.5% of total (8.1% of layer params).
- IQ34#13: anomaly norm 18.2 -> about 19 (chi_3 mean 19.1), normal 3.6 -> 3.5 (simulated).
- JQ34#1: float16 mask -1e4 "two masks" -> several masks (2e4 is still representable).
## Per question (order in file)
295 ML17#2 FIXED, GLOSS+1 (Nyquist component)
296 ML17#3 OK
297 ML17#4 OK (Sobel ramp factor checked)
298 ML17#5 OK (line normal form, rho=-8.94 checked)
299 ML17#6 OK
300 ML17#7 OK (receptive fields 7, 36, 31 and all parameter counts recomputed)
301 ML17#8 OK, GLOSS+1 (steepest ascent in l_inf ball)
302 ML17#9 OK (anchors 17100, 7x7x30 checked)
303 ML17#10 OK (IoUs recomputed)
304 ML17#11 FIXED (see above)
305 ML17#12 OK (PQ 0.544)
306 ML17#13 OK (IoU 0.532, Dice 0.694, accuracy checked)
307 ML17#14 OK (guided-density table recomputed numerically)
308 ML17#15 CLARIFIED (brightness wording), GLOSS+1 (aperture problem)
309 ML17#16 OK
310 ML17#17 OK (params, tokens, alias checked)
311 ML17#18 OK
312 ML17#19 OK
313 ML17#20 OK (RANSAC K 17 and 566 checked)
314 ML18#1 GLOSS+1 (renormalisation trick); lambda_max 1.692 verified
315 ML18#2 FIXED (see above)
316 ML18#3 FIXED (see above); tree formula verified analytically
317 ML18#4 OK (rollout errors 0.40% and 1.98% reproduced)
318 ML18#5 OK
319 ML18#6 OK
320 ML18#7 OK (WL counts consistent with 3 iterations from degree colours)
321 ML18#8 OK
322 ML18#9 OK
323 ML18#10 OK
324 ML18#11 OK
325 ML18#12 OK
326 IQ34#1 OK
327 IQ34#2 CLARIFIED (aux loss example assumes P_e=f_e); params recomputed
328 IQ34#3 OK (scaling-law numbers reproduced)
329 IQ34#4 OK
330 IQ34#5 OK
331 IQ34#6 OK
332 IQ34#7 FIXED
333 IQ34#8 FIXED
334 IQ34#9 FIXED (minor)
335 IQ34#10 OK, GLOSS+1 (memory-bound)
336 IQ34#11 FIXED (minor)
337 IQ34#12 OK
338 IQ34#13 FIXED (minor)
339 IQ34#14 OK
340 IQ34#15 OK
341 IQ34#16 OK
342 IQ34#17 OK
343 JQ34#1 FIXED (minor)
Figures: none. \providecommand{\glossa} already present.
Doubtful: ML17#16 / ML18#8 / ML18#12 / ML18#11 experiment numbers not re-run (taken from the author's runs); ML18#2 rankings depend on a random draw (recomputed, seed 0).
