# a_ch36_7 log: ch36_complex_networks.tex, qa blocks 271-309 (GT18#5 ... user Q1)
Recomputed with numpy/networkx: SIR z/imax, SIRS Jacobians, Granovetter sigma_c, Borel/branching numbers, Kuramoto theory values, digraph Laplacian, non-normal chain norm (2.68e5 at t=8.9), ER final size 0.454, NB offspring extinction/shares, ordinal-network counts, BT/PageRank example, clique numbers, HK cluster counts, twisted-state windings, SIS HMF slope 2.03, BP vs MC, Chord hops, ring-of-cliques PPR.
## Substantive errors / non-reproduced numbers (first)
- 307 (JQ36#3) FIXED: star push protocol was wrong (leaf reaches hub with prob 1/n). A leaf's only neighbour is the hub (reached in round 1); then the hub informs one random leaf per round, coupon collector ~ n ln n rounds.
- 280 (GT18#14) FIXED: live-edge graph with in-degree <= 1 is not a "forest of in-trees"; it is out-trees (possibly with one directed cycle per component).
- 298 (IQ36#6) FIXED: ring-of-cliques numbers not reproducible (72%/89%, conductance 0.022/0.067, 24 nodes at alpha=0.5). Recomputed: 74%/91% own-clique mass, sweep set 18 nodes for both alpha, conductance 2/96=0.021, single clique 2/32=0.063 (volume includes the inter-clique link endpoints). Construction stated.
- 303 (IQ36#11) FIXED: clique-ring row (0.817/0.539/0.104) not reproducible; recomputed with stated construction: clustering 0.889, BP 0.632, MC 0.106 (factor 6). Other rows confirmed.
- 288 (GT18#22) CLARIFIED/FIXED scope: delay bound pi/(2 lambda_max) holds for real (symmetric) spectrum; added general complex-eigenvalue result tau_c=(pi/2-|phi|)/|lambda| (derived); spanning-tree direction made explicit; Laplacian written out (double eigenvalue 2 is defective).
- 306 (JQ36#2) FIXED: approximation of E[X_k] dropped the factor 2^{k/2}; corrected; small-n correction value 9.8 -> 9.7 (computed).
- 305 (JQ36#1) FIXED: algorithm did not say how the list is initialised (empty list); added.
- 308 (JQ36#4) FIXED: simulated 6.3 hops vs quoted 5.5 explained (hops include final successor step); max 11 vs 13 in repeat; "bound log2 N" reworded.
- 309 (user Q1) FIXED: fluid analogy (moving probe) was wrong; replaced by flux-weighted counter analogy.
- 285 (GT18#19) FIXED: vague fluid analogy replaced by the diffusion / negative-diffusivity statement that follows from the derived equation.
## Per question
271 GLOSS+2 (well-mixed, bond percolation), CLARIFIED (symbols s,i,r,beta,gamma,T defined)
272 GLOSS+1 (closing the hierarchy); numbers OK
273 OK (slope 2.03 and lambda_c 2.0e-4 reproduced)
274 OK
275 OK (all eigenvalues recomputed)
276 OK
277 GLOSS+1 (saddle-node); sigma table and sigma_c=0.1222 reproduced
278 GLOSS+1 (Lagrange inversion); numbers OK
279 OK
280 FIXED (above)
281 GLOSS+1 (left Perron eigenvector)
282 OK (HK cluster counts reproduced)
283 GLOSS+1 (martingale)
284 GLOSS+1 (cavity method); Tc=3.93, 2.885, 2.269 reproduced
285 FIXED (analogy); winding outcomes reproduced (5->3, 8->-1, 6->0 or 1)
286 GLOSS+1 (order parameter); theory values OK
287 OK
288 FIXED/CLARIFIED (above)
289 GLOSS+1 (non-normal); 2.68e5, 3.80, 0.52 reproduced
290 OK (table consistency checked: Tc from kappa, ring lambda_2 5.5e-4, lambda_N/lambda_2 = 15600)
291 OK (80.3, 26.8, 172.8 reproduced)
292 OK
293 OK (pattern counts, entropies reproduced)
294 CLARIFIED (box definition: distances < l_B)
295 OK (BT, PageRank reproduced)
296 OK (S=0.454)
297 OK
298 FIXED, GLOSS+1 (conductance)
299 OK
300 OK (not rerun)
301 OK (q and shares reproduced; Poisson share 0.39)
302 OK (not rerun)
303 FIXED, GLOSS+1 (locally tree-like)
304 OK
305 FIXED
306 FIXED
307 FIXED
308 FIXED
309 FIXED
No figures added.
Doubtful/left: 276 and 300, 302 simulation numbers (not rerun); 274 contact-process lambda_c quoted from literature; 273 Chatterjee-Durrett statement from memory (already flagged in text).
