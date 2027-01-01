# a_ch36_6 audit log: ch36, qa blocks 226-270 (GT13#7 ... GT18#4)

## Substantive errors (listed first)
- Karate club numbers: networkx's karate_club_graph carries Zachary tie-strength weights, so Q=0.391 (factions), 0.4449 (Louvain), beta1=17.109, lambda2=1.187, linkage-table Q, walktrap distances, R(t), z-score, consensus counts were all for the WEIGHTED graph although text says unweighted 78 links. Recomputed for the unweighted graph: factions Q=0.3582, Louvain best 0.4198 (sizes 12,11,6,5), B-matrix beta1=4.977 (Q=0.3715, 16/18 split, 1 node from factions), Fiedler lambda2=0.4685 (19/15 split, Q=0.3600, NOT identical to the B split as claimed), z-score 7.4 (null 0.2997+-0.0161), etc. Fixed in 234, 236, 237, 238, 241, 243, 244, 251, 252.
- 234 (GT14#1): nodes 10 and 31 do not have MORE links outside; they have equal (1 vs 1, 2 vs 2). Fixed.
- Fig ch36_gt_comm: panel (b) used the weighted karate graph; regenerated with scripts/fig_audit_ch36_gt_comm.py (old PDF kept as figures/ch36_gt_comm_weighted_karate_old.pdf); panel (a) reproduces the quoted NMI values.
- 255 (GT17#1): a ring was cited as a network with R close to 1/2; false (a ring fragments after two removals). Replaced by a complete graph.
- 242 (GT14#9): the quoted undirected Q=0.3571 is for the simple graph with reciprocal arcs merged; explanation of the difference rewritten (A+A^T version gives 0.3889 again).
- 264 (GT17#9): jump value at p_c quoted as 0.34, recomputed 0.32.
- 228 (GT13#9): literal "\dots" exponent in the text replaced by t^{2b/(1-b)}.
- 252 (GT16#10): name typo Yaliraman -> Yaliraki.

## Per question (number = order of \begin{qa} in file)
226 CLARIFIED + GLOSS+1 (implicit preferential attachment); formulas and table verified (exact tail fractions).
227 CLARIFIED (moments defined); roots 3.27/2.15/1.61 verified.
228 FIXED (\dots); beta, gamma, mean degree verified.
229 OK (naive beta 0.439/0.324/0.098 and gamma verified; sims not rerun).
230 CLARIFIED (Moore-Ghoshal-Newman flagged "from memory"); algebra verified, sims not rerun.
231 OK (algebra verified).
232 OK (clustering formula values verified).
233 OK (p-value boundary remark correct; sims not rerun).
234 FIXED (karate Q, strong/weak statement) + CLARIFIED (Q, Louvain, weighted-graph caveat).
235 OK (ratio cut 1.294/1.030, normalised cut 0.282/1.006, KL cut 10 verified).
236 FIXED (table Q values unweighted) + GLOSS+1 (dendrogram) + CLARIFIED (NMI).
237 FIXED (degeneracy numbers, z-score).
238 FIXED (beta1, Q, Fiedler claim).
239 GLOSS+1 (Fiedler vector); all example numbers verified.
240 OK (Q values 0.3123/0.4058/0.5745 verified).
241 FIXED (500-run counts).
242 FIXED/CLARIFIED (see above); Q_d=0.3889 verified; map-equation description lengths not rerun.
243 FIXED (distances, walktrap results via igraph); spectral derivation verified.
244 FIXED (R(t) table, R(1)); gamma medians and ring threshold verified; FIG ch36_gt_comm regenerated.
245 OK (simulation not rerun).
246 OK (link-community similarities verified).
247 OK (Les Miserables numbers all verified).
248 OK (signed example all values verified).
249 FIXED (z, NMI, consensus counts).
250 OK (NMI 0.4787, ARI 0.3243, bias table verified).
251 FIXED (karate Q values).
252 OK (r(t) table, eigenvalues verified); name typo fixed.
253 OK (not rerun; formulas checked).
254 OK (path MERW numbers verified).
255 FIXED (ring example).
256 OK (not rerun).
257 GLOSS+1 (Molloy-Reed); table of left-hand side values verified.
258 OK.
259 OK (u, S values verified).
260 OK (mean-field exponents, 2D exponents verified).
261 OK (counterexamples checked).
262 OK (Motter-Lai table not rerun).
263 FIXED (0.34 -> 0.32) + GLOSS+1 (discontinuous transition); p_c k=2.456 and P_inf values verified.
264 OK (table not rerun).
265 OK (Pi ~ S^2 consistent; sims not rerun).
266 OK (lambda1 ratios consistent; sims not rerun).
267 OK (path-6 eigenvalues and Euler factors verified).
268 OK (star eigenvalues verified).
269 OK (ratios 2.7, 20%, 12% verified).
270 OK (3.3 factor, T=0.101 verified).
