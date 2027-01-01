# Audit log a_ch36_5: ch36_complex_networks.tex, qa 181-225 (GT9#2 ... GT13#6)
Numbers recomputed (numpy/networkx/scipy): Fagiolo, weighted clustering, hierarchical network, karate cliques/core/assortativity, 3-core threshold, GRC, NODF, hypergraph Laplacian, toy/LesMis weighted assortativity, ERGM n=7 (all 2^21 graphs), DGM graph, scale-free moments, nonlinear PA recursion, first-ten claims, random_regular_graph.
## Substantive errors / corrections
- 186 (GT9#6): triad census "three with fewer than two links" wrong (102 has two arcs); now "three not connected".
- 194 (GT9#14): random-matrix NODF recomputed 57 +- 13 (was 56.4 +- 14.6).
- 219-220 (GT12#4): ring sigma = 4.1 and C/C_rand = 64 (were 4.3, 67; inconsistent with the table's own C, C_rand, L). Karate omega depends on C_latt convention (ring K=4); noted. "unaffected 35.5->43.6" reworded.
- 206 (GT11#9): truncation at sqrt(W)=179 contradicted the largest weight 183; clarified.
- 221 (GT13#1 -> number 221?): see below for BA distance 5.00 -> 5.02.
- GT12#1: Milgram "median six steps" not reliable; replaced by "five to six intermediaries (quoted from memory)".
- GT12#6: constant 1/(18 ln L) not verifiable; softened to order 1/ln L.
- GT13#4: hedge that strict winner-takes-all is asymptotic for mu>2 (finite-size star at mu=1.5).
- GT13#6: "80%" (uniform fitness first-ten) re-simulated 70%; now "70-80%".
- Confirmed: networkx random_regular_graph really gives 1.6-1.7 triangles (not 1.333), claim in GT11#8 stands.
## Per question (order within file)
181 GT9#2 OK, GLOSS+1 (closed walks of length three). Fagiolo example verified vs networkx.
182 GT9#3 OK (all six numbers reproduced).
183 GT9#4 OK (n, links, C, C(k) reproduced).
184 GT9#5 OK.
185 GT9#6 FIXED (triad census wording), GLOSS+1 (automorphisms).
186 GT9#7 OK.
187 GT9#8 OK (orbit table verified by hand).
188 GT9#9 OK (karate 36 cliques, degeneracy 4 verified).
189 GT9#10 OK (p_c values verified).
190 GT9#11 OK (3.351, 1.793, 0.268 verified), GLOSS+1 (hybrid transition).
191 GT9#12 OK.
192 GT9#13 OK (GRC values verified).
193 GT9#14 FIXED (random NODF).
194 GT9#15 OK (BB^T, eigenvalues, bistability roots verified).
195 GT10#1 OK (worked example verified).
196 GT10#2 OK (r=-0.60, path -0.2 verified).
197 GT10#3 OK (karate counts verified).
198 GT10#4 OK.
199 GT10#5 OK.
200 GT10#6 OK (toy -0.85/+0.23/+0.62, Les Mis values reproduced).
201 GT10#7 CLARIFIED ("more than doubles").
202 GT10#8 OK (counterexample, karate 4.59/7.77/9.61 verified).
203 GT11#8 OK, GLOSS+1 (stubs).
204 GT11#9 FIXED (truncation wording).
205 GT11#10 CLARIFIED (Poisson comparison, exact values added).
206 GT11#11 OK (u=7/9, S=0.314, 0.0384, Q values verified), GLOSS+1 (a.a.s.).
207 GT11#12 OK (all ERGM numbers reproduced by full enumeration), GLOSS+1 (partition function).
208 GT11#13 OK (log-likelihoods, BIC verified).
209 GT11#14 OK.
210 GT11#15 OK.
211 GT12#1 FIXED (Milgram statistic softened).
212 GT12#2 CLARIFIED (connectivity remark).
213 GT12#3 CLARIFIED.
214 GT12#4 FIXED (see above).
215 GT12#5 OK (DGM N, diameter t+1, mean distance, clustering reproduced).
216 GT12#6 FIXED (constant softened).
217 GT12#7 OK.
218 GT12#8 OK (sigma values recomputed from the table).
219 GT12#9 OK, GLOSS+1 (master stability function).
220 GT13#1 FIXED (5.00 -> 5.02; moment table reproduced).
221 GT13#2 OK (95%/80% first-ten reproduced).
222 GT13#3 OK (recursion re-derived).
223 GT13#4 CLARIFIED/hedged (recursion mu-bar 1.327, 1.524 reproduced).
224 GT13#5 OK.
225 GT13#6 FIXED (70-80%), GLOSS+1 (Bose gas). Condensation integral 1/theta verified.
Totals: 9 numerical/factual fixes, 6 clarifications, 8 glosses, 0 figures.
Doubtful left for user: GT12#4 karate omega (convention), GT11#8 networkx non-uniformity cause unknown, GT13#4 KRL mu>1 asymptotics from memory, Milgram figures from memory.
