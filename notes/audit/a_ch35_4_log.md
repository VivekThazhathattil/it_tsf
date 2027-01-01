# Audit log a_ch35_4 (ch35, qa blocks 148-194)
Numbers recomputed with numpy/networkx/scipy (karate club, C8+chord, Petersen, whisker graph, 4x4 grid, 192-node two-chamber grid, ring spectra, 5-node walk, lazy cycle mixing, lollipop hitting times, 11x11 absorbing grid, Karger, wheel maxcut, Groetzsch, flow decomposition, Wilson/Kruskal on K4, mixing tables). All matched unless listed.

## Substantive errors / fixes first
- 181 (IQ35#7): sign convention wrong: with B_ae=-1 (tail), B_be=+1 (head), (Bf)_v is net INFLOW minus outflow (= minus divergence), not outflow minus inflow. FIXED.
- 168 (GT16#3): lifted-chain mixing times 29,66,146 not reproduced; with an explicit definition (lazy; reverse w.p. 1/n without moving) exact values are 28,65,146 (factor 2.3). FIXED (definition made explicit, numbers replaced).
- 150 (GT11#6): "within the sampling error ~0.02" overstated; standard errors are 0.017,0.013,0.010,0.009 and k=6 is 2.4 sigma high. FIXED (honest statement).
- 156 (GT15#5): "upper bound tight for paths" false literally (0.25 vs 0.765); now "tight in order of magnitude". FIXED.
- 183 (IQ35#9): garbled "common mistake" about Turan graph uniqueness. FIXED.
- 193 (JQ35#6): vague claim about random Kruskal bias replaced by measured K4 frequencies (0.067 stars, 0.061 paths vs 0.0625). FIXED.
- 159 (GT15#8): "outliers beyond sqrt((a+b)/2)" is the non-backtracking bulk radius, not the adjacency edge. FIXED.
- 152 (GT15#1): confusing common-mistake wording ("distinct orderings"). CLARIFIED.
- 189 (JQ35#2): typo O((N)log N). FIXED.
- Left for user: 150 networkx random_regular_graph gave 1.61-1.67 triangles for d=3 (n=200,1000; reproduced here, 300 graphs), vs the exact 4/3: the author's note stands, unexplained.

## Per question (order of \begin{qa} in file)
148 GLOSS+2 (Cayley's formula, dual mean degree); numbers OK
149 OK (table, p*, formulas verified; eccentricity claim consistent: max ecc 10-13)
150 FIXED + (see above)
151 OK
152 CLARIFIED (spectra of C8+chord and Petersen minus node verified)
153 GLOSS+1 (RatioCut) ; whisker example verified (lambda2 0.0839, nu2 0.01223)
154 GLOSS+1 (nodal domains); grid cut counts verified
155 OK
156 FIXED + GLOSS+1 (expander mixing lemma); brute-force table values verified analytically
157 OK (all karate numbers verified)
158 GLOSS+1 (Catalan number); tr A^k, C4=154 verified
159 FIXED
160 OK
161 OK (energies verified)
162 OK
163 OK (eigenvalues 0.0096,0.0983,0.0987,0.1024,0.1364,7.81; 92/100 split; NIPR 4.16 verified)
164 OK
165 OK (ring lambda2, lambdaN, band count 10, Turing roots verified)
166 GLOSS+1 (Poisson number of steps / uniformisation); all numbers verified
167 OK
168 FIXED
169 OK (mixing table entries for path, torus, hypercube, K, barbell reproduced)
170 OK (lollipop times 1009/8019/27029, 113/423/933 verified)
171 OK (t_hit=519, bound 1722 verified)
172 GLOSS+1 (Neumann series); grid values 0.799,0.083,0.489,29.24,2.10 and escape 0.4231 verified
173 OK
174 OK
175 OK (5 topological orders, critical path verified)
176 GLOSS+1 (inverse Ackermann)
177 OK (Groetzsch 2.37 verified)
178 OK (Karger frequencies 0.50, 0.55 reproduced)
179 GLOSS+1 (SCC)
180 GLOSS+1 (elimination game); fill-in numbers consistent with scaling
181 FIXED
182 OK
183 FIXED
184 OK
185 OK
186 OK (wheel maxcut 7, bound 9 verified)
187 OK (counterexample graph reproduced: sweep finds 3, diameter 4)
188 OK
189 FIXED (typo)
190 OK
191 OK
192 OK
193 FIXED
194 OK
Figures: none added (existing figures cover the needs). Glosses total: 10.
