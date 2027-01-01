# a_ch36_4 log: ch36_complex_networks.tex, qa blocks 136-180 (GT6#4 .. GT9#1)
## Substantive errors fixed
- 148 (GT7#3): Poisson k_max for c=4 given as 11,17,21; the stated rule (smallest k with N P(>=k)<1) gives 12,18,22. Fixed.
- 161 (GT7#16): Gini of degrees "approaches 1 if one node owns all links" contradicts the star value ~0.5 (verified 0.4995). Reworded.
- 170 (GT8#7): spectrum of Google matrix for two disjoint 2-cycles is {1,0.85,-0.85,-0.85}, not {1,0.85,0.85,0.85} (computed). Fixed, |lambda_2|=alpha unchanged.
- 173 (GT8#10): confusing sentence on random-walk closeness (nodes 2,3 described wrongly) rewritten.
## Per question
136 GLOSS+1 (stoichiometric matrix); numbers plausible (random, not rerun)
137 OK (WS numbers rerun: L, C, efficiencies, link lengths consistent within sampling noise)
138 GLOSS+1 (circular law); eigenvalue predictions checked
139,140,141 OK
142 OK (threshold 2.7 checked)
143 OK (memory/time arithmetic checked)
144 OK (BB^T=L)
145 GLOSS+1 (partial correlation); correlations rerun (0.80,0.80,0.64, partial ~0)
146 OK
147 OK
148 FIXED (Poisson k_max)
149 CLARIFIED (common-mistake sentence); GLOSS in 148 (disassortative)
150,151,152,153 OK (zeta values, 80-20 exponent, exponential growth formula, log-normal slopes checked)
154 OK
155 CLARIFIED (definition of y); formulas for gamma/inverse-gamma checked
156 GLOSS+1 (probability integral transform)
157 GLOSS+1 (pointwise log-likelihoods) with in-text definition
158,159 OK (K50+path L=2.62, p90=8, D=11; windmill formulas, karate values)
160 OK (efficiency table recomputed, pendant path 0.761)
161 FIXED (Gini wording)
162 OK (centralization table recomputed; betweenness centralization with normalised b)
163 OK (not rerun: swap/ER null statistics, plausible)
164,165,166,167 OK (hand and numeric checks)
168 OK (edge betweenness 16, 15 verified)
169 GLOSS+1 (nilpotent); eigenvector, Katz, PageRank numbers verified
170 FIXED (spectrum sign)
171 CLARIFIED (matrix exponential defined in title); SC, communicability values verified
172 CLARIFIED (L, D, A and e_s defined); table verified
173 FIXED/CLARIFIED + GLOSS+1 (first-step analysis); H, Kemeny verified
174 OK (path examples recomputed)
175 GLOSS+1 (bootstrap percolation); kite and karate shells verified
176 OK (Opsahl and betweenness/closeness numbers verified)
177 OK (kite values, karate Spearman correlations verified; Holme-Kim 500-node values not rerun)
178,179 OK (simulation tables not rerun; flagged as from earlier runs)
180 OK (all four examples recomputed by hand)
No figures added.
