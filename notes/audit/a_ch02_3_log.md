# a_ch02_3 audit log (ch02, questions 101-150: RP-hit#5 ... notebook P317)
## Substantive errors found (all fixed)
- 106 (PP#17): sign inconsistency; Lagrangian had +lambda terms but the minimiser was written exp(+sum lambda g) with lambda0'=-1-lambda0. Lagrangian now uses minus signs, lambda0'=lambda0-1, so (a) and (b) agree.
- 110 (IQ02#2): the "Lower" bound argument only showed the two bounds converge, not that the lower one is below the rate. Replaced by the correct chain (Markov property plus conditioning on extra X lowers entropy, k->infinity).
- 136 (P301): brute-force counts quoted as "2,3,4,...,9 for n=1,2,3,6" were garbled; correct counts for n=1..6 are 2,3,4,5,7,9 (recomputed).
- 114 (JQ02#1): "Idea" paragraph contradicted Han's inequality (said subsets carry less per variable); rewritten (per-variable entropy is larger for small subsets).
- 109 (IQ02#1): payoff wording ambiguous (2 pounds per pound staked, stake included?) clarified; "nobody ends below start" at f=0.2 was too strong (resimulated: about 0.05%, i.e. 1 in 2000), "ruined" at f=0.6 softened; mapping f <-> b=(1+f)/2 added.
- 119 (JQ02#6): simulated risks re-run; n=50, beta=1 is 0.027 (not 0.0272/0.00307 digits); rounded to what the simulation supports.
- 115: forward divergence of the narrow fit is 7.9 nat (was 7.86); 107: max observed ratio re-run, 0.495 (was 0.487).
- 103: "bold play finishes fastest" was an unverified claim; removed.
## Per question
101 OK; GLOSS+1 (martingale)
102 OK (truncated numbers recomputed: 0.6077, 0.6143, 0.6163 -> 0.6172)
103 CLARIFIED (unverified claim removed), GLOSS+1 (optional stopping)
104 OK (all values recomputed)
105 OK
106 FIXED (sign convention), GLOSS+1 (Lagrange multipliers); worked numbers recomputed OK
107 CLARIFIED (numerics re-run), GLOSS+1 (convex)
108 OK
109 FIXED/CLARIFIED (see above), FIG ch02_kelly_growth (script fig_audit_ch02_kelly.py, label ch02:fig-audit-kelly)
110 FIXED (lower-bound proof), CLARIFIED (XOR, Y^{n-1}, upper bound), GLOSS+1 (hidden Markov); table recomputed OK
111 CLARIFIED (dead-end remark); values 1.459/1.631, 0.667/0.694 recomputed OK
112 OK, GLOSS+1 (Jensen)
113 OK (table, Zipf H=7.49, H2=5.09, 17% recomputed)
114 FIXED (Idea paragraph); triangle counts K10, K30 checked
115 FIXED (7.9 nat); other numbers recomputed OK; existing figure kept
116 CLARIFIED (Consequences sentence); numbers recomputed OK
117 OK (gradient, LSE 1002.4076, beta=0.3046, H=1.5414 recomputed)
118 CLARIFIED (test sentence)
119 FIXED (simulation digits)
120 OK (TV and KL decay values recomputed)
121 CLARIFIED (TV, JS defined), FIG ch02_div_saturation (fig_audit_ch02_divsat.py, label ch02:fig-audit-divsat)
122 OK (table recomputed)
123 OK (MI/NMI simulation reproduced)
124 OK
125 OK (E D values recomputed)
126 OK
127 OK
128 OK (limit 1.74 and 1.72 reproduced), GLOSS+1 (Polya urn)
129 OK
130 OK
131 OK (numbers recomputed)
132 OK
133 OK
134 OK
135 OK
136 FIXED (counts), GLOSS+1 (Perron-Frobenius)
137 OK (examples recomputed)
138 OK
139 OK
140 OK
141 OK
142 OK
143 CLARIFIED (placeholder \cdot replaced by "?" relation)
144 OK
145 OK
146 OK
147 OK (H(S_n) values recomputed)
148 OK
149 OK
150 OK
## Doubtful / left
- 110 lower-bound argument is the standard Cover-Thomas sandwich, flagged "from memory" in the text.
- 119 Valiant-Valiant k/log k sample complexity is quoted as a pointer only (unchanged).
- Figures in 109 and 121 added; the document was not built (per brief).
