# Audit log a_ch22_4 (ch22, qa blocks 139-182)
All numerical claims recomputed (numpy/scipy); all agreed with the text within rounding.
## Substantive errors
None of numerical nature. Imprecise/unsupported statements fixed:
- 142 (JQ22#4): "variance about sigma^2/k" is incomplete (random design adds variance, visible at k=15,40 in the table); stated.
- 167 (Q729): conclusion "below n~d samples cannot identify the target" was not derived; replaced by the actual consequence (risk linear in d at fixed n), noted constant is not sharp.
- 163 (Q663): DP -> mutual-information bound wording ("per bit of data under any prior") was vague; restated as bound for a single changed record, eps nats.
- 139 (JQ22#1): quoted SS_B=9.03 differs from 8.97 computed from the rounded means; explained.
## Per question
139 CLARIFIED + GLOSS+1 (family error)
140 GLOSS+1 (anti-conservative)
141 CLARIFIED (extrapolation factor 2, beta-hat) + GLOSS+1 (bootstrap)
142 FIXED (variance statement)
143 OK (simulation reproduced)
144 OK (Sobol/MC RMS reproduced)
145 GLOSS+1 (whitening)
146 OK
147 CLARIFIED (invariance sentence redundant/confusing)
148 OK
149 OK
150 GLOSS+1 (unbiased estimator)
151 OK
152 GLOSS+1 (Cauchy-Schwarz)
153 OK
154 OK
155 OK (J=0.816, Var T=1.705 reproduced)
156 OK
157 OK
158 OK
159 OK
160 GLOSS+1 (faithfulness)
161 OK
162 GLOSS+1 (curse of dimensionality)
163 FIXED (DP bound wording)
164 OK
165 CLARIFIED (Gaussian MI remark)
166 OK
167 FIXED (conclusion)
168-172 OK
173-176 OK
177 GLOSS+1 (conjugate priors)
178 OK
179 CLARIFIED (q, posterior given as mean/variance) + GLOSS+1 (mode-seeking)
180 GLOSS+1 (Lagrange multipliers)
181 OK
182 OK
Also 175 (Q745): GLOSS+1 (order statistics)
No figures added. No \glossa providecommand needed (already present, line 14).
Remark: Q656 (160), Q657 (161), Q658 (162) have consecutive \textbf paragraphs without blank lines (left unchanged).
