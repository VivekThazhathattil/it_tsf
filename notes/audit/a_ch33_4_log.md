# Audit log a_ch33_4 (ch33, qa 151-200 = ML5#2 .. ML8#5)
Numbers recomputed with scripts/audit_ch33_4_checks.py and ad-hoc numpy/sklearn runs (moons, covariate shift, HC3 coverage, ridge df, Bayesian regression, metrics, confusion matrix all reproduced).

## Substantive errors (fixed)
- ML7#2 (qa 188?) FWL example numbers (simple slope -0.452, multiple 1.811/-2.790) were a ~3-sigma outlier vs the stated model; replaced by reproducible seeded run (-0.269; 2.050/-3.006; FWL 2.0496) and added population value -0.4.
- ML7#8 lasso simulation claim "5 nonzero, all true" is not generic (20 draws: 6.3 nonzeros, exact support 35% at lambda=0.1, 60% at 0.3); rewritten.
- ML8#3 slopes 7.54, 8.83 were a solver-tolerance artefact; with tol 1e-12: 1.01, 3.95, 7.84, 12.02 (grows like ln C).
- ML6#17 noise-injection equation was garbled (X(w), eta^T w); corrected to the sum over examples with per-example noise.
- ML5#8 Bayes threshold for pi=0.02 is 2.95 (not 2.96).
- ML7#15 kNN bias formula 1/2 r^2 f'' was wrong in the constant; now r^2 f''/6 for uniform 1-D neighbourhood.
- ML5#9 sentence on covariate shift detectability was self-contradictory; rewritten.

## Per question (by qa order)
151 ML5#2 OK (moons numbers reproduced exactly), GLOSS+1 (cluster assumption)
152 ML5#3 CLARIFIED (sample size for a 1-point difference computed: ~1.4e4 each, flagged as formula), GLOSS+1 (standard error)
153 ML5#4 OK
154 ML5#5 CLARIFIED (memoriser risk 0.5 for balanced classes); bound column recomputed OK
155 ML5#6 OK, GLOSS+1 (minimum-norm interpolation)
156 ML5#7 CLARIFIED? OK (early stopping filter, dropout formula checked analytically)
157 ML5#8 FIXED (2.95), GLOSS+1 (label shift), FIG ch33_audit_prior (ch33:fig-audit-prior)
158 ML5#9 FIXED (shift detectability sentence); simulation reproduced (MSE 0.48/0.073, ESS 18.6); GLOSS+1 (effective sample size)
159 ML5#10 OK, GLOSS+1 (inductive bias)
160 ML6#1 OK (float32 spacing, %.6g error checked)
161 ML6#2 OK
162 ML6#3 CLARIFIED (n-1 divisor), GLOSS+1 (Mahalanobis distance; d=9.49 checked)
163 ML6#4 OK
164 ML6#5 OK (kappa ~ 1e4 consistent)
165 ML6#6 OK
166 ML6#7 OK
167 ML6#8 OK
168 ML6#9 OK
169 ML6#10 GLOSS+2 (excess kurtosis, negentropy)
170 ML6#11 OK (PCA/LDA numbers checked analytically)
171 ML6#12 OK
172 ML6#13 OK
173 ML6#14 OK
174 ML6#15 CLARIFIED (first sentence), GLOSS+1 (cointegrated)
175 ML6#16 OK (Butterworth delay 2.613/omega_c = 14 ms checked)
176 ML6#17 FIXED (equation and noise definition)
177 ML6#18 OK
178 ML7#1 OK
179 ML7#2 FIXED (numbers)
180 ML7#3 OK (coverage reproduced within MC error: 86.9/93.2 vs 87.7/94.1)
181 ML7#4 OK (sd of sum 0.100 checked analytically)
182 ML7#5 OK
183 ML7#6 OK
184 ML7#7 OK (df values reproduced)
185 ML7#8 FIXED (simulation claim), CLARIFIED (ridge penalty convention)
186 ML7#9 OK
187 ML7#10 OK (all numbers reproduced analytically)
188 ML7#11 OK
189 ML7#12 CLARIFIED (OOB "about 0.03 above")
190 ML7#13 OK (three rounds reproduced)
191 ML7#14 OK (SV counts 54/12/10 in my draw vs 52/12/6: draw dependent, left as author's)
192 ML7#15 FIXED (bias constant)
193 ML7#16 OK (evidence ordering reproduced), GLOSS+1 (log marginal likelihood)
194 ML7#17 CLARIFIED (R^2 range needs intercept); all numbers checked
195 ML7#18 OK
196 ML8#1 OK (macro F1 0.918 checked)
197 ML8#2 OK
198 ML8#3 FIXED (slopes)
199 ML8#4 OK
200 ML8#5 OK

## Left for the user
- ML7#14 support-vector counts and ML6#13/ML7#12 experiment numbers not re-run (draw dependent).
