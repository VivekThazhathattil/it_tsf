# Audit log: ch20, qa blocks 201-250 (a_ch20_5)
All numerics recomputed (numpy/scipy/mpmath) unless stated. `\glossa` provider already present in chapter.

## Substantive errors / corrections (first)
- 207 (20241206#4): intuition said heat "does not change its energy"; wrong at fixed volume. FIXED (heat raises energy, which raises the number of microstates).
- 236 (RP-20240910#5): product value "0.0099 at N=99" is 1/100=0.0100. FIXED.
- 214 (20250928#3): 2^1.414 = 2.6647 (was 2.6648). FIXED.
- 246 (202511301846#3): "skewness 18" for the product of 30 uniform factors; exact skewness from moments is 24.4, resampling gives 18-28. FIXED (stated exact value, explained scatter).
- 229 (RP-untitled#2): used "the variable of the previous question" (not self-contained) and X^- <= 1 (actually X^- = 0). FIXED (V defined, X>=1).
- 237 (RP-20240910#7): "Pr(E) >= 1" step stated loosely. FIXED (Pr(E) >= Pr(E_n i.o.) = 1).
- 249 (LEC-p8#1): intuition for "joint < sum of marginals" said Q's dependence should "resemble" P's; the formula says Q's dependence averaged under P must exceed P's own. FIXED.
- 250 (LEC-p8#3): "explaining away ... negative interaction information" sign-convention dependent. FIXED (called the standard XOR example).
- 206 (20241204#2): history of sigma (Summe) and delta (Durchschnitt) flagged as "from memory, not checked". FLAGGED.
- 247 (202511301849#1): "explains why many real quantities..." softened to "proposed as one explanation". FIXED.
- 233 (RP-20240910#1): "divide lies exactly at 1/n" made precise (1/(n ln^2 n) already converges). FIXED.

## Per question (number by order of \begin{qa} in file)
201 FIXED (dangling "sinusoid above" -> worked-example cosine, omega tau = k pi), GLOSS+1 (stationarity)
202 OK numerically, GLOSS+2 (positive semi-definite, AR(1))
203 OK numerically (eigenvalues 1, 1+-sqrt2 rho; 0.434, -0.131), GLOSS+1 (Toeplitz), FIG ch20_audit_toeplitz (script fig_audit_ch20_toeplitz.py, label ch20:fig-audit-toeplitz)
204 OK (I_N values 64, 640, 0.00183, 0.00985 verified), GLOSS+1 (periodogram)
205 OK
206 CLARIFIED (wording), history flagged from memory
207 FIXED (see above), GLOSS+2 (microstates, reversibility); all numbers verified
208 CLARIFIED (stated conclusion of counter-example 2), GLOSS+1 (intensive/extensive); numbers verified
209 CLARIFIED (inf/sup), GLOSS+1 (measure zero); numbers verified (0.21875, 0.46875, 0.32835, 0.33835, 1.6199)
210 CLARIFIED (meaning of fitted slope); slopes and N=1024 errors reproduced exactly
211 GLOSS+2 (measurable, data-processing inequality); dice numbers verified
212 GLOSS+1 (axiom of choice)
213 OK
214 FIXED (2.6647; "roots of cubes" -> n-th root of m-th power), GLOSS+1 (fractal dimension)
215 GLOSS+1 (equivalence class); Newton/decimal differences verified
216 GLOSS+1 (dense)
217 GLOSS+1 (cardinality); Calkin-Wilf terms verified by hand
218 OK (counts 11, 33, 129 and kernel values 1/12, 1/12, 1/5 recomputed)
219 GLOSS+1 (Monte-Carlo)
220 GLOSS+1 (Chebyshev); MC 0.293, 0.0216, 1.2e-4 reproduced
221 GLOSS+1 (contrapositive); MC 0.405, 0.0084, 0 reproduced
222 GLOSS+1 (union bound)
223 OK (bounds 1.23, 0.102, 0.0100 verified)
224 CLARIFIED (a.s. defined), GLOSS+1 (portmanteau)
225 OK
226 GLOSS+2 (uniform integrability, Fatou)
227 GLOSS+1 (ensemble mean); Var 0.172, 0.0188 verified
228 GLOSS+1 (sigma-field); sums 0.4375, 0.4995, 14.4 verified
229 FIXED (see above), GLOSS+1 (Cauchy)
230 GLOSS+1 (orthogonal projection)
231 OK
232 CLARIFIED (meaning of band width)
233 FIXED (borderline statement), GLOSS+1 (null set)
234 OK ((5/6)^100 = 1.2e-8 verified; simulation counts quoted from earlier run, not rerun)
235 OK
236 FIXED (0.0100), GLOSS+1 (continuity from above)
237 FIXED (Pr(E) step), CLARIFIED (i.i.d. expanded); 2^(k+1)-2, 0.990 verified
238 GLOSS+1 (dyadic interval); 0.4979 and max sqrt(n)|S/n-1/2| = 0.90 reproduced for sqrt2-1
239 OK
240 OK
241 GLOSS+1 (right-continuous)
242 GLOSS+1 (AR(1)); numbers verified
243 CLARIFIED (common mistake about evenness of R_XY)
244 GLOSS+2 (characteristic function, excess kurtosis); products 0.5699, 0.6003, 0.6055, -0.0915, 0.1119, 0.1317 reproduced
245 GLOSS+1 (Jensen); m=-0.0452, v=0.0948, P(Pi<1)=0.93 reproduced
246 FIXED (skewness), GLOSS+1 (Q-Q plots)
247 CLARIFIED (softened claim), GLOSS+1 (power-law tail); kappa=4, mean 7.92, median 6.56, P(x>30)=7.5e-3, P(x>150)=1.9e-5 resimulated (text quotes 2.1e-5, same order, sampling noise)
248 OK
249 FIXED (intuition), GLOSS+1 (divergence); all numbers verified by hand (0.2414, 0.1258, 0.0850, 0.1463, 0.0101)
250 CLARIFIED (XOR remark); table verified

## Totals
Glosses added: 38. Figures: 1 (ch20_audit_toeplitz.pdf). Substantive fixes: 10 plus 1 flagged from memory.
Left for the user: simulation counts in 234, 238, 240, 241, 245 (sample means) come from earlier runs and were not rerun; the history of the letters sigma/delta (206).
