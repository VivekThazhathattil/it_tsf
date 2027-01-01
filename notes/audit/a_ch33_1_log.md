# Audit log a_ch33_1 (ch33_machine_learning_foundations.tex, qa 1-50; qa 50 = ML1#17)
Added `\providecommand{\glossa}[2]{#1}` after the `\qref` providecommand (chapter had no \gloss line). All numbers rechecked with numpy/scipy (scratchpad script) unless noted.

## Substantive errors (fixed)
- Q26 (ch33:pac): 2^40 realisable sample size stated 740; correct is 647 (ln|H| doubles, ln(1/delta) does not). Fixed.
- Q46 (ch33:ml-1-1, SVD): null vector of A written (2,-2,1); A v = (4,-4) != 0. Correct is (2,-2,-1). Fixed.
- Q21 (ch33:pca): text omitted that the second harmonic sits under the same envelope e(x) (script fig33_b.py does; total variance 19.42 only reproduces that way). Fixed.
- Q43 (ch33:ml-1-10): probabilities that a random symmetric Hessian is positive definite: n=5 was 0.0014, recomputed 1.5e-4 (n=1 0.50, n=2 0.15); ensemble now stated. Fixed.

## Per question (by order of \begin{qa})
1 GLOSS 0 / OK (numbers: structure checked). 2 CLARIFIED (indicator defined), GLOSS+1 (NP-hard). 3 GLOSS+1 (union bound); bound numbers verified. 4 GLOSS+1 (inductive bias); C(8,5)=56 and 20 monotone functions checked. 5 OK (table sums verified). 6 OK. 7 OK. 8 OK (LOO formula, one-SE text). 9 OK (t quantile, intervals, kappa recomputed). 10 OK (posterior covariance 0.0401/0.0776 recomputed). 11 OK. 12 OK (1D dual check verified). 13 OK (6-dim feature check 4=4). 14 OK (all table entries recomputed). 15 GLOSS+1 (bootstrap); variance law checked; NOTE: reported MSE_inf=3.73 vs forest(300)=3.72 is only consistent within fit error, left. 16 CLARIFIED (indicator), AdaBoost rounds recomputed OK. 17 GLOSS+1 (Jensen); NOTE: exact 1-NN limit recomputed as 0.2247 (text 0.2262 is the quoted Monte Carlo value, within its sampling error). 18 OK. 19 OK. 20 OK (Lorenz numbers not re-run; trajectory dependent, quoted as is). 21 FIXED (envelope). 22 OK (EM hand step recomputed). 23 OK. 24 OK. 25 OK (all bound values recomputed). 26 FIXED (647). 27 GLOSS+1 (shatters); VC gap table recomputed OK. 28 OK. 29 OK (ROC/precision table recomputed). 30 OK. 31 OK. 32 OK (GD steps recomputed). 33 OK (kappa=414, 2863 iterations consistent). 34 OK. 35 OK. 36 OK. 37 OK. 38 OK. 39 OK. 40 OK. 41 OK. 42 OK (Taylor errors recomputed). 43 FIXED (see above). 44 OK. 45 OK. 46 FIXED (null vector). 47 OK. 48 OK. 49 OK. 50 OK.

## Totals
errors fixed 4; clarified 2; glosses 6 (NP-hard, union bound, inductive bias, Jensen, bootstrap, shatters); figures 0.
Not verified (quoted from the author's simulations): Q7 lasso path penalties, Q8 CV values, Q15 forest MSEs, Q20 Lorenz clustering numbers, Q14 tree depth-6 leaf count, Q30 calibration table, Q31 leakage accuracies.
