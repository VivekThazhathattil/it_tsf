# Audit log a_ch33_3: ch33 qa blocks 101-150 (ML23#18 .. ML5#1)
Recomputed (numpy/scipy): fairness table (ML24#2), logistic simulation (ML24#4), Gaussian-mechanism sigma 3.73 (ML24#5), RDP epsilons (ML24#6), re-identification counts (ML24#8), RLHF toy numbers (ML24#13), HMM likelihood/Viterbi/marginals, Bayes-net explaining away, fuzzy centroids, DL counterexample count 936, quantifier counts, kidney-stone numbers, energy arithmetic, Amdahl curve.

## Substantive errors found and fixed
- ML24#3 (105): proof said PPV=1 or FNR=1 "means a perfect predictor"; PPV=1 only means no false positives. Reworded to "degenerate (in particular perfect)".
- ML4#8 (144): Zadeh "Bayesian" numbers (M=N=0.499, T=0.0025) not reproducible and ill-defined; replaced by linear pooling (0.495, 0.495, 0.01).
- ML4#9 (145): "order of combination does not matter" is false for mixed-sign certainty factors; restricted to same sign, MYCIN remark flagged from memory.
- ML25#5 (126): NumPy example labelled "scaling" but code imputes; fixed.
- ML23#18 (101): binomial SE 0.0069 -> 0.0068 (sqrt(.92*.08/1597)); "0.4 points (one seed-sd)" read as the measured 32/64 difference (actually ~1 point); marked hypothetical.
- ML24#8 (110): 99.3% unique (area+sex+year+date) vs theory 99.5%; corrected, theory values added.
- ML25#4 (125): "three verdicts" but only two outcomes (t rejects); fixed.
- ML4#6 (142): TransE wording (score vs distance direction) fixed.
- ML4#7 (143): description of the 936 counter-models clarified (checked 936 by enumeration).

## Per question
101 FIXED (SE, hypothetical), GLOSS+2 (binomial SE, non-associative)
102 FIXED (table label), GLOSS+1 (leakage)
103 OK, GLOSS+1 (maximin)
104 OK (table and thresholds reproduced), GLOSS+1 (calibrated)
105 FIXED (degenerate vs perfect)
106 OK (simulation reproduced: 0.678, 0.404/0.598, 0.666)
107 CLARIFIED (Lap defined), GLOSS+1 (sensitivity); sigma 3.73 and 4.84 verified
108 CLARIFIED (RDP composition sentence); epsilons 75.9, 10.5, 3.66, 1.61, 1.04 verified
109 GLOSS+1 (AUC); AUC numbers quoted from run, not re-run
110 FIXED (99.5%), GLOSS+1 (quasi-identifiers)
111 GLOSS+1 (counterfactual explanation); arithmetic verified
112 GLOSS+1 (Holder); experiment numbers not re-run
113 OK (numbers not re-run)
114 GLOSS+1 (AUROC); coverage arithmetic with ML24#18 checked
115 CLARIFIED (lambda, Z), GLOSS+1 (Gibbs); toy numbers verified
116 CLARIFIED (noise, indicator), GLOSS+1 (best-of-n); KL 1.84 verified
117 OK
118 CLARIFIED (N, D, FLOPs); all energy/carbon arithmetic verified
119 OK (qualitative, flagged from memory)
120 CLARIFIED (acc_m); automation-bias numbers verified
121 GLOSS+1 (bootstrap); table truth values verified
122 CLARIFIED (closures)
123 GLOSS+1 (strides)
124 GLOSS+1 (catastrophic cancellation)
125 FIXED (verdicts), GLOSS+1 (stiffness)
126 FIXED (scaling -> imputing)
127 OK
128 GLOSS+1 (nested CV)
129 OK (variance numbers plausible; 2^7 ulp argument consistent)
130 CLARIFIED (S(1)>1 noise); Amdahl numbers verified
131 OK
132 OK (sums quoted from run)
133 GLOSS+1 (condition number)
134 OK
135 GLOSS+1 (Gini impurity)
136 OK
137 OK
138 GLOSS+1 (NP-complete), CLARIFIED (SAT)
139 GLOSS+1 (semi-decidable); counts 343 and 169 verified
140 CLARIFIED (refutation-complete)
141 OK (ML4#5; forward 4 firings, backward 8 goal visits verified)
142 FIXED (TransE wording); closure 14 edges verified
143 CLARIFIED (936 counter-models; verified by enumeration)
144 FIXED (Zadeh/Bayes), CLARIFIED (probability sentence); circumscription model counts verified
145 FIXED (CF associativity)
146 OK (centroid 16.74, sweep outputs verified)
147 GLOSS+1 (explaining away); 0.442, 0.216, 1 verified
148 OK (HMM likelihood 0.009984, Viterbi 0.001517, marginals verified)
149 CLARIFIED (collider noise sd 0.5, backdoor path); kidney-stone numbers and slopes verified
150 OK (milestones from memory, already flagged)

## Figures
None added (existing figures in range suffice).
