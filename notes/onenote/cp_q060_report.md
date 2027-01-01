WROTE Q1211 -> ch06:cp-q1211
DUP Q1210 -> ch20:cov (h transformation law plus MI invariance; D invariance also in ch06 notebook Q1142 staged label cp-q1142)
DUP Q1212 -> ch20:cov (same non-invariance vs MI invariance argument)
WROTE Q1213 -> ch06:cp-q1213
WROTE Q1214 -> ch20:cp-q1214
DUP Q1215 -> ch05:more6-iv-awgn (AWGN capacity from I=h(Y)-h(Z)); also ch07 #268
DUP Q1216 -> ch05:more6-iv-awgn (Gaussian input maximises I via max-entropy)
DUP Q1217 -> ch07 [20250402#269] (operational meaning of C, coding theorem; unlabeled)
WROTE Q1218 -> ch06:cp-q1218
DUP Q1219 -> ch06 [20250401#263] and [20250401#266] (discrete-time model from bandlimited signalling; ch07:q-bl)
DUP Q1220 -> ch07 [20250402#270] and [20250402#275] (low/high SNR regimes, Eb/N0 >= ln2)
DUP Q1221 -> ch06:more6-worst (also ch05:more3-worstnoise)
Numerics verified in cp_q060_verify.py (exp, chi-square(1), tanh entropies). Source Q1211 claimed entropy shift of exp(aX) only qualitatively; I added numbers; the chi-square entropy formula h(X)+E ln|X| (with the -ln2 for folding) is my addition. Q1213 slightly shortened source (no source errors found). Caveat: Q1210/Q1212 were borderline (Q1210 also compares KL, covered by staged cp_q1142 in ch06).
