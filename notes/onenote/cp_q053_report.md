# cp_q053 report (Q1047..Q1071)
WROTE Q1047 -> ch05:cp-q1047
DUP Q1048 -> ch01:20250102#13 (source coding theorem, achievability + converse; no \label on the title) and ch01:t14
WROTE Q1049 -> ch04:cp-q1049
WROTE Q1050 -> ch07:cp-q1050
WROTE Q1051 -> ch04:cp-q1051
DUP Q1052 -> ch04:20250304#161 and ch04:20250306#166 (random codebook, why it works; no \label)
WROTE Q1053 -> ch04:cp-q1053
DUP Q1054 -> ch04:20250304#161 (averaging argument gives existence)
DUP Q1055 -> ch04:20250305#162 and ch05:q170 (role of joint typical decoding)
DUP Q1056 -> ch04:20250305#163 (error probability derivation, R<C)
WROTE Q1057 -> ch04:cp-q1057
WROTE Q1058 -> ch04:cp-q1058
WROTE Q1059 -> ch04:cp-q1059
WROTE Q1060 -> ch21:cp-q1060
WROTE Q1061 -> ch21:cp-q1061
WROTE Q1062 -> ch04:cp-q1062
WROTE Q1063 -> ch04:cp-q1063
WROTE Q1064 -> ch04:cp-q1064
DUP Q1065 -> ch05:20250306#172 (BSC capacity derivation; no \label)
DUP Q1066 -> ch05:q173 (BEC capacity); the "why symmetric" part is covered in ch04:cp-q1062/cp-q1063
WROTE Q1067 -> ch04:cp-q1067
DUP Q1068 -> ch04:cp-q1063 (BSC/BEC/Z matrices and classification are in that answer)
DUP Q1069 -> ch04:cp-q1064 (permutation symmetry argument is the proof)
WROTE Q1070 -> ch04:cp-q1070
WROTE Q1071 -> ch21:cp-q1071
Counts: WROTE 16, DUP 9, SKIP 0 (ch04: 11, ch05: 1, ch07: 1, ch21: 3).
Corrections: source calls the BEC "weakly symmetric"; in the Cover-Thomas sense this is false (column sums 1-e, 1-e, 2e are equal only for e=1/3); it is symmetric in Gallager's partition sense. Uniform input is still optimal. Source proof of Q1064 extended with the Gallager/group-averaging case.
Caveats: Q1048 DUP links exist in chapters without labels (title ids given). Numbers verified in cp_q053_verify.py (strong-converse bound for BSC, Monte Carlo random codes n=20, normal-approximation backoff, union-bound table, DE threshold 0.4294, Blahut-Arimoto checks). Finite-blocklength rates are the normal approximation, not exact bounds.
