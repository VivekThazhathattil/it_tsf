# cp_q055 report (Q1097..Q1121)
DUP Q1097 -> ch05:q177 (feedback does not increase DMC capacity, proof)
DUP Q1098 -> ch05:more-arq (and ch05:more-sk): benefits of feedback without capacity gain
WROTE Q1099 -> ch05:cp-q1099
DUP Q1100 -> ch05:more-sk (Schalkwijk-Kailath)
WROTE Q1101 -> ch05:cp-q1101
WROTE Q1102 -> ch05:cp-q1102
WROTE Q1103 -> ch05:cp-q1103
WROTE Q1104 -> ch19:cp-q1104
WROTE Q1105 -> ch04:cp-q1105
DUP Q1106 -> ch16:cp-p581 (part (a) derives C(r)=max I(X;Y) s.t. E r(X)<=r, converse and achievability); also ch04:more-cost
DUP Q1107 -> ch05:q206 (no power constraint => infinite capacity) and ch06 qa 20250325#235
DUP Q1108 -> ch06 qa 20250325#231 and #259/#262 (AWGN capacity, converse via max entropy, achievability)
DUP Q1109 -> ch06 qa 20250327#257 (Gaussian maximises differential entropy) and #259
DUP Q1110 -> ch05:q217 / ch05:q215 (peak vs average) and ch06:more6-amp (discrete optimum under peak constraint), ch05:q206 (unconstrained)
DUP Q1111 -> ch04:more-kkt (KKT for capacity), ch07:more2-duality (Lagrangian capacity-cost), ch07 qa 20250402#281 (water-filling)
WROTE Q1112 -> ch04:cp-q1112
WROTE Q1113 -> ch07:cp-q1113
WROTE Q1114 -> ch07:cp-q1114
DUP Q1115 -> ch07:more6-iv-separation (statement of separation theorem)
DUP Q1116 -> ch07:more6-iv-separation (why separate coding is optimal) and ch07:cp-q1118
DUP Q1117 -> ch07:cp-q1118 (derivation of R(D)<C, written in this batch)
WROTE Q1118 -> ch07:cp-q1118
DUP Q1119 -> ch07:more6-iv-separation / ch17:separation (significance and limits of separation)
WROTE Q1120 -> ch21:cp-q1120
DUP Q1121 -> ch17:separation (multiuser, counterexample) and ch07:more6-iv-separation (delay, broadcast); the channels-with-memory remark is not covered separately
Counts: WROTE 11 (ch04:2, ch05:4, ch07:3, ch19:1, ch21:1), DUP 14, SKIP 0.
Corrections/caveats: Q1103 source defines directed information correctly; I added Massey's conservation law and a verified 2-use BSC feedback example (I(X^2;Y^2)=1.000, directed 0.531, feedback flow 0.469 bit, by enumeration). Q1102 hybrid-ARQ and Q1101 ARQ numbers, Q1104 satellite delay, Q1105 ternary example, Q1113 Eb/N0 table and water-filling example, Q1114 outage/ergodic/dispersion numbers, Q1118 BSC numbers computed with numpy/scipy. Cited facts not derived here (stated as known results): Cover-Pombra bounds C_fb <= min(2C, C+1/2 bit), trapdoor feedback capacity log2 golden ratio, degraded BC feedback gives no gain (El Gamal), AWGN dispersion formula. ch06 duplicates are referenced by date id (those qa blocks have no explicit label).
