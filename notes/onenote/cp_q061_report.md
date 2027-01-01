# cp_q061 report (Q1222..Q1246, section 2.9 Gaussian channels)
Site already covers this section densely (ch05 #196-234, ch06 sec-conv/sec-ach/#231/#233, ch07 #270-281), so most items are DUP. Existing ch05/ch06/ch07 blocks carry old-style tags; labels given where they exist, otherwise tag + nearest label.
DUP Q1222 -> ch06 #233 (label ch06:fig-pack inside block; sphere packing)
DUP Q1223 -> ch06 #230/#231 + ch06:sec-conv, ch06:sec-ach
DUP Q1224 -> ch05:q201
DUP Q1225 -> ch06 #231 (+ ch06:sec-conv, ch05:more6-iv-awgn)
DUP Q1226 -> ch05 #209 (power constraint makes capacity meaningful; label ch05:q210 nearby)
DUP Q1227 -> ch05:q200 (max entropy) + ch06:sec-conv
DUP Q1228 -> ch06 #231 / ch06:sec-conv
DUP Q1229 -> ch05:iq-2
DUP Q1230 -> ch07 #270 (ch07:fig-regimes)
DUP Q1231 -> ch06 #233 (ch06:fig-pack)
DUP Q1232 -> ch05:iq-1 (+ ch06:more-pam)
DUP Q1233 -> ch05:q205
WROTE Q1234 -> ch06:cp-q1234 (practical limits with finite-blocklength, PAPR/clipping numbers)
DUP Q1235 -> ch06:sec-conv + ch06:sec-ach
DUP Q1236 -> ch06 #262 (ch06:fig-ach)
DUP Q1237 -> ch06 #262 (ch06:fig-ach) and #260/#261
DUP Q1238 -> ch06 #259 (ch06:sec-conv)
DUP Q1239 -> ch05:q168 (Fano in converse)
DUP Q1240 -> ch05:q168 / ch06 #259
DUP Q1241 -> ch06 #233 (ch06:fig-pack) + ch05:q220
DUP Q1242 -> ch05:more-strong (R>C) + ch06:sec-ach
WROTE Q1243 -> ch04:cp-q1243 (assumptions of the coding theorem; non-ergodic BSC example)
DUP Q1244 -> ch04:cp-q1061 / ch04:cp-q1134 (staged), finite blocklength in ch04 and ch05
DUP Q1245 -> ch07 #276 (ch07:fig-parallel) / #277
WROTE Q1246 -> ch07:cp-q1246 (additivity proof via h(Y)<=sum h(Y_k), water-filling, N=(1,2,4), P=6)
Corrections to source: Q1243 source mentions only generalities; Q1230 source's wideband limit not used. Q1234/Q1244 source writes R*(n,eps) with V/n without log n/(2n) term; I added it (normal approximation) and gave V explicitly. Q1246 source never proved that independent inputs are optimal; added.
Numerics verified in cp_q061_verify.py (normal approximation R*, PAPR, clipping distortion, parallel capacity 1.673 bit, random-covariance search max 1.668).
Caveat: DUP labels in ch06 for old-tag blocks are approximate (label of nearest figure/section) since those blocks have no own qa label.
