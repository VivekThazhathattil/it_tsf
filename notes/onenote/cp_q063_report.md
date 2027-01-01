# cp_q063 report (Q1272..Q1294)
DUP Q1272 -> ch06:cp-q1218 (AWGN assumptions, staged cp_q060)
DUP Q1273 -> ch07 #287 (20250402#287, coloured noise + H(f), water-filling) and ch07 #286
WROTE Q1274 -> ch07:cp-q1274
DUP Q1275 -> ch07:q-white (#282) and #285 (definition of coloured noise, covariance, PSD)
DUP Q1276 -> ch07 #285 (PSD, filtered white noise, AR(1)); physical sources covered in ch07:cp-q1283
DUP Q1277 -> ch07 #288/#287 (capacity of coloured noise channel, frequency-domain derivation)
DUP Q1278 -> ch07:q-white (#282) (Karhunen-Loeve / whitening to parallel channels)
DUP Q1279 -> ch07 #287 and #281 (water-filling derivation)
DUP Q1280 -> ch07 #287 (role of S_N(f) in water-filling)
DUP Q1281 -> ch07 #287/#286 (effective noise S_N/|H|^2)
WROTE Q1282 -> ch07:cp-q1282
WROTE Q1283 -> ch07:cp-q1283
WROTE Q1284 -> ch07:cp-q1284
DUP Q1285 -> ch05:cp-q1095 (feedback codes/capacity definition); statement C_fb=C proved in ch05:cp-q1286
WROTE Q1286 -> ch05:cp-q1286
DUP Q1287 -> ch05:cp-q1102 and ch19:cp-q1104 (what feedback improves without raising capacity), ch05:more-sk
DUP Q1288 -> ch05:more-sk (Schalkwijk-Kailath, doubly exponential)
DUP Q1289 -> ch05:cp-q1103 (directed information)
DUP Q1290 -> ch05:cp-q1099 (channels where feedback increases capacity), plus ch05 P424/P446
WROTE Q1291 -> ch05:cp-q1291
DUP Q1292 -> ch05:cp-q1101 (noiseless vs noisy feedback)
DUP Q1293 -> ch05:cp-q1102 (ARQ, HARQ, adaptive modulation)
WROTE Q1294 -> ch05:cp-q1294
Counts: WROTE 7 (ch07: 4 [Q1274,Q1282,Q1283,Q1284]; ch05: 3 [Q1286,Q1291,Q1294]); DUP 16; SKIP 0.
Corrections: Q1286 source step "I(M;Y_i|Y^{i-1}) <= I(X_i;Y_i|Y^{i-1})" replaced by the differential-entropy chain (h(Y_i|Y^{i-1},W)=h(Z_i)). Q1288 source claims error exp(-c e^{alpha n}); kept in Q1291 as the 2^{n(C-R)} form. Q1291 SK step 1 uses ML estimate (error N/P), so sigma_n^2=(N/P)(1+snr)^{-(n-1)}.
Caveats: numbers in cp_q063_verify.py (run with `py`). Q1274 link-budget values (T_sys, powers) are assumed illustration; Q1294 relies on the normal approximation (Polyanskiy-Poor-Verdu) and the variable-length stop-feedback result stated qualitatively. DUP choices for Q1273/1275/1276/1279-1281 are judged on ch07 #282-#288 content; Q1276 is the most borderline.
