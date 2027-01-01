# cp_q067 report (Q1331..Q1355), all written to chapter 24
WROTE Q1331 -> ch24:cp-q1331
WROTE Q1332 -> ch24:cp-q1332
WROTE Q1333 -> ch24:cp-q1333
DUP Q1334 -> ch24:mass
WROTE Q1335 -> ch24:cp-q1335
DUP Q1336 -> ch24:mass
DUP Q1337 -> ch24:mass
WROTE Q1338 -> ch24:cp-q1338
DUP Q1339 -> ch24:mass
DUP Q1340 -> ch24:mass
WROTE Q1341 -> ch24:cp-q1341
WROTE Q1342 -> ch24:cp-q1342
WROTE Q1343 -> ch24:cp-q1343
DUP Q1344 -> ch24:ns (with ch24:cauchy, ch24:newton)
WROTE Q1345 -> ch24:cp-q1345
WROTE Q1346 -> ch24:cp-q1346
DUP Q1347 -> ch24:cauchy
WROTE Q1348 -> ch24:cp-q1348
DUP Q1349 -> ch24:stress (and ch24:cauchy)
DUP Q1350 -> ch24:bernoulli
WROTE Q1351 -> ch24:cp-q1351
WROTE Q1352 -> ch24:cp-q1352
WROTE Q1353 -> ch24:cp-q1353
WROTE Q1354 -> ch24:cp-q1354
WROTE Q1355 -> ch24:cp-q1355
Counts: WROTE 16, DUP 9, SKIP 0.
Corrections/caveats: Q1332 source said the control volume rotates; made it a fixed inertial CV. Q1331 source only said "uniform profile"; added the correction factor beta (4/3 laminar, 1.020 for 1/7 power law). Q1352 source answer was truncated; completed. Q1339/Q1340 judged covered by the mass-conservation answer (material-derivative form and steady-incompressible limit are both in ch24:mass). Numbers verified in cp_q067_verify.py. Q1343 gives lambda=65 nm for air from kinetic theory (computed); no 100 km value quoted.
