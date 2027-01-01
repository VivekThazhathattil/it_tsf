WROTE Q1381 -> ch24:cp-q1381
WROTE Q1382 -> ch24:cp-q1382
WROTE Q1383 -> ch24:cp-q1383
WROTE Q1384 -> ch24:cp-q1384
DUP Q1385 -> ch24:rtt (RTT derivation with fixed control-volume use already on site)
WROTE Q1386 -> ch24:cp-q1386
WROTE Q1387 -> ch24:cp-q1387
WROTE Q1388 -> ch24:cp-q1388
WROTE Q1389 -> ch24:cp-q1389
WROTE Q1390 -> ch24:cp-q1390
WROTE Q1391 -> ch24:cp-q1391
WROTE Q1392 -> ch24:cp-q1392
Corrections/caveats: Q1391 source says ALE has 0<=v_mesh<=u; stated instead that v_mesh is chosen freely. Source Q1391 differential form dropped (not valid as written). Source energy law sign convention for W made explicit. Numbers (cone-plate, piston) checked with numpy. All in ch24 (no separate rheology chapter).
