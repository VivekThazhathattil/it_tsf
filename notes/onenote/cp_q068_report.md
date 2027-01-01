# cp_q068 report (Q1356..Q1380, section 5.1 conservation laws and constitutive relations)
Site already covers stress symmetry, Newtonian law, Stokes hypothesis, energy equations, vorticity equation; those are DUP.
WROTE Q1356 -> ch24:cp-q1356
WROTE Q1357 -> ch24:cp-q1357
DUP Q1358 -> ch24:stress (symmetry via angular momentum; also ch24 notebook P626)
WROTE Q1359 -> ch24:cp-q1359
WROTE Q1360 -> ch25:cp-q1360
DUP Q1361 -> ch25:vteq
WROTE Q1362 -> ch24:cp-q1362
DUP Q1363 -> ch24:energy
DUP Q1364 -> ch24:energy (and ch24:keb)
DUP Q1365 -> ch24:energy
DUP Q1366 -> ch24:energy
WROTE Q1367 -> ch24:cp-q1367
WROTE Q1368 -> ch24:cp-q1368 (focus: second law / entropy production, the opposite-sign statement is already in ch24:energy)
WROTE Q1369 -> ch26:cp-q1369
WROTE Q1370 -> ch24:cp-q1370
WROTE Q1371 -> ch24:cp-q1371
WROTE Q1372 -> ch24:cp-q1372
WROTE Q1373 -> ch24:cp-q1373
DUP Q1374 -> ch24:newton
WROTE Q1375 -> ch24:cp-q1375
DUP Q1376 -> ch24:stress (decomposition sigma=-pI+tau; also ch24:newton)
DUP Q1377 -> ch24:bulk
WROTE Q1378 -> ch24:cp-q1378
WROTE Q1379 -> ch24:cp-q1379
WROTE Q1380 -> ch24:cp-q1380
Counts: 16 WROTE (ch24: 14, ch25: 1, ch26: 1), 9 DUP, 0 SKIP.
Corrections/caveats:
- Q1372: source said decoupling needs Br<<1; corrected: constant properties and no buoyancy suffice, dissipation stays as a given source.
- Q1359: the source's "torque on the casing" is ambiguous; answer states what the CV balance gives (torque of all solids on fluid) and when the casing carries the reaction.
- Q1357: source mixed sign conventions; resisting torque 2 rho A Vrel r (Vrel - omega r) stated explicitly.
- Q1367: source's mechanical balance reworked with an explicit definition of the loss e_l = (e2-e1)-q.
- Q1375: source answer's wording on molecular transport kept; kinetic-theory mu ~ rho c lambda/3 added.
- Q1379: Bingham pipe plug example added (r_p = 2 tau_y/G = 0.04 m for tau_y=2 Pa, G=100 Pa/m).
- Numbers checked in notes/onenote/cp_q068_verify.py (sprinkler 0.32 N m, turbine 720 N m / 22.6 kW, Poiseuille dissipation = Delta p Q symbolically, Brinkman numbers, free-vortex pressure).
