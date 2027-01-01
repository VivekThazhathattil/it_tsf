# cp_q073 report (Q1455..Q1479, section 5.3 potential flows, all placed in ch25)
WROTE Q1455 -> ch25:cp-q1455
WROTE Q1456 -> ch25:cp-q1456
WROTE Q1457 -> ch25:cp-q1457
WROTE Q1458 -> ch25:cp-q1458
WROTE Q1459 -> ch25:cp-q1459
DUP Q1460 -> ch25:complex (Cauchy-Riemann, analytic phi+i psi, orthogonality)
DUP Q1461 -> ch25:complex and ch25:cyl (elementary flows, cylinder, lift)
WROTE Q1462 -> ch25:cp-q1462
DUP Q1463 -> ch25:psi
DUP Q1464 -> ch25:psi (exactness of u dy - v dx)
DUP Q1465 -> ch25:psi (psi constant on streamlines, flux = delta psi)
DUP Q1466 -> ch25:psi (and ch25:cp-p623 / cp-p611)
DUP Q1467 -> ch25:psi (omega = -laplacian psi) and ch25:more-vort-streamfunction
DUP Q1468 -> ch25:complex
WROTE Q1469 -> ch25:cp-q1469
DUP Q1470 -> ch25:complex
DUP Q1471 -> ch25:complex / ch25:cyl
DUP Q1472 -> ch25:complex
WROTE Q1473 -> ch25:cp-q1473
DUP Q1474 -> ch25:complex (table of elementary flows) and ch25:cyl
WROTE Q1475 -> ch25:cp-q1475
WROTE Q1476 -> ch25:cp-q1476
DUP Q1477 -> ch25:conformal (circulation in Joukowski flow) / ch25:kj
DUP Q1478 -> ch25:conformal (Kutta condition fixes Gamma) / ch25:kj
DUP Q1479 -> ch25:more-blasius, ch25:cyl (Cp, Bernoulli), ch25:kj
Counts: WROTE 10, DUP 15, SKIP 0.
Corrections to source: Q1475 source wrote the Laplacian scale factor without modulus (correct: |g'|^2, verified symbolically); Q1476 source said the trailing edge arises where dzeta/dz=0 and points "closest to origin are stretched": the correct mechanism is the critical point z=a on the circle (angle doubling); Q1458/Q1461 formulas otherwise fine. Q1457 source claim that viscosity generates vorticity "through boundary layers" kept but added that irrotational flow solves full NS in the bulk.
Caveats: Q1462 states vorticity flux magnitude = (1/rho) dp/ds at the wall from memory (magnitude only, no numbers). Numerical checks in notes/onenote/cp_q073_verify.py (mean value, circulation, Joukowski chord 4.034, ellipse axes, Cp, w values).
