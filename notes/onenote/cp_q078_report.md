# cp_q078 report
DUP Q1566 -> ch25:kelvin (full proof, assumptions)
DUP Q1567 -> ch25:kelvin (conditions; also covered by ch25:cp-q1570)
WROTE Q1568 -> ch25:cp-q1568
WROTE Q1569 -> ch25:cp-q1569
WROTE Q1570 -> ch25:cp-q1570
DUP Q1571 -> ch25:helmholtz
WROTE Q1572 -> ch25:cp-q1572
DUP Q1573 -> ch25:cp-q1569 (same compressible Tds derivation)
WROTE Q1574 -> ch25:cp-q1574
DUP Q1575 -> ch24:circ
DUP Q1576 -> ch25:helmholtz
DUP Q1577 -> ch25:kelvin / ch25:kj
WROTE Q1578 -> ch28:cp-q1578
DUP Q1579 -> ch25:biotsavart
DUP Q1580 -> ch25:biotsavart / ch25:iq-5
DUP Q1581 -> ch25:iq-5
WROTE Q1582 -> ch25:cp-q1582
DUP Q1583 -> ch25:iq-5
DUP Q1584 -> ch25:cp-q1582
DUP Q1585 -> ch25:more-lifting-line
WROTE Q1586 -> ch25:cp-q1586
WROTE Q1587 -> ch25:cp-q1587
WROTE Q1588 -> ch25:cp-q1588
Corrections: Q1583 source had cos(theta1)-cos(theta2) with inconsistent angle convention (not used, DUP). Q1580 source integral value 2/r^2 correct. Q1570 source "Coriolis not conserved" kept; I added the absolute-circulation conserved form 2*Omega.A. Q1586 source said energy diverges logarithmically; I added the Rankine value (ln(R/a)+1/4).
Verified numerically: cp_q078_verify.py (Rankine energy, Rosenhead-Moore max, horseshoe downwash 1/pi, shock entropy jumps, PV example). Q1569 and Q1570/1574 overlap partly in content (circulation equation) but ask different tasks. Q1578 placed in ch28 (compressible).
Count: WROTE 10 (ch25 x9, ch28 x1), DUP 13, SKIP 0.
