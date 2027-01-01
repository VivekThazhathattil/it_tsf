# cp_q080 report (Q1609..Q1632)
WROTE Q1609 -> ch25:cp-q1609
WROTE Q1610 -> ch25:cp-q1610
WROTE Q1611 -> ch25:cp-q1611
WROTE Q1612 -> ch25:cp-q1612
DUP Q1613 -> ch25:ring
WROTE Q1614 -> ch25:cp-q1614
WROTE Q1615 -> ch25:cp-q1615
DUP Q1616 -> ch25:ring (also ch25:more-r3-ring)
WROTE Q1617 -> ch25:cp-q1617
WROTE Q1618 -> ch25:cp-q1618
WROTE Q1619 -> ch25:cp-q1619
WROTE Q1620 -> ch25:cp-q1620
WROTE Q1621 -> ch25:cp-q1621
WROTE Q1622 -> ch25:cp-q1622
DUP Q1623 -> ch25:stretch
DUP Q1624 -> ch25:vteq
DUP Q1625 -> ch25:note-20241006-12
DUP Q1626 -> ch25:helicity
DUP Q1627 -> ch29:fjortoft
DUP Q1628 -> ch29:dual
DUP Q1629 -> ch29:vortices
WROTE Q1630 -> ch29:cp-q1630
DUP Q1631 -> ch29:dual
WROTE Q1632 -> ch28:cp-q1632
Counts: WROTE 14 (ch25: 12, ch28: 1, ch29: 1), DUP 10, SKIP 0.
Corrections to source answers: Q1614 circulation is Gamma=(1/2)int U_p^2 dt (source omits 1/2; "minimizes kinetic energy" rationale dropped); Q1610 blob delta is numerical, not an approximation of viscous diffusion; Q1620 nonlocal Biot-Savart is linear in vorticity, nonlinearity comes from advection/stretching; Q1630 scalar-gradient stretching in 2D is exponential (Batchelor), mixing inefficiency comes from vortex cores, and 2D vorticity is bounded but spatially intermittent (kurtosis grows); Q1632 stratified flow is quasi-horizontal with strong vertical shear, not decoupled 2D; Q1609 cut-off comes mainly from finite layer thickness, not viscous damping of short waves.
Verified numerically (cp_q080_verify.py): tanh-layer Rayleigh growth (max 0.19 U0/delta at k*delta=0.445, neutral at 1), ring Biot-Savart integral = Gamma/(4 pi R) ln(4R/l), viscous-core speed numbers in Q1622, Q1632 Ro/Bu numbers.
Caveats: quantitative experimental statements (formation number 3.6-4.5, Maxworthy R~x and U~x^-3, Re_Gamma thresholds of order 10^3) are literature values quoted from memory and hedged. Q1613/Q1616 DUP judged against ch25:ring (structure, filament comparison, dependence on Gamma, R, a).
