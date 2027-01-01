WROTE Q1633 -> ch26:cp-q1633
DUP Q1634 -> ch26:cp-q1633 (unidirectional flow and why Couette/Poiseuille are exact is covered there and by ch24:couette, ch24:poiseuille)
DUP Q1635 -> ch24:poiseuille
DUP Q1636 -> ch24:couette
WROTE Q1637 -> ch24:cp-q1637
DUP Q1638 -> ch24:stokesflow
WROTE Q1639 -> ch24:cp-q1639
WROTE Q1640 -> ch26:cp-q1640
WROTE Q1641 -> ch26:cp-q1641
WROTE Q1642 -> ch26:cp-q1642
DUP Q1643 -> ch24:poiseuille
DUP Q1644 -> ch24:poiseuille (parabola from constant curvature and linear stress)
DUP Q1645 -> ch24:poiseuille (Q=2Gh^3/3mu)
DUP Q1646 -> ch24:poiseuille (tau_w=Gh, linear stress)
DUP Q1647 -> ch24:poiseuille (U_b = 2/3 u_max)
WROTE Q1648 -> ch26:cp-q1648
DUP Q1649 -> ch26:more-transient-growth (also ch26:more-orr-sommerfeld)
WROTE Q1650 -> ch26:cp-q1650
WROTE Q1651 -> ch26:cp-q1651
WROTE Q1652 -> ch26:cp-q1652
DUP Q1653 -> ch24:couette (P=0 case)
DUP Q1654 -> ch24:couette
DUP Q1655 -> ch24:couette (tau = mu U/h constant)
DUP Q1656 -> ch24:couette
DUP Q1657 -> ch24:couette (back-flow condition dp/dx > 2 mu U/h^2)
Corrections: Q1639 source says Stokes equations are invariant under u->-u, t->-t; there is no time in them, correct statement is (u,p)->(-u,-p) with reversed boundary velocities. Q1648 source had the sign of the pressure term wrong in d(u tau)/dy (correct: u dp/dx + mu u'^2); the final result G Q is right. Q1637 source claims instantaneous adjustment; rewritten as quasi-steady (viscous time L^2/nu), consistent with Q1633 source. Q1651 source: slip result correct (u_w=G L_s h/mu, factor 1+3L_s/h); its stream of consciousness about wall shear removed (tau_w = G h unchanged for fixed G).
Verification: sympy check of dissipation integral = G Q, slip flow-rate factor and numbers (scratchpad v81.py). Caveat: ch24:couette/poiseuille are broad existing answers; Q1650 kept since it is a comparison across geometries.
