WROTE Q1658 -> ch26:cp-q1658
WROTE Q1659 -> ch26:cp-q1659
DUP Q1660 -> ch27:couettepipe (also ch26:more-transient-growth)
WROTE Q1661 -> ch26:cp-q1661
WROTE Q1662 -> ch26:cp-q1662
DUP Q1663 -> ch26:poiseuille (also ch24:poiseuille)
DUP Q1664 -> ch26:poiseuille
DUP Q1665 -> ch26:poiseuille (flow rate)
DUP Q1666 -> ch26:poiseuille (shear stress)
DUP Q1667 -> ch24:more4-exact-table (peak/mean speed; Umax=2Ub also in ch26:poiseuille)
DUP Q1668 -> ch24:poiseuille and ch26:more5-cf (f=64/Re, Darcy vs Fanning)
WROTE Q1669 -> ch26:cp-q1669
DUP Q1670 -> ch26:cp-q1369 (HP dissipation = pump power)
WROTE Q1671 -> ch26:cp-q1671
WROTE Q1672 -> ch26:cp-q1672
DUP Q1673 -> ch24:tc
WROTE Q1674 -> ch26:cp-q1674
DUP Q1675 -> ch24:tc (torque)
DUP Q1676 -> ch27:tc (Rayleigh criterion)
DUP Q1677 -> ch27:tc (Ta, Re_c, onset)
WROTE Q1678 -> ch27:cp-q1678
WROTE Q1679 -> ch27:cp-q1679
DUP Q1680 -> ch27:tc ("Beyond the first bifurcation") / ch27:chaos
DUP Q1681 -> ch27:tc (radius ratio, counter-rotation); gap width / end walls not separately treated
WROTE Q1682 -> ch27:cp-q1682
Counts: WROTE 11, DUP 14, SKIP 0. Chapters: ch26 x8, ch27 x3.
Corrections to source: Q1664/1666 sign (tau_rz = r/2 dp/dz is negative); Q1675 torque sign written positive for Omega_i>Omega_o (source T=-4 pi mu L B has a sign slip given tau_r_theta=-2 mu B/r^2, torque by fluid on cylinder); Q1659 slip Couette formula checked correct. Q1681 source claim "small eta lowers threshold" is not straightforwardly right (threshold in Re_i rises as eta->1).
Caveats: numbers verified in cp_q082_verify.py (sympy/numpy). Q1682 dynamo/MRI statements are qualitative; no figures. Entrance-length coefficient 0.05 is the textbook estimate, stated as such. Turbulent 1/7 power law is an empirical fit.
