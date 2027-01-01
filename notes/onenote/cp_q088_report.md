# cp_q088 report (items Q1789..Q1804)
DUP Q1789 -> ch29:multifractal (also ch29:anom, ch29:k62)
DUP Q1790 -> ch29:k62 (also ch29:ps-t8)
DUP Q1791 -> ch29:multifractal
WROTE Q1792 -> ch29:cp-q1792
WROTE Q1793 -> ch29:cp-q1793
WROTE Q1794 -> ch10:cp-q1794
WROTE Q1795 -> ch12:cp-q1795
DUP Q1796 -> ch29:ps-p56 (also ch29:ps-p61, ch29:ps-t1)
WROTE Q1797 -> ch30:cp-q1797
DUP Q1798 -> ch29:more-convergence
DUP Q1799 -> ch20:comp-p3-9 (also ch20:comp-p3-6, ch33:ml-15-2)
DUP Q1800 -> ch20:comp-p3-6
DUP Q1801 -> ch10 qa [20250106#12] (unlabelled; also ch20:comp-p3-9)
DUP Q1802 -> ch20:rp-20241010-6 (also ch32:more2-neff)
WROTE Q1803 -> ch10:cp-q1803
WROTE Q1804 -> ch10:cp-q1804
Counts: WROTE 7, DUP 9, SKIP 0. Per chapter: ch10 x3, ch12 x1, ch29 x2, ch30 x1.
Corrections to source answers: Q1792/Q1793 source says She-Leveque zeta_p ~ p/9 for p->inf; correct asymptote is p/9+2 (slope 1/9). Q1804 source claims tau_e/tau_d << 1 for grid turbulence; since dk/dt=-eps, tau_d=k/eps and tau_e=u'^2/eps=(2/3)tau_d, so the ratio is 2/3 (O(1)). Q1803 source keeps a transport term T in the homogeneous stationary k budget; in homogeneous turbulence T=0 and stationarity needs forcing (P+F=eps).
Caveats: Q1794 claim "wall turbulence has strongest intermittency overall" in the source was softened (no single ranking). Derivative skewness ~ -0.5 and exponent ranges given as "of order". Numbers verified in notes/onenote/cp_q088_verify.py.
