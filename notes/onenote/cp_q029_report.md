WROTE Q501 -> ch41:cp-q501
WROTE Q502 -> ch41:cp-q502
WROTE Q503 -> ch41:cp-q503
WROTE Q504 -> ch41:cp-q504
DUP Q505 -> ch41:cp-q390 (stability of FTCS/BTCS/CN; convergence via Lax in cp-q397)
WROTE Q506 -> ch41:cp-q506
DUP Q507 -> ch41:cp-q384 (FTCS grid-scale oscillations for r>1/2; also cp-q382)
WROTE Q508 -> ch41:cp-q508
DUP Q509 -> ch41:cp-q451 (ghost points vs one-sided, inconsistent boundary closure)
WROTE Q510 -> ch41:cp-q510
WROTE Q511 -> ch41:cp-q511
WROTE Q512 -> ch41:cp-q512
WROTE Q513 -> ch41:cp-q513
WROTE Q514 -> ch41:cp-q514
WROTE Q515 -> ch41:cp-q515
WROTE Q516 -> ch41:cp-q516
WROTE Q517 -> ch41:cp-q517
WROTE Q518 -> ch41:cp-q518
WROTE Q519 -> ch41:cp-q519
WROTE Q520 -> ch41:cp-q520
WROTE Q521 -> ch41:cp-q521
WROTE Q522 -> ch41:cp-q522
WROTE Q523 -> ch41:cp-q523
WROTE Q524 -> ch41:cp-q524
WROTE Q525 -> ch41:cp-q525
Corrections: source eigenvalue formula lambda_m=-(4/dx)sin^2 (Q519, Q520) fixed to -4/dx^2 (or -4 for the unscaled matrix); Lax-Friedrichs consistency (dx^2/dt term) stated in Q506 (source omitted it).
Verified numerically (numpy): amplification maxima for upwind/LF/LW at nu<=1 and 1.1; N=10,r=2 spectral radii (FTCS 6.80, BTCS 0.836, CN 0.822); non-normal example norm peak 38.7; acoustics |mu|=1.118; CN/BTCS observed orders (2.00 / 1.02-1.08); mu at z=-1000.
Caveat: no figures. Q505 DUP is a judgement call (Q390 + Q397 jointly cover it).
