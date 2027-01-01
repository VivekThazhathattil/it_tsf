# cp_q028 report (Q476..Q500)
WROTE Q476 -> ch41:cp-q476
WROTE Q477 -> ch41:cp-q477
WROTE Q478 -> ch41:cp-q478
WROTE Q479 -> ch41:cp-q479
WROTE Q480 -> ch41:cp-q480
WROTE Q481 -> ch41:cp-q481
DUP Q482 -> ch41:cp-q479 (necessary vs sufficient, CFL vs von Neumann, FTCS counterexample covered there)
WROTE Q483 -> ch41:cp-q483
WROTE Q484 -> ch41:cp-q484
WROTE Q485 -> ch41:cp-q485
DUP Q486 -> ch41:cp-q383 (FTCS von Neumann r<=1/2; 1D is the d=1 case)
DUP Q487 -> ch41:cp-q389
WROTE Q488 -> ch41:cp-q488
DUP Q489 -> ch41:cp-q390
DUP Q490 -> ch41:cp-q384
WROTE Q491 -> ch41:cp-q491
DUP Q492 -> ch41:cp-q390 (also cp-q395)
WROTE Q493 -> ch41:cp-q493
WROTE Q494 -> ch41:cp-q494
WROTE Q495 -> ch41:cp-q495
WROTE Q496 -> ch41:cp-q496
DUP Q497 -> ch41:cp-q390
WROTE Q498 -> ch41:cp-q498
DUP Q499 -> ch41:cp-q498 (z in [-4r,0] included there)
DUP Q500 -> ch41:cp-q383 (d-dimensional r<=1/(2d))
Corrections/caveats: Q484 source claimed DG dt ~ 1/p (then 1/p^2); computed DG upwind spectral radius (rho h/c = 2,6,11.8,19.2,27.8,37.8 for p=0..5, ~(p+1)^2) and exact RK(p+1) Courant limits 1,0.333,0.210,0.145 (p=0..3): 1/(2p+1) is a low-p rule, asymptotics are p^-2. Linear upwind-biased + RK3 limits 1.26/1.63/1.43 (orders 1/3/5) computed; WENO working C~0.4-0.6 stated as "of order". Q478 sum-of-Courant limit stated only for unsplit first-order upwind (verified numerically). Q485 source "N~Re^{9/4}" is the grid-point count; total DNS cost Re^3 stated. Existing ch15 interview CFL and C2-Sol021-2 (Lax-Friedrichs) overlap partly with Q476/477/479/480 but ask different tasks, so written. Numbers verified with numpy; no figures.
