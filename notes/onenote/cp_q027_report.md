# cp_q027 report (batch q027, Q458..Q475)
WROTE Q458 -> ch41:cp-q458
WROTE Q459 -> ch41:cp-q459
WROTE Q460 -> ch41:cp-q460
WROTE Q461 -> ch41:cp-q461
WROTE Q462 -> ch41:cp-q462
WROTE Q463 -> ch41:cp-q463
WROTE Q464 -> ch41:cp-q464
WROTE Q465 -> ch41:cp-q465
WROTE Q466 -> ch41:cp-q466
WROTE Q467 -> ch41:cp-q467
WROTE Q468 -> ch41:cp-q468
WROTE Q469 -> ch41:cp-q469
WROTE Q470 -> ch41:cp-q470
WROTE Q471 -> ch41:cp-q471
WROTE Q472 -> ch41:cp-q472
DUP Q473 -> ch15:more6-iv-cfl (physical meaning of CFL, why CFL<=1 needed for explicit advection)
DUP Q474 -> ch41:cp-q459 (FTCS unconditionally unstable; upwind contrast is in cp-q461/cp-q472)
DUP Q475 -> ch41:cp-q469 (same explicit wave-equation scheme, same G-quadratic, same |r|<=1)

Corrections to source answers:
- Q468: sign of the Lax-Wendroff modified-equation u_xxx term was reversed; correct is -(c dx^2/6)(1-r^2) u_xxx (checked against arg G).
- Q467: applying one-sided (backward) upwind with the full matrix A is unstable for the negative eigenvalue -c (rho(G)=2 at rc=0.5 numerically); correct upwind needs flux splitting A=A+ + A-. Also added the sufficiency caveat for rho(G)<=1.
- Q471: Dirichlet eigenvalues 1-4r sin^2(k pi/(2(N+1))), source had 2N.
- Q466: "weak stability" terminology varies; flagged in text.
Numerics verified in notes/onenote/cp_q027_verify.py (all G formulas, thresholds, 2-D limits, leapfrog roots, system upwind, matrix eigenvalues, LW phase).
No figures. Caveat: Q473 DUP is a judgement (ch15 item is an interview question with simulations; Q473 asks the same why/physical interpretation).
