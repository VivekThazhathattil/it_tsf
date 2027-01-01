# cp_q025 report (Q422..Q444)
WROTE Q422 -> ch41:cp-q422
WROTE Q423 -> ch41:cp-q423
WROTE Q424 -> ch41:cp-q424
WROTE Q425 -> ch41:cp-q425
WROTE Q426 -> ch41:cp-q426
WROTE Q427 -> ch41:cp-q427
WROTE Q428 -> ch41:cp-q428 (overlaps ch15:c2-p3 / ch15:more4-modeq only partly; adds characteristic-foot derivation and downwind instability)
DUP Q429 -> ch15:c2-p8 (Lax-Friedrichs from FTCS, numerical viscosity, stability, comparison with upwind)
WROTE Q430 -> ch41:cp-q430
DUP Q431 -> ch15:more6-iv-cfl (CFL meaning and necessity; the 2D/wave-equation CFL is written as Q440)
WROTE Q432 -> ch41:cp-q432
WROTE Q433 -> ch41:cp-q433 (also covers Q434)
DUP Q434 -> ch41:cp-q433 (dissipation vs dispersion and which scheme suffers more: same content)
WROTE Q435 -> ch41:cp-q435
WROTE Q436 -> ch41:cp-q436
WROTE Q437 -> ch41:cp-q437
DUP Q438 -> ch15:c2-p8 (why Lax-Friedrichs stabilises FTCS)
WROTE Q439 -> ch41:cp-q439
WROTE Q440 -> ch41:cp-q440
WROTE Q441 -> ch41:cp-q441
WROTE Q442 -> ch41:cp-q442
WROTE Q443 -> ch41:cp-q443
DUP Q444 -> ch41:cp-q353 (one-sided u_x, 3 points) and ch41:cp-q350 (4-point one-sided u_xx with -11/12 h^2 f'''' error)
Counts: WROTE 18, DUP 5, SKIP 0; all in ch41.
Corrections to the source answers:
- Q426: source says the 9-point stencil loses the M-matrix/maximum-principle property; wrong, its off-diagonals are still <=0 and A^-1>0 (checked); only the corrected high-order right-hand side (h^2/12 lap f) can break monotonicity.
- Q432/Q433/Q438 source: "cos(theta) damps grid-scale modes (theta~pi)" is wrong, |cos pi|=1; Lax-Friedrichs does not damp theta=pi (damps most at mid wave numbers).
- Q433/Q439: source's Lax-Friedrichs u_xxx coefficient -(a dx^2/6)(1-lam^2) is wrong; series of ln(xi) gives +(a dx^2/3)(1-lam^2). Upwind and Lax-Wendroff coefficients were correct.
- Q433: source claims Lax-Wendroff has the least phase error; at leading order the upwind phase error |(1-lam)(1-2lam)|/6 theta^2 is smaller than Lax-Wendroff's (1-lam^2)/6 theta^2 for 0<lam<1; Lax-Wendroff is best only in total (amplitude plus phase) error. Stated this way in the answer.
- Q422: source says Jacobi "damps high-frequency error effectively"; plain Jacobi leaves the checkerboard mode almost undamped (eigenvalue -cos(pi h)); needs weight ~0.8 (LFA smoothing factor 0.6 computed).
- Q427: source's red-black eigenvalue formula was garbled and dropped; used Young's theory (RB ordering is consistent: same rho and omega_opt). Smoothing factors 0.49 / 0.25 / 0.60 computed by brute-force Fourier analysis on a 32x32 periodic grid.
- Q425: source argued only for a "strict positive maximum"; the proof is given for the maximum itself, plus an explicit comparison-function stability bound.
Caveat: all numbers in cp_q025_verify.py (numpy/scipy/sympy; run without -I). Iteration counts are for a random right-hand side, zero start, residual reduction 1e-6, red-black ordering for Gauss-Seidel/SOR. Multigrid is my own small V(2,2) implementation. WENO5 ideal weights (1/10, 3/5, 3/10) are from Jiang-Shu, stated from memory.
