# a_ch41_4 log: ch41 qa blocks 139-182 (Q476 ... user Q14)
Numerics rechecked with scripts/audit_ch41_4_check.py and audit_ch41_4_check2.py (DG/WENO limits, tables, eigenvalues).
## Substantive errors
- Q493 (cp-q493): FTCS r=0.6 row of the refinement table wrong (3.9e3, 6.5e32, "overflow"); recomputed 7.7e-3, 2.2e3, 3.7e32, 2.9e149 (no overflow in double precision).
- Q532: "physical effects ... disappear as dx->0" was wrong/garbled; physical effects stay unchanged, numerical ones vanish. FIXED.
- Q498: lambda_min/lambda_max used inconsistently (largest magnitude vs smallest); notation fixed.
## Per question
Q476 OK. Q477 CLARIFIED (what LW cancels). Q478 GLOSS+1 (convex combination). Q479 GLOSS+1 (well-posed). Q480 OK. Q481 OK. Q483 OK. Q484 OK (DG rho*h/c, DG and WENO CFL limits reproduced). Q485 GLOSS+1 (Kolmogorov length). Q488 GLOSS+1 (A-stability). Q491 OK. Q493 FIXED. Q494 OK (eigenvalue -26668 reproduced). Q495 OK. Q496 OK (table reproduced). Q498 FIXED/CLARIFIED. Q526 GLOSS+1 (power-boundedness). Q527 OK. Q528 GLOSS+1 (Jordan block; norms checked). Q529 OK. Q530 OK. Q531 OK. Q532 FIXED. Q534 OK (cubic coefficient rederived). Q535 OK. Q536 GLOSS+1 (Gibbs oscillations). Q537 OK. Q538 OK. Q539 OK. Q540 OK. Q541 OK. Q542 OK. Q543 OK (-0.20/1.20 reproduced). Q544 CLARIFIED (eigenvalue notation). Q545-Q548 OK. Q549 OK. Q550 OK. AQ2D#15 GLOSS+1 (Rankine--Hugoniot). AQ2D#16 CLARIFIED (removed unverifiable "confirmed on 40-interval grid" claim; Thom, pressure BCs rederived). user Q11--13 OK (unverified numbers, left). user Q14 OK (weighted-Jacobi factors checked; multigrid cycle numbers not rerun).
No figures added (Q545 already has one).
