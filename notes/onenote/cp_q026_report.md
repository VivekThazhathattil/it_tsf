WROTE Q445 -> ch41:cp-q445
WROTE Q446 -> ch41:cp-q446
WROTE Q447 -> ch41:cp-q447
WROTE Q448 -> ch41:cp-q448
WROTE Q449 -> ch41:cp-q449
WROTE Q450 -> ch41:cp-q450
WROTE Q451 -> ch41:cp-q451
WROTE Q452 -> ch41:cp-q452
WROTE Q453 -> ch41:cp-q453
WROTE Q454 -> ch41:cp-q454
WROTE Q455 -> ch41:cp-q455
WROTE Q456 -> ch41:cp-q456
WROTE Q457 -> ch41:cp-q457

Corrections / notes:
- Q456: source claims the ghost u_{-1}=2b-u_1 gives u_xx(0)=2(u_1-u_0)/dx^2; actually it gives 2(b-u_0)/dx^2 (odd reflection, valid only if u_xx(0)=0). Rewritten; cell-centred/immersed-wall formula kept (correct).
- Q455: source's garbled Laplacian replaced by the standard (alpha,beta,gamma)/J form.
- Q446: added the nuance that a ghost-eliminated boundary row may have O(dx) truncation yet give O(dx^2) error; BC equation itself must be O(dx^2). Verified numerically (-u''=-e^x: orders 2.00/2.0x/1.0 for ghost/3-pt/2-pt closures).
- Verified by numpy/sympy: 5-pt weights and -1/5 error constant, LW and wave-equation boundary updates, symmetrisability and spectrum of Neumann matrix, 2D all-Neumann convergence (order 2), condition numbers quoted in Q457. No figures.
- Staged ch41 only; no duplicates found (nearest staged: Q353 second-order one-sided, Q356 central fourth-order: different tasks).
