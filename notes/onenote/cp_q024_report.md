# cp_q024 report (Q403..Q421)
WROTE Q403 -> ch41:cp-q403
WROTE Q404 -> ch41:cp-q404
DUP Q405 -> ch15:more6-cn (CN vs backward Euler: amplification factors, L-stability, when each is better)
DUP Q406 -> ch15:more6-cn (CN oscillations for stiff modes, amplitude preservation vs BE)
WROTE Q407 -> ch41:cp-q407
WROTE Q408 -> ch41:cp-q408
WROTE Q409 -> ch41:cp-q409
WROTE Q410 -> ch41:cp-q410
WROTE Q411 -> ch41:cp-q411
DUP Q412 -> ch15:more6-cn (damping of CN vs BE)
DUP Q413 -> ch15:more6-cn (CN with very large time step, xi -> -1)
WROTE Q414 -> ch41:cp-q414
WROTE Q415 -> ch41:cp-q415
DUP Q416 -> ch41:cp-q415 (same 5-point Taylor expansion and O(h^2) truncation error)
WROTE Q417 -> ch41:cp-q417
WROTE Q418 -> ch41:cp-q418
WROTE Q419 -> ch41:cp-q419
WROTE Q420 -> ch41:cp-q420
WROTE Q421 -> ch41:cp-q421
Corrections: Q417 east-boundary Neumann RHS sign (source +2q/h, correct -2q/h i.e. -2hq in unscaled form); Q415/Q416 source used inconsistent truncation-error signs (now discrete minus exact, +h^2/12(...)); Q410 source's lagged linearisation is only first order (verified numerically; extrapolated lagging or Newton gives second order).
Caveats: Q405/406/412/413 skipped as duplicates of the ch15 CN-vs-BE question (one DUP target); q022/q023 not yet staged when checking, so overlaps with them (e.g. FTCS/BTCS stability) not checked. No figures. Verification: notes/onenote/cp_q024_verify.py and cp_q024_verify_burgers.py.
