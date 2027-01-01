# cp_q077 report (items Q1542..Q1565)
WROTE Q1544 -> ch25:cp-q1544
DUP Q1542 -> ch25:vteq (also ch25:note-20250117-9)
DUP Q1543 -> ch25:helmholtz
WROTE Q1544 -> ch25:cp-q1544 (see above)
DUP Q1545 -> ch25:stretch
DUP Q1546 -> ch25:note-20250117-9
WROTE Q1547 -> ch25:cp-q1547
DUP Q1548 -> ch25:more-r3-maxprinciple (also ch25:stretch)
DUP Q1549 -> ch25:vteq (compressible form, baroclinic examples also in ch25:note-20250117-9, ch25:stretch)
WROTE Q1550 -> ch29:cp-q1550
WROTE Q1551 -> ch25:cp-q1551
WROTE Q1552 -> ch25:cp-q1552
WROTE Q1553 -> ch25:cp-q1553 (3D Euler blow-up; ch24:more-ns-regularity treats Navier-Stokes only)
DUP Q1554 -> ch25:stretch
DUP Q1555 -> ch25:helmholtz
DUP Q1556 -> ch25:note-20241006-25
DUP Q1557 -> ch25:kelvin
DUP Q1558 -> ch25:helmholtz (also ch25:note-20241006-25)
DUP Q1559 -> ch25:vteq (also ch25:helmholtz)
DUP Q1560 -> ch25:stretch (also ch25:note-20241006-12)
DUP Q1561 -> ch25:stretch
DUP Q1562 -> ch25:cp-q1544 (staged here; also ch25:more-r3-maxprinciple)
WROTE Q1563 -> ch25:cp-q1563
WROTE Q1564 -> ch25:cp-q1564
DUP Q1565 -> ch25:kelvin
Counts: WROTE 8 (ch25: 7, ch29: 1), DUP 16, SKIP 0 (Q1544 listed twice above; the first line is the summary entry).
Corrections to source: in the axisymmetric-with-swirl theta equation the source has +u_theta*omega_r/r; the verified form (sympy, against the Cartesian vector equation) is omega_r(d_r u_theta - u_theta/r) + omega_z d_z u_theta + u_r omega_theta/r. Source's Laplacian terms are -omega/r^2 (not -2). Ring speed uses -1/4 (uniform core) instead of the unspecified constant C.
Caveats: Q1553 statement that 3D Euler blow-up (smooth data, unbounded domain) is open is from memory (known computer-assisted results exist for related problems with boundaries); phrased as "to my knowledge". Verification script: notes/onenote/cp_q077_verify.py (all identities and numbers checked; compressible linear-flow test in the script printed omega without the rho factor, the answer text uses the analytic result).
