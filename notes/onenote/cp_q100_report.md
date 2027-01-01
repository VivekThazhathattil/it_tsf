# cp_q100 report (batch q100, Q2023..Q2044)
WROTE Q2023 -> ch30:cp-q2023
WROTE Q2024 -> ch32:cp-q2024
DUP Q2025 -> ch30:quadrant
WROTE Q2026 -> ch30:cp-q2026
WROTE Q2027 -> ch30:cp-q2027
DUP Q2028 -> ch27:os
WROTE Q2029 -> ch27:cp-q2029
DUP Q2030 -> ch27:wk-45
WROTE Q2031 -> ch27:cp-q2031
DUP Q2032 -> ch27:poiseuille (also ch27:blasius, ch27:more-recdefs)
DUP Q2033 -> ch27:bypass
WROTE Q2034 -> ch27:cp-q2034
WROTE Q2035 -> ch27:cp-q2035
DUP Q2036 -> ch27:nonnormal
WROTE Q2037 -> ch27:cp-q2037
DUP Q2038 -> ch27:note-20241007-7
WROTE Q2039 -> ch27:cp-q2039
WROTE Q2040 -> ch27:cp-q2040
DUP Q2041 -> ch27:absolute
WROTE Q2042 -> ch28:cp-q2042
WROTE Q2043 -> ch26:cp-q2043
WROTE Q2044 -> ch15:cp-q2044
Counts: 14 WROTE, 8 DUP, 0 SKIP. Per chapter: ch15 1, ch26 1, ch27 7, ch28 1, ch30 3, ch32 1 (the ch27 count is cp-q2029, 2031, 2034, 2035, 2037, 2039, 2040 = 7; total 14).
Verification: cp_q100_verify.py (OS Chebyshev eigenvalue Re=1e4 alpha=1 gives c=0.23753+0.00374i; Gaster check on model dispersion; Landau amplitude; Ginzburg-Landau direct/adjoint/wavemaker peaks; sympy Lamb-Oseen azimuthal equation residual 0; Euler Jacobian eigenvalues and incoming-wave counts; Q-criterion for shear and rotation).
Corrections/caveats: source Q2032 "Im(c)=0" read as neutral condition (not used, DUP). Source Q2026 compressible discussion shortened to standard statements; source Q2033/Q2036 "G_max ~ Re^2" is stated as energy gain scaling for shear flows (Gustavsson/Trefethen et al.), used only as a scaling in Q2037. Q2025 judged DUP because ch30:quadrant already covers quadrants/ejections/sweeps; the hairpin-induced-events remark was not added.
