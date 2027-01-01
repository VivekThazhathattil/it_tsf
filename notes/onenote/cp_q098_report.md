# cp_q098 report (items Q1973..Q1997)
WROTE Q1973 -> ch11:cp-q1973
DUP Q1974 -> ch11:iq-3
WROTE Q1975 -> ch11:cp-q1975
DUP Q1976 -> ch11:more-diag (kappa debate; log vs power law also in the 1/7-vs-log question)
WROTE Q1977 -> ch15:cp-q1977
DUP Q1978 -> ch11:more-matching
WROTE Q1979 -> ch11:cp-q1979
WROTE Q1980 -> ch11:cp-q1980
DUP Q1981 -> ch11:more-matching
WROTE Q1982 -> ch11:cp-q1982
DUP Q1983 -> ch11:cp-q1980
WROTE Q1984 -> ch11:cp-q1984
WROTE Q1985 -> ch11:cp-q1985
WROTE Q1986 -> ch11:cp-q1986
WROTE Q1987 -> ch11:cp-q1987
WROTE Q1988 -> ch11:cp-q1988
DUP Q1989 -> ch11:cp-p148 (C_f=2(u_tau/U)^2; also covered inside ch11:cp-q1988)
DUP Q1990 -> ch11:cp-q1988
DUP Q1991 -> ch11:more-matching / chapter-11 note 20250124#78 (inner variables from dimensional analysis)
WROTE Q1992 -> ch11:cp-q1992
WROTE Q1993 -> ch11:cp-q1993
DUP Q1994 -> ch11:more6-iv-law
WROTE Q1995 -> ch11:cp-q1995
WROTE Q1996 -> ch11:cp-q1996
WROTE Q1997 -> ch11:cp-q1997

Counts: WROTE 16 (ch11: 15, ch15: 1), DUP 9, SKIP 0.
Corrections to source: Q1985 said APG makes the outer profile "fuller"; it is less full (larger shape factor), fixed. Q1984 source van Driest integral lacks the square root of the density ratio, fixed. Q1973 source puts VLSM effects at Re_tau>=1e5; they appear already at ~1e3, softened.
Caveats: numbers verified in cp_q098_verify.py (needs plain python with numpy/scipy; -I flag breaks imports here). Coles Pi=0.55, Blasius/Prandtl-type coefficients (0.0592, 0.074, Chilton-Colburn, mesolayer edge 3 sqrt(Re_tau), Zagarola-Smits/George-Castillo outer scale) are quoted from memory and marked so. Q1992 pipe values beyond Re_D=1e5 omitted (outside Blasius range).
