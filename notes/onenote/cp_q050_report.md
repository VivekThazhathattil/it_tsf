# cp_q050 report (Q983..Q1007)
DUP Q983 -> ch21:arith
WROTE Q984 -> ch21:cp-q984
WROTE Q985 -> ch21:cp-q985
WROTE Q986 -> ch21:cp-q986
WROTE Q987 -> ch21:cp-q987
WROTE Q988 -> ch21:cp-q988
DUP Q989 -> ch21:lzuniv
DUP Q990 -> ch21:lz
DUP Q991 -> ch21:lz
DUP Q992 -> ch21:lz
DUP Q993 -> ch21:lzuniv
DUP Q994 -> ch21:lzuniv
WROTE Q995 -> ch21:cp-q995
DUP Q996 -> ch21:lzuniv
WROTE Q997 -> ch21:cp-q997
WROTE Q998 -> ch21:cp-q998
DUP Q999 -> ch20:types
DUP Q1000 -> ch20:types
DUP Q1001 -> ch02:cp-q786 (also ch02:cp-q762)
WROTE Q1002 -> ch02:cp-q1002
WROTE Q1003 -> ch02:cp-q1003
DUP Q1004 -> ch01:cp-q846
WROTE Q1005 -> ch02:cp-q1005
DUP Q1006 -> ch20:sanov
WROTE Q1007 -> ch21:cp-q1007
Corrections/caveats: Q1005 source says the type code has regret O(m log n); I added that the worst case (one repeated letter) is about (m-1)log n while typical types give (m-1)/2 log n, and gave the correct constant log(sqrt(pi)/Gamma(m/2)) for the NML regret (verified by exact sums). Source claim of CTW "O(nD)" and LZ redundancy ~ n loglog n/log n kept. Q983 judged a dup because ch21:arith already decodes AABA explicitly. Numerics in cp_q050_verify.py. Source figures (patent dates, JPEG/CABAC saving percentages) given as approximate.
