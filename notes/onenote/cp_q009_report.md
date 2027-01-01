WROTE Q119 -> ch39:cp-q119
WROTE Q120 -> ch39:cp-q120
DUP Q121 -> ch39:cp-q120 (same three root cases of the indicial equation)
WROTE Q122 -> ch39:cp-q122
WROTE Q123 -> ch39:cp-q123
WROTE Q124 -> ch39:cp-q124
WROTE Q125 -> ch39:cp-q125
WROTE Q126 -> ch39:cp-q126
WROTE Q127 -> ch39:cp-q127
WROTE Q128 -> ch39:cp-q128
WROTE Q129 -> ch39:cp-q129 (added a verified example x^2y''-2y=x^3)
WROTE Q130 -> ch39:cp-q130
WROTE Q131 -> ch39:cp-q131
WROTE Q132 -> ch39:cp-q132
DUP Q133 -> ch39:cp-q132 (Abel's identity proof)
WROTE Q134 -> ch39:cp-q134
WROTE Q135 -> ch39:cp-q135
DUP Q136 -> ch39:cp-q132 (zero-or-never-zero dichotomy is part of that answer)
WROTE Q137 -> ch39:cp-q137
WROTE Q138 -> ch39:cp-q138
WROTE Q139 -> ch39:cp-q139
WROTE Q140 -> ch39:cp-q140
WROTE Q141 -> ch39:cp-q141
WROTE Q142 -> ch39:cp-q142
WROTE Q143 -> ch39:cp-q143
Corrections to source answers:
- Q130: the fourth-order example x^4y''''-2x^3y'''+x^2y''=0 has indicial polynomial m(m-1)(m^2-7m+11), not m(m-1)^3; roots 0, 1, (7+-sqrt5)/2 (sympy-verified), so no logarithms. Source solution was wrong.
- Q128: source claimed the Frobenius recursion forces the series to collapse "unless only one coefficient survives" in a loose way; rewritten with the proper recursion I(r+n)c_n=-sum(...) and noted no log arises for integer-separated roots.
- Q143: source said Abel "may fail" for discontinuous coefficients; corrected: it holds across bounded jumps (W continuous, Lebesgue integral), fails only for non-integrable singular p or imposed interface jump conditions.
- Q119/Q126/Q131: dropped loosely justified claims (crack tips, boundary-layer similarity); Q126 source typo yp=-u1y1+u2y2 not reproduced.
Verification: notes/onenote/cp_q009_verify.py (sympy; run without -I since sympy is in the user site).
