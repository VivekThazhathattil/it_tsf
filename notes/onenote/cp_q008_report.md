# cp_q008 report (batch q008: Q98..Q118)
WROTE Q98 -> ch39:cp-q98
WROTE Q99 -> ch39:cp-q99
WROTE Q100 -> ch39:cp-q100
WROTE Q101 -> ch39:cp-q101
WROTE Q102 -> ch39:cp-q102
WROTE Q103 -> ch39:cp-q103
WROTE Q104 -> ch39:cp-q104
WROTE Q105 -> ch39:cp-q105
WROTE Q106 -> ch39:cp-q106
DUP Q107 -> ch39:cp-q106 (same derivation of reduction of order, step by step)
WROTE Q108 -> ch39:cp-q108
WROTE Q109 -> ch39:cp-q109
WROTE Q110 -> ch39:cp-q110
WROTE Q111 -> ch39:cp-q111
DUP Q112 -> ch39:cp-q108 (independence via Wronskian W = y1^2 v' = exp(-int p))
WROTE Q113 -> ch39:cp-q113
WROTE Q114 -> ch39:cp-q114
WROTE Q115 -> ch39:cp-q115
WROTE Q116 -> ch39:cp-q116
WROTE Q117 -> ch39:cp-q117
WROTE Q118 -> ch39:cp-q118

Corrections to source answers:
- Q100: source says y''-3y'+2y=e^x+x^2 "admits polynomial-exponential trial"; e^x is resonant (roots 1,2), trial needs x e^x. Particular solution given and verified.
- Q114: source writes the operator factorisation as L=(D-phi1)Ltilde; correct order is L=Ltilde(D-phi1) (known solution in kernel of the right factor). Source's m-known-solutions construction (y=sum u_j y_j with constraints) is variation of parameters and does not lower the order; replaced by iterated reduction with u_j=(y_j/y_1)'.
- Q111: sign of Q1 divergence at x=-1 is also +log (not odd); stated correctly.
Caveats: Q99 and Q101 overlap but cover distinct tasks (L[y_p]=g computation for any continuous g vs uniqueness/role of W). Verification script: notes/onenote/cp_q008_verify.py (sympy checks of Q98, 100, 102, 103, 105, 109-111, 114, 117). No figures. Items Q103 and Q102 mention each other only in words.
