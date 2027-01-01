WROTE Q49 -> ch39:cp-q49
WROTE Q50 -> ch39:cp-q50
WROTE Q51 -> ch39:cp-q51
DUP Q52 -> ch39:cp-q8 (y'=y^{1/3}, y(0)=0 non-uniqueness, Lipschitz fails)
WROTE Q53 -> ch39:cp-q53
WROTE Q54 -> ch39:cp-q54
WROTE Q55 -> ch39:cp-q55
WROTE Q56 -> ch39:cp-q56
WROTE Q57 -> ch39:cp-q57
WROTE Q58 -> ch39:cp-q58
DUP Q59 -> ch39:cp-q15 (linear ODE global existence vs Picard-Lindelof; no blow-up since coefficients continuous)
WROTE Q60 -> ch39:cp-q60
Corrections: Q54 source's "x^{3/2} not Lipschitz" was confused (it is Lipschitz on bounded sets); replaced by x^2 (global) and x^2 sin(1/x^2) (local) examples. Q51: source needed Lh<1; added the factorial bound removing it. Q49: source example dy/dx=x/y+1 replaced by dy/dx=y/(x+y) where x/y is clearly simpler (checked numerically). Q58 h=1/4 checked numerically.
Caveat: verification script notes/onenote/cp_q005_verify.py (numpy only; no sympy available).
