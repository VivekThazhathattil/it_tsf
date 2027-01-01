# cp_q021 report (Q345..Q356)
WROTE Q345 -> ch40:cp-q345
DUP Q346 -> ch40:cp-q231 (staged in cp_q014: maximum principle for Laplace and heat equations)
WROTE Q347 -> ch40:cp-q347
WROTE Q348 -> ch40:cp-q348
DUP Q349 -> ch15:c2-p2 (also c2-p3, c2-p4: forward/backward/central difference by Taylor with truncation errors)
WROTE Q350 -> ch41:cp-q350 (central f'' is also in ch15:c2-p5; kept for the one-sided comparison and 4-point one-sided formula)
WROTE Q351 -> ch41:cp-q351
WROTE Q352 -> ch41:cp-q352
WROTE Q353 -> ch41:cp-q353
WROTE Q354 -> ch41:cp-q354
DUP Q355 -> ch41:cp-q354 (central vs one-sided: same content as Q354)
WROTE Q356 -> ch41:cp-q356 (compact-scheme derivation overlaps ch15:20250322#254, but the explicit five-point f', f'' formulas are new)
Corrections: Q356 source had "alpha = a/6" garbled as "a/..."; used the correct conditions a=1+2alpha, alpha=a/6 -> alpha=1/4, a=3/2. Q345 Poisson-kernel and Q349-Q356 stencils verified in cp_q021_verify.py (sympy/numpy). Q347 proof sketch: added boundedness of S_g, Harnack argument and an irregular-point example; Q348 added the continuous-f counter-example (stated from memory, standard).
