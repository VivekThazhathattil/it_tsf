# cp_q013 report (Q197..Q217)
WROTE Q197 -> ch40:cp-q197
WROTE Q198 -> ch40:cp-q198
WROTE Q199 -> ch40:cp-q199
WROTE Q200 -> ch40:cp-q200
DUP Q201 -> ch40:cp-q200 (canonical forms derivation, same content)
DUP Q202 -> ch40:cp-q200 (characteristics to canonical form)
WROTE Q203 -> ch40:cp-q203
WROTE Q204 -> ch40:cp-q204
WROTE Q205 -> ch40:cp-q205
WROTE Q206 -> ch40:cp-q206
WROTE Q207 -> ch40:cp-q207
WROTE Q208 -> ch40:cp-q208
WROTE Q209 -> ch40:cp-q209
WROTE Q210 -> ch40:cp-q210
DUP Q211 -> ch40:cp-q198 (invariance of Delta under linear maps)
DUP Q212 -> ch40:cp-q209 (discriminant vs eigenvalues, included there)
WROTE Q213 -> ch40:cp-q213
WROTE Q214 -> ch40:cp-q214
DUP Q215 -> ch40:cp-q200 (stepwise choice of characteristics by sign of Delta; also ch40:cp-q210)
WROTE Q216 -> ch40:cp-q216
DUP Q217 -> ch40:cp-q206 (variable coefficients, mixed type; limitations covered there)

Counts: WROTE 15, DUP 6, SKIP 0. All in ch40 (no ch40 file exists yet; no existing site questions on PDE classification).
Conventions: Q197-Q198, Q199 source used discriminant B^2-AC for the 2B form; staged answers use B^2-4AC uniformly and mention the other form. Q198 source's P-tilde convention kept (J^-1 P J^-T).
Corrections: Q203 source Cauchy-Laplace example given only as e^{|k|y} growth; replaced by explicit sin(nx)sinh(ny)/n^2 counterexample. Q206/Q217 source called M the local Mach number in a linear equation; staged text notes the nonlinear transonic case makes the type solution-dependent. Source Q207 parabolic degeneracy claim made precise (first-order term in the null direction required).
Verification: notes/onenote/cp_q013_verify.py (sympy): hyperbolic example, parabolic example, rotation formula and numeric angle/eigenvalues, Tricomi characteristics, Laplace Cauchy counterexample.
