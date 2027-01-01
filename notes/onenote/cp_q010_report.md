# cp_q010 report (Q144..Q165): 22 WROTE, 0 DUP, 0 SKIP, all in ch39
WROTE Q144 -> ch39:cp-q144
WROTE Q145 -> ch39:cp-q145
WROTE Q146 -> ch39:cp-q146
WROTE Q147 -> ch39:cp-q147
WROTE Q148 -> ch39:cp-q148
WROTE Q149 -> ch39:cp-q149
WROTE Q150 -> ch39:cp-q150
WROTE Q151 -> ch39:cp-q151
WROTE Q152 -> ch39:cp-q152
WROTE Q153 -> ch39:cp-q153
WROTE Q154 -> ch39:cp-q154
WROTE Q155 -> ch39:cp-q155
WROTE Q156 -> ch39:cp-q156
WROTE Q157 -> ch39:cp-q157
WROTE Q158 -> ch39:cp-q158
WROTE Q159 -> ch39:cp-q159
WROTE Q160 -> ch39:cp-q160
WROTE Q161 -> ch39:cp-q161
WROTE Q162 -> ch39:cp-q162
WROTE Q163 -> ch39:cp-q163
WROTE Q164 -> ch39:cp-q164
WROTE Q165 -> ch39:cp-q165
## Corrections to source answers
- Q144: the source's sign in dW/dx (with W=p(y_m y_n'-y_n y_m')) and in W(b)-W(a)+(...)=0 was reversed; corrected to dW/dx=(lam_m-lam_n) w y_m y_n.
- Q154/Q157: source claims y''+y/x^3=0 behaves like e^{1/x} or e^{+-2/sqrt x}; it actually oscillates, y ~ x^{3/4} cos(2/sqrt x + phase) (WKB). Corrected (and Q145 uses the correct form).
- Q152: source says J_{-nu} independent only if 2nu not integer; precisely J_{-nu} is dependent only for integer nu (half-integer nu fine). Stated.
- Q155: source's monodromy argument replaced by the elementary leading-power independence argument (monodromy kept for complex roots).
## Verification
cp_q010_verify.py (sympy): Q147 series and closed forms, Q152 Bessel series residual, Q153 Laguerre L_3 coefficients and ODE, Q163/Q164/Q165 Laplace results and ODE checks. No figures.
Caveat: sympy not available with python -I, ran without -I (script only).
