# a_ch10_3 log (ch10, questions 93-138)
## Substantive errors found (fixed)
- Q96 (JQ10#2): co-flowing jet far field was said to equal the wake of a *self-propelled* body (zero net momentum): wrong; now: towed-body wake scalings with reversed sign.
- Q98 (JQ10#4): "only two combinations give a length" -> only one.
- Q122 (P70): Step 2 argued V and W have the same distribution at any (x,r); true only on the axis (contradicted Step 4). Restricted to r=0.
- Q124 (P74): viscous-term order was O(eps U^2/(delta Re)); correct O(U^2/(delta Re)); condition restated Re >> 1/eps.
- Q118 (P65): "1/U0 decays linearly" -> grows linearly.
- Q94 (IQ10#5): "phase-averaged means" -> long-time-averaged means.
- Q97 (JQ10#3): span-wise box sentence was inconsistent (L_z >= 2x streamwise scale vs L_z = L_x/2..L_x); rewritten, flagged as from memory.
- Q129 (P94): temporal-layer "sign carries over" claim unjustified (V=0 in temporal layer, limit singular); rewritten.
- Q128 (P93): "common mistake" about y0 was wrong/misleading; rewritten (stress peak drifts, y0'<0).
- Q99 (JQ10#5): pressure recovery "a few diameters" -> more than ~10 D.
- Q111 (P53): interval upper end 11.39 -> 11.40 (rounding).
## Per question
93 FIXED (soften relaminarisation threshold), GLOSS+1 (self-similar), added one-line answer, FIG ch10_reloc (scripts/fig_audit_ch10_reloc.py)
94 FIXED, GLOSS+1 (triple decomposition)
95 CLARIFIED (20% deficit needs truncation at 1.3 r1/2, recomputed; literature values flagged from memory), GLOSS+1 (rectifies)
96 FIXED
97 FIXED/CLARIFIED, GLOSS+2 (pairing, receptivity); 0.18 and 7 delta_w checked (7.07 for tanh), box sizes flagged from memory
98 FIXED, GLOSS+1 (reduced gravity); numbers recomputed OK (0.34 m, 0.43 m); added Re_d note
99 FIXED/CLARIFIED, GLOSS+1 (momentum thickness); theta=5.9 mm, CD=1.18, linearised 1.35 recomputed OK; Jones correction flagged from memory
100 OK numbers recomputed (13.6, 132, 6e4, 460); CLARIFIED (flow-through time), GLOSS+1 (integral time scale)
101 OK (Monte Carlo reproduced 7.55% and 2.00%); CLARIFIED consequences (i),(iii)
102 CLARIFIED (uncorrelated vs independent)
103 OK
104 OK
105 OK
106 OK
107 OK
108 OK
109 OK
110 OK
111 FIXED (rounding)
112 GLOSS+1 (ergodic)
113 OK
114 OK
115 OK
116 OK
117 OK
118 FIXED (+ literature value flagged from memory)
119 OK
120 OK (a=46.9, -0.586, ratio 6.2 verified)
121 OK (h(S), far field -0.113 verified)
122 FIXED
123 GLOSS+1 (conservative form); derivation verified
124 FIXED
125 CLARIFIED (centreline intensity 0.075 flagged from memory)
126 OK (derivation re-done symbolically by hand)
127 OK (maximum 0.6663 at 0.695, verified)
128 FIXED (common-mistake paragraph); derivation of Steps 1-4 re-verified
129 FIXED
130 OK (integrations by parts verified)
131 OK (0.41 deg, 0.27 deg verified)
132 CLARIFIED (removed confusing parenthetical, added check)
133 CLARIFIED (typical peak stress flagged from memory)
134 OK
135 OK
136 OK
137 CLARIFIED (wording)
138 OK (matrix algebra verified)
