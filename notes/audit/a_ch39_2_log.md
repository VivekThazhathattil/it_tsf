# a_ch39_2 audit log (ch39, qa blocks 48-94 = notebook Q48-Q99)
All numerics rechecked (sympy): Q86b y_p, Q87 y_p, Q88, Q96 and the other worked solutions are correct.
## Substantive errors
- Q79: claim "origin is the only equilibrium" false when c=0 (line of equilibria) -> FIXED (restricted to c != 0).
- Q70: beta = sqrt(4ac-b^2)/(2a) has wrong sign for a<0 -> FIXED (2|a|).
- Q63: "decided by the higher-order term" too strong (flat f) -> FIXED.
- Q67: fluid analogy (convection onset = fold) doubtful -> FIXED (fold = hysteresis; Rayleigh-Benard onset is pitchfork).
## Per question (order, notebook number)
48 (Q48) GLOSS+1 (Buckingham Pi), CLARIFIED (spiral sentence)
49 (Q49) OK
50 (Q50) GLOSS+1 (Lipschitz in y)
51 (Q51) GLOSS+1 (contraction)
52 (Q53) OK
53 (Q54) OK
54 (Q55) GLOSS+1 (compact subset)
55 (Q56) FIG ch39_audit_picard_exp
56 (Q57) OK
57 (Q58) OK
58 (Q60) OK
59 (Q61) OK
60 (Q62) OK
61 (Q63) FIXED (neutral sentence)
62 (Q64) OK
63 (Q67) FIXED (fluid analogy), FIG ch39_audit_saddle_node
64 (Q68) OK
65 (Q69) GLOSS+1 (Floquet theory)
66 (Q70) FIXED (beta with |a|)
67 (Q71) CLARIFIED (removed "previous question"), GLOSS+1 (Gronwall)
68 (Q72) OK
69 (Q73) OK
70 (Q74) GLOSS+1 (defective matrix)
71 (Q75) OK
72 (Q76) CLARIFIED (R, phi defined)
73 (Q77) OK
74 (Q78) CLARIFIED (-b/(2a))
75 (Q79) FIXED (c=0), FIG ch39_audit_trace_det
76 (Q80) OK
77 (Q81) GLOSS+1 (affine space)
78 (Q82) OK
79 (Q83) CLARIFIED (meaning of n)
80 (Q84) CLARIFIED (resonant remedy argument made precise)
81 (Q85) OK
82 (Q86) OK
83 (Q87) CLARIFIED (separate treatment is legal but redundant)
84 (Q88) OK
85 (Q89) OK
86 (Q91) GLOSS+1 (Frobenius series)
87 (Q92) OK
88 (Q93) OK
89 (Q94) CLARIFIED (f/a normalisation)
90 (Q95) CLARIFIED (W never vanishes argument)
91 (Q96) OK
92 (Q97) OK
93 (Q98) OK
94 (Q99) OK
Script: scripts/fig_audit_ch39_ode2.py (3 figures in figures/).
