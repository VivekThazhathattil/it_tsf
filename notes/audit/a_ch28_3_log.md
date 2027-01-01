# Audit log a_ch28_3: ch28, qa blocks 85-124 (IQ28#5 ... AQ2D#8)
All numbers recomputed (numpy/scipy/mpmath). Substantive errors first.

## Errors found
- ch28:cp-p706 (Q104): stated relative error of the weak-shock formula at M1=1.05 was 15%; recomputed 19% (7% at 1.02 and 40% at 1.1 confirmed). FIXED. Also removed a confusing, wrong remark about a "factor depending on M1".
- ch28:cp-q1446 (Q114): Bernoulli estimate 123.5 kPa; recomputed 123.2 kPa. FIXED.
- ch28:jq-6: surface tension was written with gamma (clash with ratio of specific heats); now sigma. Raindrop speed cap flagged "quoted from memory". CLARIFIED.

## Per question (order in file)
85 iq-5: OK (Mcr values recomputed); GLOSS+1 (drag divergence)
86 iq-6: OK
87 iq-7: OK (G', G'' check recomputed); GLOSS+1 (storage/loss moduli)
88 iq-8: OK
89 jq-1: roots/threshold recomputed OK; CLARIFIED (sigma, k defined); GLOSS+1 (convective Mach number); FIG ch28_audit_kh_growth (ch28:fig-audit-kh)
90 jq-2: OK (Me=3.21, 9.06, 2838 m/s, 289 s, c*=1773 recomputed); GLOSS+1 (specific impulse)
91 jq-3: OK; GLOSS+1 (energy flux / Green's law)
92 jq-4: OK; GLOSS+1 (inertial circle)
93 jq-5: OK; GLOSS+1 (N-wave)
94 jq-6: FIXED (symbol gamma -> sigma, "from memory" flag); numbers recomputed OK
95 jq-7: OK (Rayleigh integral, speeds recomputed)
96 cp-p86: OK
97 cp-p588: OK
98 cp-p593: OK
99 cp-p639: OK (0.708 m^2 recomputed by hand)
100 cp-p643: OK (signs re-derived); GLOSS+1 (barotropic)
101 cp-p705: OK
102 cp-p706: FIXED (see above); series coefficients re-derived OK
103 cp-p707: OK
104 cp-p708: OK (33.0 kPa, 35.7 J/kgK recomputed)
105 cp-p709: OK
106 cp-p710: OK (theta_max values, M=4.45 recomputed); CLARIFIED (beta defined); FIG ch28_audit_wedge_thetamax (ch28:fig-audit-wedge)
107 cp-p711: OK (beta=53.4, M2=1.21, weak-shock numbers recomputed)
108 cp-p712: OK
109 cp-p714: OK
110 cp-p715: OK
111 cp-p716: OK
112 cp-q1446: FIXED (123.5 -> 123.2 kPa)
113 cp-q1578: OK (entropy values recomputed); GLOSS+1 (baroclinic term)
114 cp-q1632: OK; GLOSS+1 (Taylor--Proudman)
115 cp-q1732: OK; GLOSS+1 (traditional approximation)
116 cp-q1733: OK (force table checked symbolically/numerically)
117 cp-q1736: OK
118 cp-q1737: OK (empirical u*/sqrt(fN) scaling is from memory, left as already labelled empirical)
119 cp-q1738: OK
120 cp-q1739: OK (turning angles 8.5/10.7/14.4 deg recomputed with mpmath)
121 cp-q1740: OK
122 cp-q1741: OK
123 cp-q2042: OK; GLOSS+1 (global mode)
124 ai2d-1: OK

Scripts: scripts/fig_audit_ch28_kh_wedge.py -> figures/ch28_audit_kh_growth.pdf, figures/ch28_audit_wedge_thetamax.pdf
Note: numbering of question blocks above is by file order of the range 85-124 (rows 85-124 map to the listed labels).
