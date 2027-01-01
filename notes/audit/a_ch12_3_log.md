# Audit log a_ch12_3: ch12_rans_closures.tex, questions 77-112 (order of \begin{qa}; the last range of the chapter)

## Substantive errors found (fixed)
- Q84 (IQ12#3, negative k): implicit-sink demonstration quoted k = 0.455, 0.317, 0.247 for dt = 1.2; recomputation of the stated scheme gives 0.455, 0.253, 0.161. Corrected. (Explicit Euler values 0.52/0.44/-0.20,1.37,-20.6,635 re-checked: correct.)
- Q86 (JQ12#2): "Ri_f = 0.28 (at the limit)" contradicted the model limit Ri_f,c = 0.25 (it is just above, so the model already laminarises); "Ri = 1 ... no turbulence" was inconsistent with the 0.25 criterion. Rewritten, plus threshold S > 0.0211 1/s added (recomputed). Miles--Howard statement made precise (necessary condition Ri < 1/4 somewhere for linear instability) and flagged as related, not identical.
- Q82 (IQ12#1): the de Vahl Davis--Mallinson expression carries a factor rho (dynamic coefficient) but was compared directly with nu_t; units note and the kinematic convention added (numbers 0.089, 0.185, 0.28, 0.354 re-evaluated: correct).
- Q85 (JQ12#1): Kato--Launder caveat said "not frame-invariant in a rotating frame" (loose/misleading); replaced by the correct statement (Omega is mean vorticity, so the model still does not feel frame rotation; also switches production off in pure rotation). Numbers (aT = 2.41, growth 0.45a, k(10) = 23.6 and 0.08) re-integrated: correct.
- Q90 (JQ12#6): realizability item (iii) "non-negative determinant: all eigenvalues >= 0" was not equivalent; reworded (all eigenvalues >= 0, equivalently all principal minors).
- Q87 (JQ12#3): Bradshaw beta "5--10" softened to "of order 5, values 4--10 in the literature, from memory".
- Q92 (JQ12#8): "wrong inflow thickness shifts X_r by about the same percentage" was an unverified claim; softened to a rule of thumb.
- Q110 (Q1751): omega = eps/k is only proportional (omega = eps/(beta* k)); fixed. "about three times the work" of RSM flagged as rough, from memory.
- Q77 etc: no errors in the derivations.

## Verified (recomputed or re-derived, no change needed)
Q77 pressure Poisson algebra and channel P+rho<v^2>=P_w (6.4 Pa); Q78 toy model numbers 0.464/0.863/0.064 and 0.598/0.629/0.568 by matrix exponential; Q79 production example (-2.0, +1.2, -0.4, 1.25 s); Q80 wall balance (eps+ ~ 0.32); Q81 eps_ij numbers; Q83 shedding numbers; Q84 explicit-Euler sequences; Q85 fixed point; Q86 Ri numbers; Q88 relaxation multipliers 0.20/0.96/1.04/1.8; Q89 eigenvalues, weights, 22.5 deg; Q90 limits 3.7, 7.4, 3.33; Q91 Re = 2e5 (cylinder and golf ball); Q93 (P59) all five cases; Q94 (P60) a/k, b, rho12=-0.487, theta_R = 68.4, eigenvalues 1.207/0.52/0.273; Q95 (P63) maximum-principle algebra; Q96 (P71) critical ratios 0.77/0.80/0.75 and angles 28.5/31.7; Q97-Q107 algebra (P77, P82, P85, P90, P91, P104, P169-P172, P174 numbers -2.67/+1.33); Q108 (P175) Rotta 0.27, IP 0.48; Q109 (P176); Q111-112 log-normal ratios 5.6 and 178.
Facts quoted from memory (flagged in text): Driver--Seegmiller (Re_H, X_r/H), drag-crisis values, C_eps constants, observed Ri_f ~ 0.2, Bradshaw beta, Durbin-type limiter form.

## Per question
77 GLOSS+2 (Lagrange multiplier, elliptic/Poisson)
78 GLOSS+2 (Markovian, Mori--Zwanzig)
79 CLARIFIED (physical reading of negative production)
80 OK
81 GLOSS+1 (pseudo-dissipation)
82 FIXED (units of Gamma_false), GLOSS+1 (truncation error)
83 GLOSS+1 (triple decomposition)
84 FIXED (implicit sequence), GLOSS+1 (M-matrix)
85 FIXED (caveat), GLOSS+1 (irrotational plane strain)
86 FIXED (numbers wording, Miles--Howard)
87 CLARIFIED (beta from memory), GLOSS+1 (Coriolis does no work)
88 GLOSS+1 (SIMPLE)
89 FIG ch12_audit_baryshear (script scripts/fig_audit_ch12_baryshear.py), CLARIFIED (wall paragraph), GLOSS+1 (realizability)
90 FIXED (realizability criterion iii)
91 GLOSS+1 (drag crisis)
92 CLARIFIED (inflow claim softened), GLOSS+1 (Richardson extrapolation/GCI)
93 OK
94 CLARIFIED (major axis wording)
95 GLOSS+1 (maximum principle)
96 OK
97 CLARIFIED (equality condition)
98 OK
99 CLARIFIED (wording)
100 blank line inserted (paragraph spacing)
101 OK
102 blank line inserted
103-107 OK
108 CLARIFIED (axes statement flagged as modelling picture)
109 OK
110 FIXED (omega), GLOSS+1 (wall functions)
111 OK
112 GLOSS+1 (log-normal model)
