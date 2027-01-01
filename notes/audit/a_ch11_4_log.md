# a_ch11_4 log (ch11 questions 118-153)
Numerics recomputed with numpy/scipy: scripts not saved except the figure script scripts/fig_audit_ch11_a4.py.

## Substantive errors / corrections (first)
- 118 (P163): f=0.0170 at R/s=1000 verified (0.0196 was wrong); kept; removed the audit-note wording from the text.
- 129 (Q1957): the quoted values g*kappa*y+ = 1.38, 1.009, 0.9988 belong to the van Driest-damped length, not to the undamped relation printed just before them. Undamped values are 0.960, 0.988, 0.9988. Text rewritten to give both. B=-1.23 (undamped) and 5.28 (A+=26) verified.
- 126 (Q1779): outer-layer skewness claims (rises, magnitude 0.3-0.5) not verifiable; softened and flagged from memory; the odd "negative sign claimed" remark removed.
- 152 (Q2016): "within +-2%" below 1e5 was wrong (2.4% at Re=1e4); now "about 2.5%".
- 151 (Q2015): fully-rough formula was tabulated at k_s+=10, 30 (outside its validity); now restricted to >=70 with a warning that it overestimates below.
- 146 (Q1996): sentence on rough surfaces and heat transfer was backwards; corrected. Air properties added (needed for the numbers).
- 141 (Q1987): attribution of outer scales corrected/softened (Zagarola-Smits U_inf delta*/delta; George-Castillo U_inf), flagged from memory.
- 149 (Q2007): theta/L values re-integrated (5.58, 6.02, 7.21 e-3; text had 5.59, 6.04, 7.23); stated that the same friction law is used in all three.

## Per question
118 P163 OK (verified) + GLOSS+1 (rough-wall log law), capital typo fixed, blank lines.
119 P165 CLARIFIED, GLOSS+1 (no-slip/Taylor expansion), blank line.
120 P166 OK (derivation checked), GLOSS+1 (overlap layer), blank line.
121 P167 OK (49/60 etc verified).
122 P168 OK (7/72, H=1.286, Blasius 2.59 verified).
123 P700 OK numbers; added consistency check (Re_tau=2000, U=0.40 m/s, Re_D=8e4); GLOSS+1 (viscous sublayer).
124 P701 OK (B=4.92; kappa=0.416 for B=5 verified).
125 Q1760 CLARIFIED (T_y, steady-state conditions, wall units), GLOSS+1 (total-shear balance), P+ peak 0.245 at y+=10.4 verified.
126 Q1779 FIXED (softened outer values), CLARIFIED (isotropic skewness statement).
127 Q1783 CLARIFIED, GLOSS+1 (flatness), mixture flatness 19.3 verified, near-wall F flagged from memory.
128 Q1785 CLARIFIED (odd single-point moments, radial vs wall-normal sign).
129 Q1957 FIXED (see above), GLOSS+1 (mixing-length hypothesis).
130 Q1958 OK (numbers verified: 2.44, 5.6/decade, B=4.45/5.28/6.07, 21.8/23.2).
131 Q1959 OK numbers verified; CLARIFIED (Pi, units), GLOSS+1 (van Driest transformation).
132 Q1966 OK (buffer 90/42/11 % and P+=0.24 at y+~10, example numbers verified).
133 Q1973 CLARIFIED (removed "source note"), GLOSS+1 (mesolayer); table verified.
134 Q1975 CLARIFIED (removed "source's values"); numbers verified.
135 Q1979 CLARIFIED (meaning sentence was loose: missing momentum "flux"), integral 3.78, 0.146 verified.
136 Q1980 CLARIFIED (overlap argument made explicit).
137 Q1982 OK numbers verified; FIG ch11_audit_coles_wake.
138 Q1984 CLARIFIED (removed source remarks, pipe integral comparison), flagged from memory.
139 Q1985 OK numbers verified; removed "source note" remark.
140 Q1986 OK (0.75 sensitivity verified).
141 Q1987 FIXED (attribution), softened collapse claim.
142 Q1988 OK (0.387 m/s, 0.18 Pa, 39 um verified).
143 Q1992 CLARIFIED (table header), GLOSS+1 (Blasius friction law); table verified.
144 Q1993 OK (Spalding errors 0.02/0.5/2.7/17 % verified).
145 Q1995 OK.
146 Q1996 FIXED + CLARIFIED, GLOSS+1 (Reynolds analogy); numbers verified (78 W, 31 W/m2K).
147 Q1997 CLARIFIED, GLOSS+1 (Spalding's law); 24%/42%/9% verified.
148 Q2000 OK (H and theta/delta, Cf for log-wake verified); CLARIFIED (cross-reference).
149 Q2007 FIXED numbers (small), CLARIFIED.
150 Q2013 OK (4.8e-3, 0.48 mm, k_s+=294 verified).
151 Q2015 FIXED (validity range), CLARIFIED (displacement height, skin friction); apparent kappa 0.400/0.394 verified.
152 Q2016 FIXED (2.5%), FIG ch11_audit_blasius_prandtl; constants 0.0233, 6.55, 8.6, friction values verified.
153 Q2017 OK (Colebrook values 0.0338/0.0251/0.0236/0.0234, k_s=0.22 mm verified).

## Figures
figures/ch11_audit_coles_wake.pdf (label ch11:fig-audit-coles, in Q1982), figures/ch11_audit_blasius_prandtl.pdf (ch11:fig-audit-blasius, in Q2016); script scripts/fig_audit_ch11_a4.py.
