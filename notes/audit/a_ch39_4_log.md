# a_ch39_4 audit log (ch39, qa blocks 142-186; notebook Q152 - user Q5)
Substantive errors fixed (first):
- #162 (Q172): Lagrange identity had the wrong overall sign; now <Lu,v>-<u,Lv> = -[p(vu'-uv')]_a^b (pointwise form too). FIXED.
- #167 (Q177): same sign error in the quoted Lagrange identity. FIXED.
- #160 (Q170): numerical check quoted 0.25801 for a=1,T=3,s=1.7; correct value (sum and formula) is 0.48372. FIXED.
- #164 (Q174): example claimed lambda_n=n^2 on (0,pi) but quoted pi^2-type numbers (interval (0,1)); text now states the (0,1) case. FIXED.
Per question (OK unless noted):
142-147 (Q152-157) OK (recurrences, Laguerre L3, log condition, Prufer-free; numbers rechecked)
148 (Q158) OK; 149 (Q159) CLARIFIED (transfer function renamed G(s) to avoid clash with Heaviside H)
150-155 (Q160-165) OK; 156-159 (Q166-169) OK (partial fractions, cosh solution verified)
160 (Q170) FIXED (number)
161 (Q171) OK
162 (Q172) FIXED sign, GLOSS+1 (boundary form)
163 (Q173) CLARIFIED (Robin conditions leave a real boundary term)
164 (Q174) FIXED example, CLARIFIED Robin, GLOSS+1 (Rellich compactness)
165 (Q175), 166 (Q176) OK
167 (Q177) FIXED sign
168 (Q178) CLARIFIED (coefficients quoted are for unnormalised sin; values verified 0.2580, 0, 0.00956)
169-170 (Q179, Q181) OK; Q181 GLOSS+1 (Prufer angle)
171-172 (Q182, Q183) OK (Green's function example, Rayleigh 10 vs pi^2 verified)
173-185 (Q184-196) OK (settling times, overshoot, Q values, half-power widths, energy-loss fractions all recomputed)
186 (user Q5) OK
Figures: none.
