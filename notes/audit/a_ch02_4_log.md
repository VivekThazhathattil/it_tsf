# a_ch02_4 audit log (ch02, questions 151-200 by order of \begin{qa})

All numbers recomputed with numpy/scipy (HMM block entropies, Q885 table, Q888, NML constants, multinomial, P320 f(n), P360 enumeration, binomial values): all agree. P495 table rows 0.25/0.5/1.0 re-optimised numerically (1.144/0.943/0.500 vs quoted 1.143/0.943/0.497, consistent within optimiser tolerance); row 1.3 not re-verified.

## Substantive errors fixed
- 186 (Q887 (d)): claimed the difference between the entropy rate of the record and of its time reversal measures irreversibility. Wrong: the two entropy rates are always equal (block entropy is invariant under reversal). Replaced by the relative entropy rate between forward and reversed path laws.
- 168 (Q852): "entropy production rate of a dynamical system" is the thermodynamic notion; the correct analogue is the Kolmogorov--Sinai entropy. Fixed.
- 153 (P360 (c)): sentence "after a 0 the next bit is always determined" was false; replaced by the actual conditional probabilities (2/3, 1/3 after a leading 0; 3/4, 1/4 after a complete word).
- 162 (Q673): "H(X_n)-H(X_{n-1})" should be the increment H(X_1^n)-H(X_1^{n-1}); fixed.

## Per question
151 P320: GLOSS+1 (second difference); CLARIFIED saturation statement (needs irreducible aperiodic chain). Derivation and numbers verified.
152 P328: GLOSS+1 (dyadic). OK.
153 P360: FIXED (see above). OK otherwise (enumeration 1.000/0.750/0.856).
154 P411: GLOSS+1 (ergodic). OK, all formulas verified.
155 P487: GLOSS+1 (autoregression). OK.
156 P493: OK.
157 P495: OK (numerical table partially re-verified).
158 P497: OK.
159 P501: OK.
160 P505: OK (determinant and derivative checked).
161 Q615: GLOSS+1 (Cesaro mean). OK.
162 Q673: FIXED (increment notation).
163 Q700: OK.
164 Q762: CLARIFIED (epsilon < 0.317 instead of 0.31).
165 Q786: FIG ch02_type_class (fig-audit-type-class). Numbers verified.
166 Q801: OK.
167 Q851: OK.
168 Q852: FIXED (Kolmogorov--Sinai).
169 Q854: OK.
170 Q856: GLOSS+1 (Fekete's lemma). OK.
171 Q864: OK.
172 Q866: OK.
173 Q867: OK.
174 Q869: OK.
175 Q871: OK.
176 Q872: OK.
177 Q874: OK.
178 Q875: OK.
179 Q877: CLARIFIED (rows of visited states only, pi_i>0).
180 Q878: GLOSS+1 (perplexity). OK.
181 Q879: OK (numbers verified).
182 Q883: GLOSS+1 (forward vector). OK.
183 Q884: OK.
184 Q885: FIG ch02_hmm_noise (fig-audit-hmm-noise). Table verified.
185 Q886: CLARIFIED (removed a meta remark about "the source answer").
186 Q887: FIXED (see above).
187 Q888: OK (numbers verified).
188 Q902: OK.
189 Q908: OK.
190 Q906: OK.
191 Q907: OK.
192 Q1002: OK.
193 Q1003: OK (exact 141.770 verified).
194 Q1005: GLOSS+1 (NML). OK (4.686, 8.734 verified).
195 Q1008: CLARIFIED (which transition probabilities; what R(P,D) is).
196 PS4.4: OK.
197 uqb-5: OK.
198 uqb-7: OK.
199 uqb-9: GLOSS+1 (derandomisation).
200 uqb-10: OK.

Scripts: scripts/fig_audit_ch02_hmm_noise.py, scripts/fig_audit_ch02_type_class.py; figures/ch02_hmm_noise.pdf, figures/ch02_type_class.pdf.
