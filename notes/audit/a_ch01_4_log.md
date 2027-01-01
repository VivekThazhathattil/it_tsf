# a_ch01_4 audit log (ch01, questions 130-172; P225 ... Q753)
## Substantive errors / corrections first
- 130+? P345 (q154): example p=(0.3,0.3,0.2,0.2) violated hypothesis p1>p2; replaced by (0.3,0.25,0.25,0.2) (checked by hand: p1 gets length 2).
- P359 (q164): strictness argument was wrong as stated (the colliding parsings c vs ab have different numbers of symbols; H(C(X^n)) needs the same n). Fixed: use P341 (some C^k non-injective, then all n>=k), example (c,a,b),(a,b,c) -> 0101 at n=3.
- P323 (q143): "optimal prefix code always has Kraft sum 1" is false for D>2; restricted to binary, noted D-ary counterexample.
- Q617 (q170): alpha->infinity limit mis-attributed (Hayashi form tends to -log max_{x,y}p(y|x), Arimoto's to -log P_guess); corrected.
- Q686 (q171): equality condition of the DPI was garbled; now X->Xhat->C Markov, loss = I(X;C|Xhat).
- P344 (q153): "limiting value as m->inf" clarified: rho oscillates, per-octave maximum tends to 0.0861 (FIG).
- P283 (q140): cited textbook equation numbers (3.34)-(3.38) that do not exist in the text; replaced by explicit chain. Also added the A_eps subset B argument (eps<delta).
## Per question (order index = 130+k)
130 P225 OK
131 P229 CLARIFIED (coin-12 sentence, hypotheses defined); numbers 12, 25, 27=3^3 re-checked
132 P239 GLOSS+1 (function never increases entropy); CLARIFIED closing remark; E K formula and numbers re-checked numerically
133 P274 GLOSS+1 (likelihood ratio); CLARIFIED (dot-equal sign, h_b); numbers OK
134 P276 OK
135 P277 FIXED statement of result (t=H case); FIG p277thresh; table numbers recomputed exactly and OK
136 P278 OK
137 P280 OK (6^{1/4}=1.565 verified)
138 P281 OK (1.4855, 0.3966 verified)
139 P282 CLARIFIED (E V_n^{1/n} sentence)
140 P283 FIXED (see above)
141 P321 GLOSS+1 (McMillan); OK
142 P322 OK (root 2.9196 verified)
143 P323 FIXED (binary-only Kraft sum 1)
144 P329 CLARIFIED (block coding remark)
145 P330 OK (derivation re-derived, example OK)
146 P331 CLARIFIED (reversal of parsing written out)
147 P332 OK (Huffman ties, entropy 1.855)
148 P333 OK (2^37.5=1.94e11)
149 P338 FIXED (delay is one bit, not one symbol)
150 P341 GLOSS+1 (commuting words), CLARIFIED (standard fact)
151 P342 OK
152 P343 CLARIFIED (b): defined decoding delay, removed muddled claim, flagged as observation not proof (left for user: no general proof given)
153 P344 FIXED/CLARIFIED + FIG p344redund; all numbers re-checked
154 P345 FIXED example
155 P350 OK (all numbers hand-checked)
156 P339 OK
157 P340 GLOSS+1 (Lagrange multiplier); numbers re-checked
158 P347 GLOSS+1 (dangling suffix); table re-run by hand OK
159 P351 OK (bounds 0.648, 2.89, gap 0.298 verified)
160 P352 OK (55/23, 54/23; entropy 2.284 verified)
161 P353 OK
162 P355 GLOSS+1 (binary expansion)
163 P357 OK
164 P359 FIXED (see above)
165 P365 OK (error probabilities 0.210, 0.117 verified)
166 Q560 CLARIFIED (Jensen step with support size)
167 Q593 OK
168 Q603 GLOSS+1 (log corrections)
169 Q611 OK
170 Q617 FIXED (see above); numerics 0.314, 0.168 verified
171 Q686 FIXED + GLOSS+1 (data-processing inequality)
172 Q753 GLOSS+1 (type classes); rest OK
## Totals
Errors fixed: 7 (P283 refs, P323, P338, P345, P359, Q617, Q686); glosses: 12; figures: 2 (scripts/fig_audit_ch01_redund.py, scripts/fig_audit_ch01_thresh.py).
