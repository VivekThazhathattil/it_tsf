# a_ch13_4 log (chapters/ch13_kolmogorov_dns.tex, questions 133-176 by order of \begin{qa})
Recomputed this audit: finite-difference modified-wavenumber table incl. Lele compact scheme (141), flatness Monte Carlo (142), Pope model spectrum quantities (158, 170, 172, 174), K62/She-Leveque exponents (140), RK4 limits (144), Kolmogorov/Ozmidov/Zeman/Corrsin numbers and scale-ratio tables (160-166, 173-176). All checked items agree except those listed first. Not recomputed (quoted from earlier runs, stated as such in the text): synthetic-signal numbers in 133, 134, 135, 137, 143, 167.

## Substantive errors / corrections first
- 176 (AQ2D#1): FIXED false sentence "wake keeps growing in width faster than its smallest scale"; eta~x^{7/12} grows faster than delta~x^{1/3}, so delta/eta shrinks.
- 143 (JQ13#5): FIXED "acoustic-like transient" for unprojected initial fields (no sound in an incompressible code); now describes abrupt removal of the compressive part.
- 135 (IQ13#1): FIXED garbled sentence ("ratio p'~rho u'^2") and garbled "Consequence" paragraph on wall-pressure spectra; Obukhov/Batchelor attribution flagged as from memory.
- 157 (P135): FIXED stale caveat (said the exercise "shows 4pi/3", it shows 2pi/3); now states the normalisation dependence.
- 158 (P143): table values replaced by recomputed Pope-model values (0.274, 0.132, 0.0592; before 0.275, 0.133, 0.0595), constants stated.
- 142 (JQ13#4): intermittent-flatness sample mean / std now stated as seed dependent (my rerun: mean 9.3-9.7 at N=1e3; std 56/20/9% vs 51/22/9.6%); conclusion (~1e6 samples) unchanged.
- 170 (Q1862): DNS grid sizes for Re_lambda~1000 corrected to 1e11-1e12 and flagged from memory.

## Per question
133 C2-Tp047-4: FIXED typo ",," in question; GLOSS+1 (Ornstein-Uhlenbeck). 58, 3.5 ms, 9.5 ms, 21x rechecked.
134 C2-Tp049-2: OK (nilpotency, tr A^2 cross term, Q=(OO-SS)/2 rechecked); GLOSS+1 (nilpotent).
135 IQ13#1: FIXED (above). Exponents 4/3, -7/3 and units rechecked.
136 IQ13#2: OK (identity, 1200 1/s); GLOSS+1 (enstrophy).
137 IQ13#3: OK (Rice formula, 0.0231, 29% bias); GLOSS+1 (Taylor frozen-flow hypothesis).
138 IQ13#4: OK (360, 5.5e4, Re_lambda 610; Pope boundaries already flagged from memory).
139 JQ13#1: CLARIFIED ("only exact result" softened, 4/3 law mentioned); KH consistency, 6 nu S2', skewness -0.28 rechecked.
140 JQ13#2: OK (zeta values, flatness exponent -0.112, 2.2x); removed stray space before period.
141 JQ13#3: OK (table recomputed: 8.5/2.8/1.9/1.3 and 620/22/6.9/2.3); GLOSS+1 (dealiased).
142 JQ13#4: FIXED (above); GLOSS+1 (flatness).
143 JQ13#5: FIXED (above).
144 JQ13#6: OK (2.83, 2.785, 4.1e-3, 2.8e-2, CFL 1.35).
145 JQ13#7: OK (fixed point, -A, L/u'=1/(3A)).
146 P92: CLARIFIED (blank line, "i.e.\ " spacing); algebra, 15/2 beta, 0.09 rechecked.
147 P122: OK (blank line).
148 P123: OK.
149 P127: OK (blank lines).
150 P128: OK (blank line).
151 P129: OK.
152 P130: CLARIFIED (what the Cauchy-Schwarz bound is used for).
153 P131: CLARIFIED (replaced wrong "cosine and sine parts" by the correct description); blank line.
154 P132: OK.
155 P133: OK.
156 P134: OK.
157 P135: FIXED (above).
158 P143: FIXED (table, above). L11/L=0.430, closed form 9pi/20 C cL^(-5/6), 1.28 verified.
159 P154: OK (0.2^(-1/4)=1.50).
160 P156: OK (2.53, 0.0101, 4.50, 0.0018).
161 P699: OK (11.6 W, 3.0e-5 m).
162 Q1817: OK.
163 Q1821: OK (Ozmidov 0.56 m, Re_b 1000, Zeman 160 m); GLOSS+1 (Ozmidov scale).
164 Q1831: OK (table recomputed).
165 Q1833: OK (lambda 0.39 m, Re_lambda 3900, 1.45).
166 Q1834: OK (4^-0.125=0.84, cost 1e6).
167 Q1844: OK (formulas checked; synthetic-record numbers from an earlier run, not redone).
168 Q1852: OK (2.25(k eta)^{4/3}: 10%, 0.02%; 2.6e3).
169 Q1858: OK.
170 Q1862: FIXED (grid sizes, above); Pope-model 0.89 / 0.023 / 0.2% checked.
171 Q1864: OK.
172 Q1869: OK (model: 0.994, peak 0.26, 10/43/97% recomputed).
173 Q1870: CLARIFIED (nu of air stated); L_S/eta values rechecked.
174 Q1880: OK.
175 Q1881: OK.
176 AQ2D#1: FIXED (above); jet numbers (2.9e4, 4.5e-4, 0.008/0.024/0.047 mm) rechecked.
Totals: 7 substantive fixes (plus typo), 5 clarifications, 7 glosses (133, 134, 136, 137, 141, 142, 163), 0 figures. Blank lines inserted in 146, 147, 149, 150, 153, 155.
