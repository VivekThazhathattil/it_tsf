# Audit log a_ch23_5: ch23, qa blocks 173-214

## Substantive errors found (fixed)
- 189 (IQ23#6): Peclet number for U=1 mm/s, L=1 mm, D=4.29e-13 m^2/s is 2.3e6, not 2.3e9. Fixed. Also the Schmidt-number sentence ("concentration field 2e6 times more finely structured") was wrong: the Batchelor scale is sqrt(Sc)=1500 times below the Kolmogorov scale. Reworded.
- 207 (JQ23#9): 600 time units / 1.10 = 545 Lyapunov times, not 660. Fixed.
- 178 (WK#18): competition term quoted as -g|A|^2 B, but the model equations have -g A B^2 (in the A equation) and -g B A^2 (in B). Fixed.
- 174 (P69): re-ran the Taylor-series test (97 modes, nu=0.05). t=0.3 (1e-14 or better at 40 terms) and t=1.2 (error ~9e8 at 40 terms) agree; the t=0.6 claim "best error 1.5e-4 at about 40 terms, then grows" does not reproduce (6e-4 at 40 terms, falls slowly to ~1e-5 at 100 terms); coefficient-test numbers replaced by recomputed ones (0.99, 0.83, 0.77, 0.72, 0.68, 0.64). Conclusion (radius ~0.5-0.6) unchanged.
- Lorenz exponents: no stale (0.93, -14.58) in this range; all use 0.906 / -14.57. 180 (WK#34) quoted a twin-trajectory estimate 0.903; kept (labelled estimate) and added note that the accurate value is 0.906.

## Per question (order of \begin{qa}; tag in brackets)
173 [P68] OK (recomputed J, det, exact change); GLOSS+1
174 [P69] FIXED (see above)
175 [WK7] OK (re-simulated TE: 0.054, 0.075, 0.113, 0.070, 0.039; reverse 0)
176 [WK10] OK (checked MI chain values, bias); GLOSS+1
177 [WK11] CLARIFIED (water level nu not viscosity; (.)_+); capacities 6.92, 7.86, 5.46 and band 1.90 recomputed, OK
178 [WK18] FIXED (competition term)
179 [WK28] OK (capacity list 2.72...3.06 recomputed)
180 [WK34] CLARIFIED (0.903 vs accurate 0.906)
181 [WK35] OK
182 [CY9] OK
183 [CY11] OK
184 [IQ1] OK (V-dot identities, R^2=1540.27 checked); GLOSS+1
185 [IQ2] OK; GLOSS+1
186 [IQ3] OK (sine-map delta_n and R1 recomputed)
187 [IQ4] OK
188 [IQ5] OK; GLOSS+1
189 [IQ6] FIXED (Pe, Sc wording)
190 [IQ7] OK
191 [IQ8] OK (not rerun)
192 [IQ9] OK
193 [IQ10] OK (grid periods 10, 30, 150, 25, 96, 192, 750 recomputed)
194 [IQ11] OK (Delta formula checked symbolically by hand)
195 [IQ12] OK
196 [IQ13] OK (vdP mu_2 = 8.597e-4, T=6.6633 recomputed)
197 [IQ14] OK; GLOSS+1
198 [IQ15] OK (lambda=0.496, 21.7% and 3.5% negative recomputed)
199 [JQ1] OK
200 [JQ2] OK (likelihood 2.084e-3, filter, Viterbi 1.085e-3 recomputed)
201 [JQ3] OK (table 724/115/40.2 and ratios recomputed); GLOSS+1
202 [JQ4] OK (lap counts recomputed, incl. 108,176,286)
203 [JQ5] OK (table recomputed, matches)
204 [JQ6] OK
205 [JQ7] OK
206 [JQ8] OK (thresholds 0.795, 0.753, 1.739 checked); GLOSS+1
207 [JQ9] FIXED (545 Lyapunov times)
208 [JQ10] OK (9.28, 0.0108 checked)
209 [JQ11] CLARIFIED ("arrivals only to next level" reworded; Fano factor 2 checked analytically)
210 [P502] OK
211 [Q1184] OK
212 [uQ3] CLARIFIED (orbit-dependent prefactor in 10^-10 separation)
213 [uQ4] OK
214 [uQ6] FIXED minor (50-step FTLE range 0.14 to 0.64, recomputed)

## Totals
Substantive errors fixed: 4 (189, 207, 178, 174) plus 2 minor number corrections (214, 180 note). Clarified: 4. Glosses added: 8 (173, 176, 184, 185, 188, 197, 201, 206). Figures: 0. Scripts used: scratchpad only (no files added to scripts/ or figures/).
Not re-verified (quoted as computed by earlier author): WK#18 table, WK#35 numbers, CY#9 sims, IQ#8, IQ#5 simulation, JQ#7 table, JQ#9 hyperparameter variants, JQ#10 waiting times and noise.
