# Audit log a_ch29_5 (ch29, qa blocks 165-205)
No python/numpy was available in this environment; all numbers were rechecked by hand arithmetic (no scripts written, no figures added).

## Substantive errors (fixed)
- #187 (Q1840): dissipation fraction below kappa_0 was given as 1.5C(kappa_0 eta)^{4/3}=0.17%; integrating 2 nu k^2 E gives (2/5)C(kappa_0 eta)^{4/3}=0.05%. Fixed.
- #205 (user Q12): "<R> > 0" is wrong in homogeneous flow (<tr A^3>=0, so <R>=0); only the strain part -1/3<trS^3> is positive (Betchov). Fixed.
- #172 (Q1310): "Gaussian moments grow polynomially in n" is wrong (factorial growth, (2n-1)!!). Fixed.

## Per question (order of \begin{qa}; P=notebook P, Q=notebook Q)
165 P120 OK, GLOSS+1 (isotropic tensor); coefficient relations rechecked
166 P126 GLOSS+1 (triad)
167 P136 OK
168 P137 OK
169 P138 OK
170 P140 OK
171 P141 OK (Gamma values, 1.262, 6.783 rechecked)
172 P142 OK (beta_0=2.094, Pao normalisation rechecked)
173 Q1295 GLOSS+1 (closure problem)
174 Q1296 GLOSS+1 (dispersion relation)
175 Q1309 OK (tail numbers rechecked)
176 Q1310 FIXED (polynomial -> factorial growth)
177 Q1312 GLOSS+1 (box counting)
178 Q1550 CLARIFIED (stationarity condition and S_ij defined)
179 Q1630 OK
180 Q1762 OK
181 Q1764 OK (numbers rechecked)
182 Q1768 GLOSS+1 (Wiener--Khinchin)
183 Q1769 OK
184 Q1770 OK
185 Q1773 CLARIFIED (closing sentence)
186 Q1775 GLOSS+1 (bottleneck bump); She--Leveque numbers rechecked
187 Q1787 CLARIFIED (rotation tensor renamed r_ij to avoid clash with enstrophy Omega)
188 Q1792 CLARIFIED (unverified claim on dissipation tails flagged "from memory"); table rechecked
189 Q1793 GLOSS+1 (extended self-similarity)
190 Q1836 OK (log-normal percentages rechecked)
191 Q1840 FIXED (see above)
192 Q1846 OK
193 Q1850 OK
194 Q1860 OK
195 Q1861 GLOSS+1 (Karman--Howarth)
196 Q1882 GLOSS+1 (multifractal picture)
197 AQ2D#9 OK
198 AQ2D#10 GLOSS+1 (Holder exponent); numerical box-count check is the author's, not rerun
199 AQ2D#11 OK
200 AQ2D#12 OK
201 user Q2 OK
202 user Q7 OK
203 user Q9 GLOSS+1 (restricted Euler)
204 user Q11 OK
205 user Q12 FIXED (<R>), GLOSS+1 (Betchov relations)

Totals: errors fixed 3, clarified/rewritten 4, glosses 14, figures 0.
Doubtful: the claims "from memory" already flagged in the text (AQ2D#10 level-set dimensions, uqc-12 eigenvalue ratios 3:1:-4) and the 2D-decay numbers (7%/86%, kurtosis 3 to 12) in Q1630 come from the author's earlier runs and were not rerun.
