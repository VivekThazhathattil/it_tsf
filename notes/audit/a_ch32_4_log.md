# Audit log a_ch32_4: ch32 qa blocks 142-188 (ch32:rbf-13 ... ch32:rbf-61)

Numerics re-run (numpy/mpmath): rbf-43 augmented system, rbf-61 FD weights, rbf-40 error table (cond. numbers agree to a factor ~1.5, norm-dependent), rbf-33 distortion table, rbf-24 numerical ranks, rbf-31 native-space table, rbf-23 Gram matrix, rbf-42 Chebyshev norms/row sums, rbf-48 cell-average error, rbf-26 r^3 eigen-signs. All agree. Other tables (FV orders, Lebesgue, Richardson, sparse LU nnz, Runge) checked analytically.

## Substantive errors / imprecisions fixed
- rbf-44 (fractional step): stability limit h^2/(4 nu)=0.096 was quoted for a spectral code; for the Fourier code of the test the limit is 2/(2 nu kmax^2)=0.039. Fixed (finite-difference vs spectral stated).
- rbf-48: "matching h^2/24 |u''|max to within 5e-3 relative" was wrong (actual deviations 6% and 1.5%). Fixed.
- rbf-54: "eight thousand times smaller" compared only with the h=0.1 result; now states both factors (8000 and 2000).
- rbf-38: unsupported claim "IMQ is a standard choice in vortex methods" removed.
- rbf-31: Fourier decay of the Gaussian native space stated too strongly (e^{-w^2/4e^2}); corrected to at-least-as-fast-as e^{-w^2/8e^2}.
- rbf-41: "exact interpolant has error 1.1e-4 there" was ambiguous (6.6e-5 at eps=0.5, 1.1e-4 at 0.05); clarified.
- rbf-42: Fourier ||D||=N/2 vs quoted 7.0, 31 (Nyquist zeroed -> N/2-1); clarified.
- rbf-53, rbf-51: equispaced-node polynomial claims softened (analyticity region; Chebyshev "almost" minimal).

## Per question (order number: id)
142 rbf-13: OK
143 rbf-14: FIXED (garbled sentence on eps and widths), GLOSS+1 (condition number)
144 rbf-15: CLARIFIED (factor eps between sqrt(1+(eps r)^2) and sqrt(c^2+r^2))
145 rbf-16: GLOSS+1 (Helmholtz decomposition)
146 rbf-17: GLOSS+1 (Halton nodes)
147 rbf-18: GLOSS+1 (added-mass instability)
148 rbf-19: OK
149 rbf-20: GLOSS+1 (manufactured solution)
150 rbf-21: OK
151 rbf-22: OK
152 rbf-23: GLOSS+1 (Gram matrix)
153 rbf-24: OK (ranks 9/13/20 verified)
154 rbf-25: OK
155 rbf-26: OK
156 rbf-27: GLOSS+1 (negative-type distance)
157 rbf-28: GLOSS+2 (Cholesky, Kansa collocation)
158 rbf-29: OK
159 rbf-30: OK
160 rbf-31: FIXED (native-space FT decay), GLOSS+1 (reproducing-kernel Hilbert space)
161 rbf-32: OK
162 rbf-33: OK (table verified)
163 rbf-36: OK
164 rbf-37: OK
165 rbf-38: FIXED (unsupported vortex-method claim; "local-looking" wording)
166 rbf-39: OK
167 rbf-40: OK (table verified)
168 rbf-41: CLARIFIED, GLOSS+2 (singular values, condition number)
169 rbf-42: FIXED (Fourier norm N/2 vs N/2-1), GLOSS+1 (ill-posed)
170 rbf-43: OK (solution verified)
171 rbf-44: FIXED (spectral stability limit), GLOSS+1 (removing the gradient part = projection)
172 rbf-45: GLOSS+1 (Moffatt eddies)
173 rbf-46: OK
174 rbf-47: GLOSS+2 (Gibbs phenomenon, ENO/WENO)
175 rbf-48: FIXED (h^2/24 comparison)
176 rbf-49: OK
177 rbf-50: GLOSS+1 (Galerkin weak form)
178 rbf-51: CLARIFIED (Chebyshev "almost" minimal), GLOSS+2 (Runge phenomenon, Lebesgue constant)
179 rbf-52: OK
180 rbf-53: CLARIFIED (analyticity condition for polynomial limit)
181 rbf-54: FIXED (factor 8000/2000), CLARIFIED (analogy), GLOSS+1 (grid convergence index)
182 rbf-55: OK
183 rbf-56: GLOSS+1 (conditionally positive definite)
184 rbf-57: GLOSS+1 (unisolvent)
185 rbf-58: GLOSS+1 (nested dissection)
186 rbf-59: OK
187 rbf-60: GLOSS+1 (mesh-velocity correction / ALE)
188 rbf-61: OK (weights verified)

No figures added (chapter already has figures in this range). \glossa providecommand was already present at line 11.
Doubtful / left: rbf-20 measured RBF-FD slopes and rbf-46 SPH numbers, rbf-17 Taylor-Green errors and rbf-19/21/22 experiment numbers were not recomputed (author-measured, plausible).
