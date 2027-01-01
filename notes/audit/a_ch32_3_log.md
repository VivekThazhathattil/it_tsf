# a_ch32_3 log: ch32 qa blocks 95-141 (note-20241103-14 ... rbf-12)
Numbers recomputed with numpy/scipy (scripts in scratchpad, not kept): collocation, MC, KL eigenvalues, Legendre/Laguerre/Hermite truncations, Gauss-Hermite, PCE pipe flow, KL variance capture, bandpass, random-media KL counts, fsolve, sqrt/log series, Chebyshev/Runge, RBF examples, RBF-FD orders, space-time collocation table, Gram matrix, PD tests.
## Substantive errors / numeric fixes
- 115 (20241119#5, pipe PCE): c_6 printed 1.0e-6, recomputed 1.36e-6 -> 1.4e-6. FIXED
- 123 (20241119#18, bandpass): M=31 centre gain quoted 1.000, recomputed 0.981 (M=101: 1.002) -> corrected text. FIXED
- 139 (rbf-6): Chebyshev degrees 13/24/44 and Gaussian-RBF N=10/18/32 not reproducible; recomputed 14/24/46 and 9/15/27 (eps search stated) -> replaced, wording "1.7-2x". Halton/random table rows depend on seed -> flagged in text (uniform-grid row verified). FIXED
- 131 (rbf-2) table row "conditioning N^4 for Chebyshev" was ambiguous (N^4 is the D^2 stiffness, not a condition number) -> reworded. FIXED
## Per question (order index in file)
95 note-20241103-14: numbers OK; GLOSS+1 (dealiasing)
96 note-20241103-15: OK
97 note-20241103-16: OK (MC numbers verified)
98 note-20241103-17: OK
99 note-20241103-18: OK; GLOSS+1 (adjoint)
100 note-20241104-28: OK
101 note-20241104-29: OK; GLOSS+1 (Mercer's theorem)
102 note-20241111-14: OK (eigenvalues verified)
103 note-20241104-30: OK; GLOSS+1 (orthogonalise / Gram-Schmidt)
104 note-20241104-31: CLARIFIED (orthogonality under rho vs under Pr are the same statement)
105 note-20241104-32: CLARIFIED (inconsistent index notation a_{ik}, a_{ak} replaced by coefficient vectors a_k, b_k); numbers OK
106 note-20241104-33: OK; GLOSS+1 (Radon-Nikodym derivative)
107 note-20241104-34: OK; GLOSS+1 (Minkowski's inequality)
108 note-20241105-1: OK (all error sequences verified)
109 note-20241104-37: OK; GLOSS+1 (residual)
110 note-20241105-2: OK
111 note-20241117-3: OK
112 note-20241117-4: OK
113 note-20241117-6: OK
114 note-20241119-5: FIXED (c_6 above)
115 note-20241119-6: OK; GLOSS+1 (Wiener chaos)
116 note-20241203-1: OK (variance fractions verified)
117 note-20241203-2: OK
118 note-20241130-1: OK; GLOSS+1 (law of total variance)
119 note-20241119-16: OK
120 note-20241119-17: OK; GLOSS+1 (pre-whitening)
121 note-20241119-18: FIXED (centre gain); FIG ch32_bandpass (figures/ch32_bandpass.pdf, scripts/fig_audit_ch32_bandpass.py, label ch32:fig-audit-bandpass)
122-126 note-20241229-1..5: OK (interval, fuzzy, Dempster-Shafer combination, possibility numbers and KL counts 21/41/197 all verified)
127-128 note-20250928-1,2: OK (sqrt and log numbers verified)
129 note-answers-2 (fsolve): OK (residual sequence verified)
130 rbf-1: OK (Runge/Chebyshev/derivative errors verified); GLOSS+2 (Runge phenomenon, Bernstein ellipse)
131 rbf-2: FIXED (conditioning row); RBF-FD orders h^1.9/3.9/6.0 verified
132 rbf-3: OK (weights verified)
133 rbf-4: OK (D matrix verified)
134 rbf-5: OK (error table verified)
135 rbf-6: FIXED (above)
136 rbf-7: OK
137 rbf-8: OK (Taylor-Green divergence numbers not re-run; left as quoted)
138 rbf-9: OK (weights, error, cond verified)
139 rbf-10: OK (eigenvalue signs reproduced)
140 rbf-11: OK; GLOSS+1 (positive definite); eigenvalue patterns reproduced
141 rbf-12: OK (Gram eigenvalues, cond verified)
(Index labels above 122+ are approximate groupings; the file order is as listed in the chapter.)
## Totals
errors fixed 4 (+1 ambiguity), clarified 2, glosses 13, figures 1.
