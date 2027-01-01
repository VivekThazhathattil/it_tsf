# a_ch29_2 log: ch29, qa blocks 42-82

Numerics rechecked with numpy/scipy: Lilly constants, p-model, L96 sums, ADC floors and bit counts, E11 model values, mutual-information table, Szego bits, S2 slopes, closure toy model, Wiener-Khinchin integral, Prandtl friction law, Fubini/Burgers triad transfer, scale tables.

## Substantive errors (fixed)
- 80 (20241120#2): integral of E/k was 0.4824 (l=0.758L, "direct 0.760") because the 3D spectrum was normalised on a truncated k range (the k^-5/3 tail beyond kL=1e3 is 1.5% of the energy). Correct: 0.4754, l=0.747L; direct integral of R11 = 0.7468 (verified). Text fixed; caption set to 0.75L. Figure file untouched (shading visually unchanged); script scripts/fig_nb7_d.py still uses the truncated normalisation (not edited).
- 60: variance of U[0.1,1.9] stated as 0.30; correct 1.8^2/12=0.27 (closure results unchanged, verified 0.4638, 0.2351, 0.1370).
- 42: (pi/10)^{4/3}=0.2135 not 0.2145 (4.80e-3 not 4.83e-3; Pi/eps check 0.207x4.80e-3).
- 51: local slopes at r=0.01 recomputed: 0.506, 0.670 (were 0.501, 0.667); others confirmed.
- 45: eps/(15 nu)=973 (was 975).
- 71: "energy per octave drops by 10^-2/3 per decade" was inconsistent; now u_k^2 drops by 10^{2/3} per decade of k.
- 57: ocean large eddies L/u'=1000 s are tens of minutes, not hours.
- 52: equality in |H|<=2 kmax E needs all energy on the shell kmax with one sign (Beltrami at kmax), clarified; ABC check added (2 kmax E=3=H).
- 55: intuition sentence on the sign of tr S^3 was misleading (said more stretching than compression); now: strongest strain direction compressive, two weaker stretching.

## Per question
42 FIXED (numbers) + GLOSS+1 (eddy viscosity)
43 OK + GLOSS+1 (information dimension)
44 OK + GLOSS+1 (Lyapunov exponents)
45 FIXED (973)
46 OK
47 OK (table recomputed, bias 0.015 confirmed)
48 OK
49 CLARIFIED + GLOSS+1 (relative entropy)
50 OK (bits 8.69/2.75/6.77/5.9 confirmed) + GLOSS+1 (Wold decomposition)
51 FIXED (slopes)
52 FIXED (equality condition) + GLOSS+1 (helicity)
53 OK + GLOSS+1 (enstrophy)
54 OK
55 FIXED (intuition) + GLOSS+1 (vortex stretching)
56 OK
57 FIXED (hours) + GLOSS+1 (Taylor microscale); all table entries confirmed
58 CLARIFIED (setting sentence, label kept) + GLOSS+1 (shell model)
59 OK
60 FIXED (variance)
61 OK
62 OK
63 OK
64 OK
65 GLOSS+1 (flatness)
66 GLOSS+1 (dissipative anomaly)
67 OK
68 OK
69 OK
70 OK
71 FIXED
72 OK
73 OK
74 OK
75 OK
76 OK
77 OK
78 OK
79 OK
80 FIXED (see above) + GLOSS+1 (Wiener-Khinchin)
81 OK (Fubini triad transfer 0.160 forward, 0 reverse reproduced)
82 OK (Prandtl f=0.0309, 0.0180, 0.0116, 0.0081 reproduced)

Totals: 9 errors fixed (8 numeric/wording, 1 normalisation error), 2 rewritten sentences, 13 glosses, 0 figures; \glossa definition added (line 12). No control characters found; qa blocks 205/205 balanced.
Not verifiable (simulation outputs quoted in the text, left as is): 44 L96 table, 46 estimator values, 48, 49, 52 (iii) enstrophy factor 2.68, 53, 54, 56, 58, 59, 63 time fraction 0.505.
