# a_ch13_2 audit log (ch13_kolmogorov_dns.tex, questions 45-88 by order of \begin{qa}; #188 ... 20241029#2)
`\providecommand{\glossa}` was already present (line 12). New figures: `figures/ch13_corr_eddy.pdf`, `figures/ch13_hit_scales.pdf` (scripts `scripts/fig_audit_ch13_corr_eddy.py`, `scripts/fig_audit_ch13_hit_scales.py`). No existing figure was overwritten. Dollar signs and braces re-checked for every qa block of the range (balanced).

## Substantive errors found (FIXED)
- Q58 (etawall): the dimensional example said y = 6 mm at y+ = 100 with nu/u_tau = 30 micrometre; correct is 3 mm. FIXED.
- Q79 (restricted Euler, Q0=-1, R0=0): "blow-up at t = 1.98 s" was the time to reach the threshold |Q|,|R|>1e3, not the blow-up time. Closed form t* = (sqrt3/2) int_1^inf ds/sqrt(s^3-1) = 2.103 s (adaptive integration with threshold 1e8 gives 2.10). Other starting points shift by ~0.12 s likewise. FIXED, closed-form derivation added.
- Q79: new gloss on Cayley-Hamilton written correctly (lambda^3+Q lambda+R=0, tr A^4 = 2Q^2).
- Q65 (channel cost): U+_max at Re_tau=5200 was quoted as 27; the log law gives 26.1 (used correctly in the following numbers). FIXED.
- Q74 (E11): compensated 1-D spectrum at k1*eta=0.1 is 83% of the plateau (recomputed), text said 86%. FIXED.
- Q57 (kmax): model-spectrum cut-off was written without the "-0.4" of Pope's form (the tables are computed with it). FIXED; "m extra derivatives" (m undefined) replaced by "two more derivatives"; ">99.7%" tied to table (99.8%).
- Q45/Q47/Q48: "12288^3 at Re_lambda ~ 1300" is inconsistent with this book's own example (Re_lambda = 1000 needs ~12000 points); softened to Re_lambda ~ 1e3 and marked from memory. Box ">= 8 L11" (inconsistent with the 5 L11 of the example) replaced by "a few L11", from memory.
- Q61: CFL velocity sum defined as sum of components at 4u' but numbers use the vector length 4 sqrt3 u'; clarified (12u' would give 1.7x more steps; Q70 uses 12u').
- Q66: "each factor 10 in D/k costs 1.66 bits per retained mode" misread the table (averages grow slower); reworded.
- Q60: cascade-time sum counted per e-fold of kappa but called "per octave"; clarified (factor 1/ln2 does not change conclusion); "13 tau0" statement clarified.
- Q82: Loitsyansky invariant presented as exact; caveat added (Proudman-Reid, from memory). Exponent range 1.1-1.4 flagged from memory.
- Q52: l_EI, l_DI used but undefined; defined (L/6, 60 eta, from memory).

## Recomputed and confirmed OK (numpy/scipy)
Pope model-spectrum tables of Q57, Q67, Q73, Q75, Q83 (all within rounding), p-model exponents and flatness 6.2 (Q54), QR model blow-up times (Q79), DNS-cost, CFL ratios, memory and core-hour numbers (Q45, Q46, Q61, Q65, Q70, Q85), E11 constants 18/55 and (55/18)^1.5 = 5.3 (Q55, Q74), Pao closed form and numbers (Q59), flux/cascade-time numbers (Q60), Batchelor/Obukhov-Corrsin table (Q62), Richardson constants 8/27 C2^1.5 = 0.82 (Q63), Burgers shock epsilon 0.0465 (Q68, Q69), exponential/Gaussian correlation numbers (Q72), Fjortoft 12:-15:3 (Q78), forced-Burgers table (Q80), decay exponents (Q82), ladder table (Q84), cost table (Q85).

## Per question (number = order of \begin{qa} in the file)
45 (#188) FIXED (Re_lambda of 12288^3, from memory; missing space), CLARIFIED (Re_L, L, L11 defined in the example), GLOSS+1 (wall units)
46 (#189) GLOSS+1 (CFL); numbers OK
47 (#190) GLOSS+2 (homogeneous, mixture fraction); 12288^3 marked from memory
48 (#191) GLOSS+1 (Nyquist wavenumber); box-size claim softened; aliasing example and cost numbers OK
49 (#192) OK
50 (#193) GLOSS+1 (implicit time stepping); grid numbers (0.054, 4.4, 188, 7.1, 0.67 mm) recomputed OK
51 (#194) GLOSS+1 (eddy-viscosity models, SST etc.); duct example flagged in text as unverified (already)
52 (#195) FIXED (l_EI, l_DI defined), GLOSS+1 (spectral flux), backscatter fraction marked from memory
53 (struct2) GLOSS+2 (Kolmogorov's second hypothesis, Holder exponent), C2 = 27/55 Gamma(1/3) added (from memory), worked example OK
54 (pmodel) GLOSS+1 (flatness), S_p defined; all exponents recomputed OK
55 (probe) GLOSS+2 (compensated spectrum, Nyquist frequency); numbers OK
56 (avg) GLOSS+1 (Ornstein-Uhlenbeck), CLARIFIED (river analogy); derivation, exact exponential result and worked examples OK
57 (kmax) FIXED (see above), GLOSS+1 (modified wavenumber); tables recomputed OK
58 (etawall) FIXED (3 mm), CLARIFIED (kappa = von Karman constant, not wavenumber), GLOSS+1 (production)
59 (lin) GLOSS+2 (closure, triads); Pao numbers recomputed OK
60 (flux) FIXED/CLARIFIED (octave vs e-fold, 13 tau0), GLOSS+1 (octave)
61 (Re_lambda cost) CLARIFIED (velocity sum), GLOSS+1 (CFL condition); all table entries recomputed OK
62 (scalar) GLOSS+1 (viscous-convective range); OK
63 (Lagrangian) GLOSS+2 (Langevin model, Taylor's hypothesis); OK
64 (validate) GLOSS+1 (integrating factor), CLARIFIED (what TGV is, peak time). TGV table: see "doubtful" below
65 (channel cost) FIXED (26), GLOSS+1 (Courant); scaling numbers OK
66 (bits) FIXED (reading of table), GLOSS+1 (reverse water-filling / rate-distortion)
67 (alias) OK (table recomputed)
68 (whyeta) CLARIFIED (overstated "orders of magnitude"), GLOSS+1 (Gibbs phenomenon)
69 (anomaly) CLARIFIED (shock dissipation (du)^3/12 sentence; nu^-1 vs nu^-1/2), GLOSS+1 (Onsager's conjecture)
70 (HIT design) GLOSS+1 (Taylor microscale), FIG ch13_hit_scales; numbers recomputed OK
71 (Gaussian) GLOSS+1 (entropy); OK
72 (exp. correlation) GLOSS+1 (cosine transform); numbers recomputed OK
73 (slope) CLARIFIED (reference to "relation of the chapter"); table recomputed OK
74 (E11) FIXED (83%), GLOSS+1 (spectrum tensor)
75 (box) GLOSS+1 (periodic images); table recomputed OK
76 (shell) GLOSS+1 (Parseval); lattice counts 18, 62 checked
77 (dissipation) CLARIFIED (the factor 15 explained as 3 + 6x2; pseudo-dissipation defined)
78 (2D) GLOSS+1 (palinstrophy); Fjortoft numbers OK
79 (QR) FIXED (blow-up time 2.10 s, closed form), GLOSS+1 (Cayley-Hamilton)
80 (Burgers 3rd order) GLOSS+1 (homogeneity); derivation re-derived, table recomputed OK; accent in Karman-Howarth
81 (Taylor) GLOSS+1 (Ornstein-Uhlenbeck); I^2/9 expansion OK
82 (decay) FIXED (Loitsyansky caveat), GLOSS+1 (Saffman turbulence)
83 (eps estimators) OK (table recomputed within 0.5%)
84 (ladder) OK
85 (cost interview) OK (table recomputed)
86 (pseudo) GLOSS+1 (collocation); OK
87 (20241029#1) FIG ch13_corr_eddy; OK
88 (20241029#2) CLARIFIED ("Your definitions" -> "The everyday definitions")

## Left for the user
- Q64: independent rerun (N=64, my own pseudo-spectral RK4 code) reproduces eps_peak = 0.01340 at t = 9.2 (N=48 gives 0.0122); the converged value at kmax*eta<0.5 was not tested beyond N=128 and published benchmark peak (recalled, ~0.013) may differ by a few per cent; caveat added in the text.
- Q51 transition-duct example and the exact "from memory" literature values (Lee & Moser 5200, Choi & Moin exponents, C0 = 6, Cepsilon 0.4-0.5, Yeung 12288^3) were not re-verifiable offline; they are marked "from memory".
