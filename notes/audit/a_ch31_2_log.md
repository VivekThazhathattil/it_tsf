# a_ch31_2 log: ch31 qa blocks 36-70 (Miles-Howard ... heat transfer attached/detached)
All numbers recomputed with numpy/scipy/sympy (scratch scripts, not saved in repo); no figures added; existing figures untouched.
## Substantive errors found
- 55 (Elder, more6-elder): sign error in the derivation: with c'=-b dc/dx the ODE is (eps b')'=-u', not +u'; as written K came out negative. Fixed by c'=+b dc/dx and K=-(1/h) int u'b dz (result K=(1/h)int F^2/eps unchanged).
- 49 (Thorpe): clarified that L_T is the rms over samples with non-zero displacement (this reproduces the quoted noise numbers 0.051, 0.067, 0.112, 0.259 m; the span-rms definition would give 0.02, 0.05, 0.10, 0.25).
- 59 (eddy diffusivity): "within 10% after 1040 s" wrong; Taylor's curve is within 10% of 2Kt at t=10 T_L=1000 s. Fixed.
- 58 (room): steady-state air change rate for 1000 ppm is 4.27/h, not 4.2: fixed to 4.3.
- 52 (de Bruijn): setup incomplete (bump centres not given; "weights 0.6/0.4" are peak heights before normalisation, not masses; with mass weights the table is different). Now stated; table reproduced exactly (h=0.913,1.359,1.610,1.735,1.805).
- 38 (counter-gradient): tau=100 s was called "of the order of the eddy turnover time" (500-1000 s); reworded as a fraction of it.
- 46 (jpf): exponents at z/l_M=0.5 recomputed (-0.93,-1.01) vs quoted -0.88,-0.96 (source-size dependent): now approximate; fountain 1.70 l_M -> approx 1.7 (computed 1.73).
- 43: unstratified dilution at 11.5 m is 32.1 not 31.9: set to 32.
- 56 (numdiff): top-hat extremes/TV differ by a few per cent with hat width (mine: 1.24/-0.24, TV 14.2): text now says "about 7 times" and notes dependence on hat.
- 68 (ABC exponent): recheck gives 0.125-0.132 for chaotic starts but about 0.01-0.02 for starts in regular islands: text qualified.
## Per question
36 GLOSS+1 (Taylor-Goldstein), CLARIFIED (self-adjoint wording; verified symbolically that eq. 2 follows from TG), FIXED wavelength statement (growth rates 0.190/0.126/0.089/0.047 verified by eigenvalue computation)
37 GLOSS+2 (Taylor's hypothesis, Galilean invariance); numbers OK
38 FIXED (tau comment), GLOSS+2 (pressure scrambling, counter-gradient); numbers OK
39 CLARIFIED (Ri saturation wording); all numbers OK
40 GLOSS+1 (cascade by strain); derivation and numbers OK
41 GLOSS+1 (Nyquist wavenumber); table OK
42 CLARIFIED (peak/mean factor softened); all MTT numbers reproduced
43 FIXED (32); N, z_n, z_max, S for alpha=0.08/0.1/0.12 reproduced
44 GLOSS+2 (KL divergence, Lyapunov exponent); simulation reproduced
45 OK (all entropy rates, tau_c, sigma recomputed)
46 FIXED (see above)
47 OK
48 OK (table reproduced)
49 FIXED/CLARIFIED (see above)
50 CLARIFIED (k defined; Pr comparison of eta values); BVP numbers reproduced
51 OK (table, crossover 1.06 m reproduced)
52 FIXED/CLARIFIED, GLOSS+1 (Fisher information)
53 CLARIFIED (turnover count 30-40); table and entrainment formula verified
54 GLOSS+1 (well-mixed condition); equilibrium fractions 0.258/0.182 reproduced
55 FIXED (sign)
56 FIXED (minor wording/typo, hat note)
57 OK (all times reproduced)
58 FIXED (4.3)
59 FIXED (1000 s)
60 OK (Spalding integrals reproduced: 1.26/1.14, 0.43/0.40)
61-67, 69, 70 OK (numbers rechecked where numeric)
64 OK
65 OK
66 CLARIFIED (U stated)
68 CLARIFIED (see above)
Doubtful, left: 61 roll aspect ratio and attribution of HCR mechanisms are from memory; 36 band edges not recomputed; 70 Eaton-Johnston reattachment length quoted from memory.
