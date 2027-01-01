# Audit log a_ch27_2: ch27 qa blocks 44-86 (by order of \begin{qa})

Recomputed numerically (numpy/scipy): OS plane Poiseuille bands, Orszag eigenvalue, Rayleigh-Benard growth rates (Chebyshev), rotating-convection table, Couette lift-up gain, mixing-layer profile table, lift-up/norm models, Faraday Floquet thresholds, Hopf normal form, Lorenz eigenvalues, Rayleigh-Plateau, KS (IFRK4).

## Substantive errors found (fixed)
- 80 (Hopf normal form check): r(100)=0.1999 was wrong; exact solution gives r(100)=0.188, r(200)=0.19999. Fixed.
- 48 (frozen eigenvalues): average of A(t) over a period is not -I/4 but [[-1/4,1],[-1,-1/4]] (eigenvalues -1/4+-i). Fixed.
- 46 (viscosity, PPF): Orr-Sommerfeld bands were off: alpha=1 band is 5.8e3-3.2e4 (not 7e3-3e4); alpha=0.9: 7.0e3-7.8e4 (not 8e3-7e4); alpha=0.8: 1.0e4-1.9e5 (not up to 1.7e5). Fixed (maxima were right).
- 77 (vortex-tube spacing): TS wavelength near critical point is ~20 delta* (alpha delta*~0.3), not 10 delta*; 1 cm -> 2 cm. Fixed.
- 55 (KS): L=13 is not periodic in the long run; energy oscillation is a long transient decaying to a constant-energy state (<u^2>=1.467). Table/text/caption/summary corrected; L=10,22,50 statistics reproduced.
- 44 (Blasius): delta_99 = 2.85 delta* = 4.3 mm (was 2.94, 4.4 mm). Fixed.
- 56 (Rayleigh, Taylor-Couette): "common mistake" wrongly called inner-only rotation a mistaken-unstable case; rewritten (co-rotation unstable for Omega2<6.94, stable above).
- 60 (slowing down): "100 tau gives 5% variance accuracy" wrong (about 14%; 5% needs ~1000 tau). Fixed.
- 78 (Rayleigh criterion, parcels): diffusion time is d^2/nu (=1e2 s for 1 cm gap), not r^2/nu. Fixed.
- 83: lambda_1 at r=28 given as 0.93, standard value is 0.906; fixed to 0.91 and added the note that chaotic transients/coexisting attractor start at r~24.06 (quoted from memory) because the Hopf is subcritical.

## Per question
44 FIXED (delta_99) + GLOSS+2 (Chebyshev collocation, Gaster's relation)
45 OK + GLOSS+1 (Kaplan--Yorke dimension); numbers verified
46 FIXED (bands) + GLOSS+1 (phase shift u', v')
47 OK (sigma_max=38.95 at k=4.00, band 1.06-7.22, sigma(kc)=34.7, Ra=1500 -> -2.2, Ra_c, all reproduced)
48 FIXED (averaged matrix) + GLOSS+1 (Floquet exponent)
49 OK (G=625.3, P matrix, kappa(P)=5002, weighted gains reproduced)
50 OK (Orszag eigenvalue reproduced)
51 CLARIFIED (the unstable branch exists only for mu<0)
52 FIXED (0.1843 -> 0.1841); table reproduced
53 FIXED (0.0704 -> exact 0.0703 vs approx 0.0707 wording); rest verified
54 OK (derivation and numbers checked)
55 FIXED (L=13 state) + GLOSS+1 (exponential time differencing)
56 FIXED (common mistake); table of Phi verified
57 OK (G(Re=200,beta=1.6)=46.83 reproduced, t_opt=28.4)
58 OK (Floquet thresholds reproduced) + GLOSS+1 (Arnold tongue)
59 OK (table reproduced) + GLOSS+1 (Taylor--Proudman effect)
60 FIXED (record length)
61 OK
62 OK
63 OK (eigenvalues reproduced)
64 CLARIFIED/OK (rescaling re-derived symbolically by hand) + GLOSS+1 (Galerkin)
65 OK
66 CLARIFIED (sigma>>1 wording)
67 CLARIFIED (one of the simplest)
68 OK
69 OK
70 OK
71 OK
72 OK
73 OK
74 GLOSS+1 (pinch-point criterion)
75 OK
76 CLARIFIED (pairing vs 3D instability)
77 FIXED (TS wavelength)
78 FIXED (diffusion time)
79 CLARIFIED (global frequency statement softened, quoted from memory)
80 FIXED (numerical check)
81 OK (averaging and numbers verified)
82 OK + GLOSS+1 (non-normal); R^2/16 model verified (R=10: 6.57)
83 FIXED (lambda_1, subcritical note)
84 OK
85 OK
86 OK + GLOSS+1 (Biot--Savart law)

No figures added (none needed). Doubtful, left: block 57 t_opt/Re=0.142 here vs 0.117 in the literature (the calculation here reproduces 28.4 at Re=200, so likely different Re definition); synthetic-experiment numbers in 51, 60, 62 not recomputed; "quoted from memory" items: transition Ra_x~1e9, Tu<0.1% for TS dominance, Chomaz-Huerre-Monkewitz global frequency.
