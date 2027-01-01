# Audit log a_ch27_3: chapters/ch27_stability_transition.tex, qa blocks 87-129

Numerics re-checked with numpy/scipy (Ginzburg-Landau eigenvalues, Bickley jet by parity, mixing-layer pinch point, third-order model by direct integration, WKB error, Bessel ratios, Orr-Sommerfeld Blasius, variable-density Rayleigh table, wake absolute growth rates, mean-flow saturation ODE).

## Substantive errors found and fixed
- 93 (20251121#1): advection removal written `A=exp(-Ux/(2(1+ic)))B`; the sign must be `+` (else the B_x term does not cancel). Fixed.
- 93: global growth rate at mu0=0.25 given as 0.086; formula and matrix eigenvalue give 0.076 (0.0759). Fixed.
- 95 (#18): 10 cm body at Re=100 sheds at 1.6e-3 Hz (not 0.16 Hz); time scale is 1e4 (not 100) times longer. Fixed.
- 122 (WK#6): Bessel ratios I1(K/D)/I0(K/D) were the simulated values; exact are 0.864/0.446 and 0.446/0.124 (were 0.862/0.442, 0.442/0.121). Fixed.
- 128 (WK#49): stream function convention inconsistent (v'=d_x psi, omega'=-lap psi); now u'=d_y psi, v'=-d_x psi, omega'=-lap psi (consistent with Rayleigh eq.). Fixed. Offset rows of the numerical table lacked A=0.6; added (checked 0.1896/0.1905/0.1918/0.2108/0.1315).
- 96 (#23): "empirical fits St=a+b Re-c/Re" replaced by Roshko's fit 0.212(1-21.2/Re), quoted from memory.
- 129 (WK#25): Prasad-Williamson exponent statement flagged "quoted from memory" (they report frequency ~ Re^0.67).

## Per question
- 87 (20250117#3): GLOSS+2 (linear complex Ginzburg-Landau eq., wavemaker); CLARIFIED sign of Im s / frequency, "stationary envelope, travelling phase". Numbers verified (-0.0029+0.0758i, peak x=4.3-4.4).
- 88 (#4): GLOSS+1 (in phase with acoustic pressure / Rayleigh criterion); CLARIFIED p-hat defined. OK otherwise.
- 89 (#5): GLOSS+2 (Reynolds stress, tilt against shear); CLARIFIED e-folding time. Numbers OK (2.48 1/s).
- 90 (#6): GLOSS+1 (transient growth); CLARIFIED Re_delta* definition. OK.
- 91 (#7): FIG ch27_bickley (growth curves and v-hat of the two classes); GLOSS+1 (stream function); ratio stated 0.160/0.046=3.5 (computed 0.1606/0.0460, parities checked).
- 92 (#8): OK (numbers verified).
- 93 (20251121#1): FIXED x2 (above); GLOSS+1 (saddle point). Threshold 0.174 and pocket |x|<4.7 verified.
- 94 (#10): GLOSS+1 (Stuart-Landau equation). ODE numbers verified (overshoot 0.3352, final 0.3162, M=0.2).
- 95 (#18): FIXED (above); GLOSS+1 (normal form).
- 96 (#23): FIXED fit; GLOSS+1 (drag crisis).
- 97 (#29): GLOSS+1 (Arnold tongue). Adler algebra verified; the simulated locking ranges were not recomputed. The "popcorn function of the number-theory notes" cross-reference is not verifiable here and was left.
- 98 (#19): CLARIFIED/softened "what to remember" (eigenvalue computation decides; parallel model only an analogy), cross-ref to Bickley figure; GLOSS+1 (Hopf bifurcation).
- 99 (Answers#1): GLOSS+1 (continuation); CLARIFIED definition of R, U1, U2. Saddle at R=1.4 recomputed: alpha0=0.276-0.456i, omega0i=0.0296 (matches); R_c=1.315 is Huerre-Monkewitz (from memory).
- 100 (C2-Tp026-3): GLOSS+1 (pitchfork). OK.
- 101 (PS#A28): GLOSS+1 (causality). Closed form and 0.478506 verified.
- 102 (PS#A14): GLOSS+1 (dispersion). Numbers verified (0.5422).
- 103 (PS#A13): GLOSS+1 (valleys). OK.
- 104 (PS#A15): GLOSS+1 (Laplace's method). OK.
- 105 (PS#A17): CLARIFIED "lower saddle" = smaller omega_i; GLOSS+1 (pinch). Growth rates 0.153 and 0.148 reproduced.
- 106 (PS#A18): OK (roots and branch point verified).
- 107 (PS#A10): OK.
- 108 (PS#A11): OK (symmetry relation and saddle formulas verified).
- 109 (PS#A12): OK.
- 110 (PS#A16): OK.
- 111 (PS#A19): GLOSS+1 (WKB). WKB error table verified.
- 112 (PS#A20): FIG ch27_glsigma (sigma(V) for convective and absolute cases); CLARIFIED trailing/leading edge.
- 113 (PS#A21): CLARIFIED Ra defined; GLOSS+1 (non-normal amplification). 27 pi^4/4 = 657.5 verified.
- 114 (PS#A22): FIXED/CLARIFIED FWHM 0.66 refers to the energy gain (amplitude gain: 1.0); GLOSS+1 (resolvent). 0.293, e^2.93=18.7, |omega|<1.41 verified.
- 115 (PS#A25): OK.
- 116 (PS#A26): CLARIFIED/softened Ruelle-Takens statement; GLOSS+1 (Floquet multipliers).
- 117 (PS#A29): GLOSS+1 (stationary phase). Sigma values verified.
- 118 (PS#A30): GLOSS+1 (weakly nonlinear multiple-scale expansion). Linear derivation verified.
- 119 (PS#A31): GLOSS+1 (turning points). WKB errors 0.0211/0.0102/0.00124 verified.
- 120 (WK#1): OK. Absolute growth rates 0.0526, 0.168, 0.0858, 0.1228 reproduced with a variable-density Rayleigh solver (the S=0.6 and S=0.4 points did not converge in my quick saddle search and were not re-verified).
- 121 (WK#3): CLARIFIED (C_pb defined). Numbers verified.
- 122 (WK#6): FIXED (above).
- 123 (WK#9): GLOSS+1 (momentum thickness). Frequency numbers consistent.
- 124 (WK#20): OK (25, 265, 1.8 mm verified).
- 125 (WK#21): GLOSS+1 (bistable). Fixed points and example verified.
- 126 (WK#22): OK.
- 127 (WK#45): GLOSS+2 (Orr-Sommerfeld, e^N). OS recomputed: max omega_i=0.0031, c=0.355, band 0.165<alpha<0.35 at Re=1000 (consistent); critical Re about 520-527.
- 128 (WK#49): FIXED (above); GLOSS+1 (baroclinic torque). Table verified.
- 129 (WK#25): GLOSS+1 (drag crisis); softened Prasad-Williamson. Fit values and worked example verified.

Totals: errors fixed 7 (incl. 2 corrected-to-exact), glosses 33, figures 2 (ch27_bickley, ch27_glsigma; scripts/fig_audit_ch27_bickley.py, scripts/fig_audit_ch27_glsigma.py).
