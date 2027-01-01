# a_ch10_2 audit log (ch10, questions 47-92 by order of \begin{qa})

Recomputed numerically (scratchpad script chk.py; numpy/scipy): quadrant Gaussian fractions, Pope-model integrals (Q61), rate-distortion table (Q64), regression of Q66, mixing-layer production integral (Q73), model spectrum / wire transfer function (Q69-70), conditional-average model (Q60), RDT contraction and shear (Q59). Analytic derivations of Q48-Q92 re-derived by hand (sympy-free algebra).

## Substantive errors found (fixed)
- Q92 (IQ10#3): sign of the buoyancy production. Wrote B = +(g/rho0) <rho'w'> and "positive when light fluid rises"; light fluid rising has rho'<0, w'>0, so that expression is negative. Corrected to B = -(g/rho0)<rho'w'>.
- Q64 (more3-ratedist): table row D=1e-4 gave f_c=184 kHz, R=531 kbit/s; recomputation gives 203 kHz and 585 kbit/s (also consistent with R -> 1.44*2 f_c). Fixed.
- Q58 (more-mixlayer): example claimed 0.4986 DeltaU at sigma*y/x=3; erf(3)/2 = 0.49998. Fixed.
- Q55 (more-quadrant): Monte Carlo gives 55.5% of the stress from H=2 events (text 57%). Fixed to 56%.
- Q60 (more-interm): the model does not give a conventional rms peaking at the edge: it decreases from 0.25 (axis) to 0.20 (eta=0.8) then has a secondary bump of 0.21 near eta=1, while sigma/Ubar grows without bound. Question text and "what to remember" reworded accordingly; typo 0.505 -> 0.5 (gamma=0.5); the claim "entrainment by nibbling, not engulfment" reconciled with Q47 (nibbling converts fluid, engulfment brings it; rate set by large scales).
- Q78 (more6-plume): the sentence explaining why w decays only as z^{-1/3} was wrong/confusing ("momentum flux ... conserved"); the momentum flux M ~ z^{4/3} increases. Rewritten.

## Per question
47 FIXED/CLARIFIED (KH defined, TNTI defined, u_0 and Re defined), GLOSS+3 (vortex sheet, irrotational, nibbling)
48 OK (0.32, density factor, methane example, 8 B_u S^2 I_1 = 0.30 re-checked)
49 OK, GLOSS+1 (Taylor's hypothesis)
50 CLARIFIED (hot-wire sentence), GLOSS+1 (Kolmogorov length); all scalings re-derived, numbers re-checked
51 CLARIFIED (classical values flagged "as I recall"; 0.19 and 0.445 match Michalke), GLOSS+1 (inflection point); neutral-mode check re-verified symbolically
52 OK (exponents and numbers re-checked)
53 GLOSS+1 (momentum thickness); all widths re-checked
54 OK (all normal-tail probabilities re-checked; jet intensity flagged from memory already)
55 FIXED (57 -> 56%), checked H=0,2,4 fractions by Monte Carlo
56 OK (Favre algebra and flame-brush numbers re-checked)
57 GLOSS+2 (stream function, Stokes first problem is in 58); whole similarity derivation and every number re-derived: OK
58 FIXED (erf value), GLOSS+1 (Stokes first problem)
59 CLARIFIED (relative-intensity sentence; Sk/eps = 5.6 flagged from memory), GLOSS+1 (Kelvin modes); RDT results re-simulated (6000 -> 3000 modes): contraction 0.064, 6.9, 4.6 and shear anisotropies agree (b12 at St=1: -0.114 vs quoted -0.12, noise level)
60 FIXED (see above)
61 OK (all model integrals re-computed: u'=0.394, eta=0.229 mm, lambda=5.32 mm, Re_lambda=140, L_int=46 mm, 21% of dissipation peak at k eta=1)
62 CLARIFIED (consistency of "x<30d unreliable" with a table starting at 20d), GLOSS+1 (potential core)
63 GLOSS+1 (momentum thickness); numbers re-checked; Wygnanski constants flagged from memory already
64 FIXED (table row), GLOSS+1 (power spectral density)
65 CLARIFIED (symmetric chain assumption for the 210 bit/s), GLOSS+1 (mutual information)
66 OK (regression reproduced: B_u=6.05, x0=3.0 d, forced B_u=6.65, residual rms 0.044/0.21)
67 OK (momentum flux, Q=8 pi nu x, nu_T=0.0162 U_j d all re-derived)
68 OK
69 GLOSS+1 (Wiener--Khinchin); I = (3/4)Gamma(1/3) = 2.009 verified; model values reproduced to 1-2% (0.98, 1.53, 1.79, 1.87, 1.80 versus quoted 0.97, 1.51, 1.77, 1.85, 1.77; left as is)
70 OK (wire transfer-function ratios reproduced: 0.995, 0.980, 0.926, 0.760, 0.465)
71 CLARIFIED ("40%" relative to what), GLOSS+1 (saddle/stagnation point)
72 OK (exact momentum invariant re-derived)
73 OK (integral I=1.000 verified)
74 GLOSS+1 (projection)
75 OK
76 CLARIFIED ("aliasing" misused; normalisation of Phi_ij sentence)
77 OK (folded-mean table reproduced for I=0.5, 1.0)
78 FIXED (see above), CLARIFIED (flux definitions per unit density), GLOSS+2 (reduced gravity, top hats); table and similarity constants re-checked
79 OK
80 OK
81 CLARIFIED (note that 6x0.11=0.66 vs momentum value 0.707: synthetic constants conserve J to 7%)
82 OK
83 FIXED (stability growth rate 0.1/theta overstated; now 0.05-0.1, flagged "recalled, not rechecked"; turbulent within 1-2 D), GLOSS+1 (Kelvin--Helmholtz)
84 CLARIFIED (duct secondary-flow caveat), GLOSS+1 (inverse cascade)
85 OK
86 OK
87 OK
88 CLARIFIED (table example: decaying isotropic turbulence in a periodic box), FIG ch10_decay_timeavg (scripts/fig_audit_ch10_decayavg.py), label ch10:fig-audit-decayavg
89 GLOSS+2 (Lyapunov exponent, attractor)
90 OK
91 OK (Lyapunov prefactor and flatness range already flagged from memory)
92 FIXED (buoyancy production sign), GLOSS+1 (Rayleigh number)

Totals: 6 substantive fixes (counting Q55, Q58, Q60, Q64, Q78, Q83, Q92 = 7), 24 glosses (\glossa), 1 figure, ~10 clarity rewrites.

## Left for the user
- Q55 and Q65 quote rho_uv = -0.45 for the log layer "from memory" (flagged); Q54 jet-centreline intensity 0.25-0.3 and Q63 Wygnanski wake constants (1.63, 0.30) also from memory (flagged); I did not verify them against the original papers.
- Q58/Q80 spreading-rate constants 0.18 and 0.16 are assumptions/quoted from memory.
