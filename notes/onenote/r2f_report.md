# r2f report (ch24, ch25, ch26): 27 new questions, labels chNN:jq-k, tags JQ<NN>#k

Deduped against chapter qa titles and all staged files (iq1-8, others). Search stopped when remaining ideas were covered (jets/wakes/riblets/y+ are in staged IQ10-12 or ch26 jet question; Magnus, tsunami, Kelvin wake, swell, Rankine/Lamb-Oseen already present). No figures made.

## ch24 (11)
1 jq-1 steady flow is not unaccelerated: a = (x,y) for u=(x,-y), pathlines, pressure. Verified: sympy acceleration, Bernoulli consistency.
2 jq-2 accelerating tank free-surface tilt, helium balloon leaning forward. Verified: tan(theta)=a/g = 17.0 deg for a=3.
3 jq-3 speed of sound, isothermal vs adiabatic. Verified: 290 / 343 m/s air, 1485 m/s water (K=2.2 GPa assumed, stated).
4 jq-4 Mach 0.3 and compressibility corrections (rho0/rho, Pitot). Verified numerically with exact isentropic formulas at Ma 0.1, 0.3, 0.5.
5 jq-5 principal stresses of simple shear, Mohr circle, N1. Analytic, simple numbers.
6 jq-6 Taylor-Sedov dimensional analysis, yield estimate. Computed E=1.0e14 J = 25 kt with xi=1. CAVEAT: R=140 m at 0.025 s and xi~1 are quoted from memory as standard order of magnitude (stated in the text); xi not computed.
7 jq-7 stenosis: Q ~ r^4 numbers (0.41, 2.44, 1.95). Computed.
8 jq-8 dam force and centre of pressure (24.5 MN, 81.8 MN m). Computed.
9 jq-9 forward Euler spirals out in rotation (coding). Verified by simulation: 1.2177 per revolution N=100, RK4 error 4e-8 (matches z^6/144 estimate).
10 jq-10 pressure across curved streamlines, pipe bend, river superelevation. Computed (800 Pa, 3.8 cm).
11 jq-11 pump design: Colebrook f=0.0195, H=33.6 m, 4.7 kW. Computed with brentq on Colebrook; sensitivity paragraph is an estimate (4x losses assumed, not re-run).

## ch25 (8)
1 jq-1 bubble initial acceleration 2g via added mass. Analytic; Levich 12 pi mu a U drag quoted from memory (hedged).
2 jq-2 stagnation points merge at Gamma=4 pi U a, C_L=4 pi. Verified algebra/roots by hand and with the numeric sin(theta_s) values; the real spin-cylinder lift is not quoted.
3 jq-3 capillary-gravity waves, c_min=0.231 m/s, lambda=1.71 cm, fishing line roots and group velocity. Computed (roots at U=0.5 m/s, cg/c 0.51 and 1.49).
4 jq-4 wave energy, equipartition, power 30.6 kW/m. Sympy KE=rho g a^2/4 verified; power computed.
5 jq-5 Gaussian wave-packet dispersion. Verified by direct Fourier summation of sqrt(gk): width ratio 1.415 vs sqrt2.
6 jq-6 3 vs 4 point vortices, integrability. Simulated (DOP853, 6 random ICs each, T=200): N=3 amplification 7-80, N=4 94 to 9e8. CAVEAT: only suggestive (short run, random ICs, some N=4 orbits look regular); Aref/Groebli references given from memory.
7 jq-7 sphere C_p,min=-1.25 and cavitation speed 13.2 m/s. Computed.
8 jq-8 viscous decay of surface waves, rate 2 nu k^2. Verified symbolically (sympy dissipation integral 2 mu g k^2 a^2, ratio 4 nu k^2); numbers computed. Ripple estimate uses gravity-wave dispersion (flagged as order of magnitude).

## ch26 (8)
1 jq-1 Delta p vs Q exponent: laminar 1, smooth 1.78-1.80, rough 1.92-1.95. Computed with Colebrook.
2 jq-2 pipe networks as circuits, parallel-pipe split 16:1, 5-pipe bridge solved with numpy (graph Laplacian).
3 jq-3 Washburn law with numbers and Jurin height. Computed.
4 jq-4 Hele-Shaw flow, Saffman-Taylor growth rate. Dispersion relation re-derived with sympy; numbers lambda_m=12.6 mm, s_max=0.33/s.
5 jq-5 Dean number and secondary flow. Scaling argument only (De=158 computed); strong-curvature estimate is crude and said so.
6 jq-6 laminar pipe Nusselt number 48/11 (sympy) and 3.657 isothermal (Graetz eigenvalue 7.3136 by shooting).
7 jq-7 cubic law for slit flow, piston leakage 1.16 mL/s (computed); eccentric annulus factor (1+1.5 eps^2) quoted from memory, flagged.
8 jq-8 kinetic-energy and momentum correction factors: laminar 2 and 4/3; n=7 turbulent 1.058, 1.020 (numerical integration).

Self-check: 27 begin/end qa pairs, braces balanced, labels unique, no \qref/\cref, no figures.
