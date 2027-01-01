# iq5 report (ch24-ch28), 8 new questions per chapter (40 total), file notes/onenote/iq5.tex
No figures made (none needed); no builds, git or chapter edits. Labels ch24..28:iq-1..8, tags IQ<NN>\#k. All numbers below were computed in numpy/scipy/sympy scripts (scratchpad iq5/v24..v28.py, sh.py, g.py).

## ch24
1 Unknown/equation counting (incompressible vs compressible), pressure as constraint (no computation).
2 Symmetries of Navier-Stokes and Burgers scaling (sympy: scaling symmetry verified).
3 Variable-viscosity stress divergence; Couette with doubling viscosity (sympy identity check; profile numbers).
4 Navier slip in pipe, Q=Q_HP(1+4b/R) (sympy). Slip lengths are illustrative.
5 Explicit stability limits, CFL vs diffusion number (numerics: FTCS r=0.45/0.5/0.55, amplification scan for C^2<=2r).
6 Waterfall/pipe temperature rise (arithmetic).
7 Borda-Carnot sudden expansion (arithmetic, worked example).
8 Siphon: u, p_top, s+H<=10.09 m (arithmetic). Remark on vacuum siphons is from literature, not tested.

## ch25
1 Kelvin wake 19.47 deg (numerical maximisation checks 19.471 deg at 35.264 deg).
2 Hull speed Fr=0.399 (arithmetic vs 1.34 sqrt(L ft)).
3 Wake vortex of heavy aircraft: Gamma=566 m2/s, sink 1.91 m/s (arithmetic).
4 Corner flow W=Az^n (sympy: harmonic, wall streamlines).
5 Biot-Savart finite segment (quadrature check, polygon limit to Gamma/2R).
6 Wave breaking limits, Miche table for T=10 s (dispersion solved numerically). Coefficients 0.142, 0.78 (McCowan), 0.89 quoted from literature knowledge, not derived.
7 Magnus/baseball: ideal cylinder upper bound vs C_L~0.2. C_L value is order-of-magnitude from memory, flagged as such in text.
8 Singing wire / smokestack Strouhal estimates.

## ch26
1 Reversibility, Taylor dye, scallop theorem (own tracer simulation with diffusion; D=0 case stated analytically, not run separately).
2 Elliptical duct Poiseuille (sympy), hydraulic-diameter comparison.
3 Raindrop terminal velocity with Schiller-Naumann; comparison with measurements stated only as 'same range', no dataset checked; overpredicts for d>=2 mm.
4 Landau-Levich dip coating (scaling derived; 0.946 coefficient quoted from literature).
5 Microchannel hydraulic resistance (series formula evaluated; 466 Pa for 1 uL/min).
6 Darcy/Kozeny-Carman (the constant 180 is the standard value quoted from memory).
7 Pipe start-up (Bessel series evaluated: t99=0.814 R2/nu, c1=1.108).
8 Stokes-Einstein diffusion vs sedimentation (arithmetic).

## ch27
1 Swift-Hohenberg (own ETD simulation: k=1, amplitude 0.3650 vs 0.36515; Eckhaus band computed).
2 Rayleigh-Darcy convection Ra_c=4 pi^2 (numerical minimisation; also 27 pi^4/4). Geothermal example is an estimate with assumed K, kappa.
3 Hexagons vs rolls via three-mode amplitude equations (simulated, thresholds match analytic 0.25 and -0.0125). Statement on liquids/gases up/down hexagon flow is from the literature, not computed.
4 Salt fingers: criterion 1<R_rho<kappa_T/kappa_S and width scale quoted from standard theory (scaling prefactor not derived); width estimate 9 mm computed.
5 Galloping (Den Hartog): derivation, ODE check of onset (only checks linear arithmetic); a=2.5 is an assumed value.
6 Richtmyer-Meshkov impulsive model (arithmetic); Delta u=50 m/s assumed.
7 Hadamard ill-posedness of vortex sheet (arithmetic).
8 Gaster transformation, error quantified with exact complex-k solutions of a model dispersion relation.

## ch28
1 Water hammer (arithmetic, Korteweg formula).
2 Tides: tidal acceleration, Moon/Sun ratio 2.18, equilibrium tide 0.54 m/0.25 m (constants G, masses, distances from memory).
3 Jurin law, suction limit, trees (arithmetic). Cohesion-tension physics described, not computed.
4 Soap bubbles/balloons (arithmetic). Neo-Hookean 1.38 maximum quoted from literature.
5 Critical Mach number via Prandtl-Glauert and C_p* (root-finding; M_cr=0.737 for C_p0=-0.43).
6 Balloon in accelerating car / rotating cup (arithmetic).
7 Maxwell model G', G'' (ODE integration verified to 1e-6).
8 Water strider, capillary length, Bond number (arithmetic; contact perimeter 4 cm assumed).

Caveats: facts quoted from literature without re-derivation are named in the text (Stokes 0.142, McCowan 0.78, Landau-Levich 0.946, Kozeny-Carman 180, Rabaud-Moisy 2013, Korteweg c). Not compiled with LaTeX (no builds allowed); checked brace/env balance and label uniqueness only.
