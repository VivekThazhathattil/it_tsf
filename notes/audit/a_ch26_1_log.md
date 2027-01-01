# a_ch26_1 log (ch26 questions 1-38, by order of \begin{qa})
Added `\providecommand{\glossa}[2]{#1}` after the first `\end{keybox}` (no `\gloss` providecommand existed). Numbers recomputed (numpy/scipy): Blasius table, Falkner-Skan table (f''(0), delta*, H), Thwaites cylinder (102.3 deg at -0.082, 103.1 at -0.09, lambda0=0.075), Pohlhausen -theta'(0), Hiemenz heat values, Colebrook/Haaland/Moody numbers, slider pressure/load/optimum, rotating-disk ODE, turbulent 1/7-power constants, matching error 1.2e-8, Bickley, Stokes, film, Marangoni examples. No figure changed or added.
## Substantive errors / inaccuracies fixed
- Q2 (Prandtl eqs): y-momentum viscous term was stated as order eps^3; nu*v_yy is order eps (only nu*v_xx is eps^3). Fixed.
- Q5 (thicknesses): turbulent-separation H=2.2-2.8 was stated as fact; softened and flagged "quoted from memory".
- Q7 (separation): favourable-gradient profile called "convex"; it is concave (u_yy<0). Fixed.
- Q9 (Thwaites): stagnation lambda 0.075 vs exact 0.085 is ~12% off, not "a few per cent". Fixed.
- Suction: Blasius C_f at Re_x=1e6 is 6.6e-4, not 5e-4. Fixed.
- Pohlhausen thermal: Pr^(1/3) law "1% for Pr>=0.6" is 2% at Pr=100 (1.54 vs 1.572); Pr=0.01 value 0.0519 (was 0.0516, 8% not 9%). Fixed.
- Reynolds analogy example: the 5% gap is due to mutually inconsistent rounded air properties (rho c_p nu/k=0.74 vs Pr=0.71); route identity stated.
- Stokes 2nd problem: sign/wording of "drag force leads velocity by 45 deg" clarified (driving force -tau_w).
- Stokes 1st problem: "tea does not stop in seconds" reasoning was wrong (spin-down is by secondary flow); reworded.
- Displacement: correction at Re=1e3 is ~5%, not "ten per cent" (2.3/Re vs 1.328/sqrt(Re)). Fixed.
- Entrance: turbulent L_e/D=4.4Re^(1/6) gives 20-45 over 1e4-1e6 (was 25-40). Fixed.
- Turbulent plate: C_f constant 0.0577 (text had also 0.0576); noted alternative 0.059/0.074 constants used elsewhere in the chapter.
- Clauser: (0.384,4.17) pair flagged as from memory, replaced by "near 0.38, 4.1".
- Bickley: Batchelor section number "5.12" unverified; removed.
## Per question
1 OK + GLOSS+1 (no-slip). 2 FIXED (eps^3) + GLOSS+1 (parabolic). 3 OK + GLOSS+1 (shooting). 4 OK. 5 FIXED (H turb. sep.). 6 OK (FS table verified: f''(0), delta*, H, Cf). 7 FIXED (concave) + GLOSS+1 (square-root singularity; in Goldstein paragraph). 8 FIXED (Cebeci-Smith is a turbulence model, removed from integral-method list); profile constants verified. 9 FIXED (12%); cylinder 102 deg verified. 10 FIXED (Cf 6.6e-4). 11 OK (Pr table/example verified). 12 FIXED (Pr^(1/3) accuracy, 0.0519). 13 FIXED (example explanation). 14 OK (T_aw numbers verified). 15 CLARIFIED (force sign). 16 FIXED (tea). 17 OK (Womersley alpha=18, 8/alpha^2 verified). 18 OK + GLOSS+1 (singular perturbation; matching error 1.2e-8 verified). 19 FIXED (5%). 20 OK (triple-deck exponents/numbers verified). 21 FIXED (20-45 D). 22 OK. 23 OK (Colebrook examples verified). 24 OK. 25 OK (W(2)=0.1589, a_opt=2.19, W=0.1602, peak at 2/3 of L, 0.25). 26 OK. 27 OK. 28 OK. 29 OK. 30 CLARIFIED (blank line). 31 CLARIFIED (blank line). 32 FIXED (0.0577, constants note). 33 FIXED (Batchelor ref). 34 OK (Hiemenz Nu: 0.570, 0.499, 1.178 verified). 35 FIXED (Clauser pair flagged). 36 OK (disk: F'(0)=0.5102, G'(0)=-0.6159, H=-0.884, G=0.01 at 5.4, Fmax 0.181 verified). 37 OK. 38 OK + GLOSS+1 (non-normal; G_max=R^2/16 consistent).
## Totals
Errors fixed ~14, clarified/rewritten 3, glosses 6, figures 0.
## Left for the user
Weld-pool Marangoni numbers (Q37 region), critical Re of the Bickley jet "few to a few tens", Earth-mantle Pr=1e23, and the fixed table of Clauser fits with seed 1 were not independently recomputed; statements about transition-threshold exponent (Re^-1) kept with the existing caveat.
