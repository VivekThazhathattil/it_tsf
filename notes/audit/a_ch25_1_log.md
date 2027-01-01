# a_ch25_1 log: chapters/ch25_vorticity_potential_waves.tex, questions 1-40

## Substantive errors found and fixed
- Q27 (more-rayleigh): Lamb-Oseen core pressure drop was 0.679 rho[...]^2 and 1.67 rho u_max^2. Exact value is ln2 = 0.693 (integral done analytically, checked numerically) and 1.70 rho u_max^2. Tornado number 9.8 -> 10.0 kPa. Also clarified that r_c here is the exponent scale (u_max at 1.12 r_c).
- Q33 (lifting line): semi-infinite filament at its end induces one HALF (not one quarter) of the infinite-line value; text fixed. Last "common mistake" sentence rewritten (was garbled).
- Q8 (pointvortex): leapfrog description was backwards (rear pair "shrinks the front pair and is widened"). Integrated the 4 vortices: the narrow rear pair slips through the wide front pair, then is widened while the front pair contracts; text rewritten.
- Q21 (conformal): "maximum thickness 0.527, t/l=13%" was the total vertical extent of the cambered section; true max thickness about 0.48 (12%). Reworded.
- Q25 (qcriterion): "Q ignores the uniform shear (contributes 0)" is only true for shear alone; cross terms exist (Q=40 vs 16 s^-2 at the vortex centre). Reworded.
- Q10/Q11: u_max constant 0.1139 -> 0.1138 (0.715/2pi = 0.11384).
- Q39 (ring exam): Kelvin constants (-1/4, -7/4) are for uniform core, the problem uses a Gaussian core; caveat added (Saffman constant about -0.56, from memory).

## Per question
1. FIXED: "Three examples" -> "Four"; item (iv) rewritten for clarity.
2. CLARIFIED: bulk-viscosity caveat for compressible form; GLOSS+1 (baroclinic torque). Derivation, numbers OK.
3. GLOSS+1 (enstrophy). Stretching, tilting, example numbers, baroclinic estimate (1.6e-5 s^-2) recomputed, OK.
4. OK (Gamma_s = 24.7 m^2/s recomputed).
5. FIXED: Theorem 2 statement "omega_i/rho in the incompressible case" -> omega/rho in general (omega itself for constant rho). Ring and tornado numbers OK.
6. OK (Biot-Savart derivation, segment, ring centre 5 m/s recomputed).
7. OK (units, Beltrami, 258 s^-1 recomputed). Moffatt/Moreau/Brissaud citations quoted as in the text (not re-verified).
8. FIXED leapfrog (above); "similar sign" -> "same sign". Hamiltonian, T=19.7, wake 625 m^2/s and 2.0 m/s recomputed OK.
9. CLARIFIED: water density stated, cavitation condition made explicit. Numbers recomputed OK.
10. FIXED constant 0.1139->0.1138. e^x=1+2x root 1.2564, ratios 1.40 and 0.80, examples recomputed OK.
11. FIXED constant; Burgers solution verified by substitution, numbers OK.
12. OK (dispersion relation re-derived, 0.19 DU/delta_w, example numbers OK). Roll-up times (t=7, 10) from the existing figure, not recomputed.
13. FIXED: Widnall/turbulent-transition threshold now flagged "from memory". Kelvin formula numbers (2.7 m/s, 3.9e-3, 0.012) OK.
14. GLOSS+1 (Hopf bifurcation). Karman h/a=0.2806, V=0.354 G/a, f values recomputed OK. St ranges beyond 3e5 flagged by "Roshko; Achenbach" as in text (from memory).
15. OK (Tacoma 19 m/s, 0.2 Hz, numbers recomputed). Scruton ranges are rules of thumb.
16. CLARIFIED: pathline particle release stated. Pathline/streamline amplitudes recomputed OK.
17. OK (half-body numbers, table of potentials).
18. OK (Cp, stagnation, g=1 merge; experimental values typical).
19. OK (CD example 7.2 N/m, golf ball Re 2e5, induced drag formula).
20. GLOSS+1 (Kutta condition). Blasius algebra re-derived; 24.7 m^2/s, 1.81 kN/m, 19.3 m^2/s OK.
21. FIXED thickness wording (above). Gamma=-3.17, CL=1.57, a=1.1045, chord 4.034 recomputed.
22. GLOSS+1 (non-uniform validity); stall CLmax flagged "from memory". r_LE=1.1019 t^2, CL values OK.
23. OK (added-mass numbers, Morison 2.0 kN/m each, KC=20). Lamb section numbers not verified.
24. OK (0.80 m/s, 3.2 m/s, ground-effect 0.72).
25. FIXED wording (above). Q=det A in 2D, tr(S^2+Omega^2)=-2Q verified; Q=40 at centre recomputed.
26. OK (Thom's formula sign, 1.11 rad/s, 5.7 s, 8.33 s^-1, resolution numbers).
27. FIXED (above).
28. OK (Crocco, all examples recomputed). Batchelor section number (5.4) not verified.
29. OK (explicit pressure integral re-derived; 20.4 m^2/s, 1.0 m/s, 4810 kg/s).
30. OK (dispersion derivation, 1.71 cm, 0.231 m/s, swell 225 m, tsunami 198 m/s, 11 h recomputed). Lamb section number not verified.
31. OK (c_g values, 106 kW/m, 1200 km).
32. OK (Rankine/Lamb-Oseen circulation, 298 m^2/s).
33. FIXED (above). Glauert integral, D_i, C_Di, examples recomputed; efficiencies 0.94, 0.98, 0.87 reproduced by a Fourier lifting-line solve (0.940, 0.984, 0.869).
34. OK (Blasius force and moment coefficients re-derived; flat-plate moment -pi/4 rho U^2 l^2 sin cos, 205 N m/m). The "5 digits" numerical check claimed in the text was not rerun.
35. OK (gradient wind, 56 hPa, 28.7 + 3.5 hPa recomputed).
36. OK (Rayleigh and Fjortoft derivation, neutral mode sech y, 71 mm, 26 ms). omega_i max 0.1897 at 0.4446 is the literature value.
37. GLOSS+1 (Lagrangian velocity). Drift derivation, 1.46 cm/s, 1.11, 0.63, 2.9 cm/s recomputed.
38. OK (CD(80)=0.89, CD(120)=0.69, forces).
39. FIXED caveat (above). Numbers and 2.55 m distance recomputed.
40. OK (table of c_g and H reproduced; breaking depth 4.4 m).

## Added
- `\providecommand{\glossa}[2]{#1}` after the keybox (line 11).
- 6 glosses (Q2, Q3, Q14, Q20, Q22, Q37). No new figures (existing figures suffice; none needed).
- Blank-line separation was already present between bold paragraphs in this range.
