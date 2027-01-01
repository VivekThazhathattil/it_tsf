# Audit log a_ch28_1: ch28, questions 1-42 (order of \begin{qa}); \providecommand{\glossa} added after the keybox

## Substantive errors fixed (all recomputed with numpy/scipy)
- Q8 fanno: formula p/p* = M^-1 sqrt(T*/T) was inverted -> sqrt(T/T*); numbers wrong: M=0.5 p/p*=2.138 (was 2.164), T/T*=1.143 (was 1.171); M=2 p/p*=0.408 (was 0.463), p0/p0*=1.688 (was 0.794, evaluated with a wrong bracket).
- Q32 more-adjustment: sign of final along-front velocity v = (g/f)eta_x is negative (was +); text now says so (existing figure plots |v|; noted in text, figure file untouched).
- Q37 more2-characteristics: steady-flow bound sqrt(2 c_p T0) = c0 sqrt(2/(gamma-1)) = 2.24 c0 (was 3.16 c0).
- Q36 more-boussinesq: Rayleigh-Taylor at Atwood 0.5 had spikes/bubbles reversed (spikes faster, bubbles slower); flagged as quoted from memory.
- Q35 more-spinup: speed-up factor 2E^{-1/2} at E=1e-4 is 200 (was 100); example uses lidded-cup time 17.7 s, now stated (open cup 35 s).
- Q12 taylorproudman: "doubling U to a few cm/s" is inconsistent (U=1 mm/s); Ro~1 needs U~4 cm/s.
- Q11 rossby: eddy turnover time grows with l (text said decreases).
- Q41 gradientwind: hurricane f v = 2.5e-3 (was 2.6e-3).

## Per question
1 OK; GLOSS+1 (elliptic/hyperbolic)
2 OK; GLOSS+1 (total enthalpy)
3 OK; GLOSS+1 (choked)
4 OK (all nozzle numbers recomputed); GLOSS+1 (over-expanded)
5 CLARIFIED ("for gamma=1.4 or general gamma" -> general gamma); GLOSS+1 (Rankine-Hugoniot)
6 OK (beta, theta_max, weak/strong numbers verified)
7 OK (nu, M2, p2/p1, Cp, nu_max verified)
8 FIXED (see above)
9 OK
10 CLARIFIED (Pr != 1 form: linear coefficient (Tr-Tw)/Te, recovery temperature); GLOSS+1 (Morkovin)
11 FIXED (turnover time wording)
12 FIXED (U value)
13 OK; GLOSS+1 (Ekman suction)
14 OK
15 OK
16 OK
17 FIXED (grammar "reflect")
18 OK (TG growth rates recomputed: 0.189, 0.159, 0.126, 0.089, 0.047 verified)
19 OK
20 OK (Thorpe numbers 4.54-5.46, 3.76-6.24, 1.70, 1.09, 0.54 reproduced)
21 CLARIFIED ("comparable to molecular values" -> a few times the molecular diffusivity)
22 CLARIFIED (alpha profile wording); GLOSS+1 (entrainment hypothesis); MTT ODE check (3% at 10 m, 1.3% at 20 m) reproduced
23 OK (all settling numbers reproduced)
24 OK; GLOSS+1 (preferential concentration)
25 CLARIFIED (vorticity vs B analogy sentence); GLOSS+1 (Alfven's theorem)
26 OK
27 OK
28 OK (G, tau_w, Re_MR=179 verified)
29 OK (Virk table reproduced)
30 CLARIFIED (why characteristics are straight)
31 CLARIFIED ("slower to adjust" -> evolves slowly)
32 FIXED (sign of v), CLARIFIED (PV derivation wording)
33 OK
34 OK
35 FIXED
36 FIXED
37 FIXED; GLOSS+1 (Riemann invariant)
38 OK (Sod and 10:1 numbers reproduced)
39 CLARIFIED (sonic-boom overpressure statement was self-contradictory)
40 OK
41 FIXED
42 OK (all steps reproduced)

Totals: 8 errors fixed, 8 passages clarified, 11 glosses, 0 figures.
Doubtful/left: Q32 figure ch28_more_adjust plots +|v| (existing file not overwritten); Q36 RT statement and several literature constants (Dillon 0.8, regime thresholds, McEwan/Greenspan, Hide 1961) are from memory and unverified.
