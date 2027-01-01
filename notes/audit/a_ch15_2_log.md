# a_ch15_2 log (ch15, questions 45-88 = #283 ... more4-thermal)

Numerics recomputed with numpy/scipy (wall-model Newton + Reichardt table, grid-count table, digital-filter J and f0, von Karman predictability and rate-distortion table, modified-equation symbols, Peclet recursion, Ghosal ratio table, stretching errors, Burgers GCI table, stability limits, plate/aircraft counts, DES and SA constants, Falkner-Skan beta_sep, mixing-length stress crossing 10.5): all agree with the text except the items below.

## Substantive errors found and fixed
- Q71 (more-counts): the chain "C_f ~ Re^-1/5 => Re_tau ~ Re^9/10" ignored delta/x ~ Re_x^-1/5 (correct: Re_tau ~ Re_x^7/10). The final total exponent 9/5 is right (7/5 per delta^2 times 2/5 for the number of patches); rewritten. Also removed the inconsistency "steeper law for DNS" vs "exponent 2 for both" (the 37/14 law includes wall-normal points; flagged from memory).
- Q65 (#303 flame): "reaction zone thickness delta_L = D_th/s_L = 0.4 mm" was inconsistent (D_th/s_L is about 0.05 mm for methane-air; 0.4 mm is the thermal thickness, the reaction zone is thinner). Rewritten, flagged from memory.
- Q55 (#293): "T ~ 200 T_I is ~200 flow-through times" conflated integral time and flow-through time; relative-error formula clarified.
- Q74 (ghosal table): 4th order R=1 crossing 0.99 -> 0.97 (recomputed).

## Per question
45 (#283) CLARIFIED (L_r -> x_r undefined symbol; loop gain explained; rescaling-ratio statement softened, from memory) GLOSS+1
46 (#284) FIXED (claim "blows up" softened to damped/noise)
47 (#285) OK
48 (#286) CLARIFIED (core form of Sergent/Mathey flagged from memory)
49 (#287) OK (Cholesky example verified)
50 (#288) OK
51 (#289) CLARIFIED (St defined with D, f)
52 (#290) OK (all numbers recomputed)
53 (#291) GLOSS+1 (production = dissipation); numbers verified
54 (#292) OK
55 (#293) FIXED (see above)
56 (#294) GLOSS+1 (Corrsin scale)
57 (#295) CLARIFIED (wording about transport of wall shear); crossing 10.5 verified by recomputation
58 (#296) CLARIFIED ("O(1) errors" -> lowers order and can be large)
59 (#297) FIXED/CLARIFIED (total-saving statement and Re exponents, Choi and Moin from memory)
60 (#298) OK
61 (#299) OK
62 (#300) GLOSS+1 (Falkner-Skan); beta_sep = -0.1988 verified
63 (#301) OK (c_w1=3.24, C_s=0.094, 5000x verified)
64 (#302) OK (Newton example verified)
65 (#303) FIXED (see above)
66 more-skew OK
67 more-rk OK (all limits verified)
68 more-stagger GLOSS+1 (Lagrange multiplier), CLARIFIED (cross reference wording)
69 more-wallmodel CLARIFIED (40-65 percent); all table values reproduced
70 more-digfilt CLARIFIED (integral line made unambiguous)
71 more-counts FIXED (see above)
72 more2-alias OK
73 more2-disp OK
74 more2-ghosal FIXED (0.97), all table entries recomputed
75 more2-outflow OK
76 more2-gci OK (shock table reproduced for N=16..256)
77 more2-svv GLOSS+0 (not recomputed: SVV numerical test taken as stated)
78 more3-grids OK (all four table rows reproduced)
79 more3-inflow OK (J=2.1033, f0=118.9 Hz, Gaussian-filter numbers verified)
80 more3-matching CLARIFIED (resolved-fraction table flagged as quoted from earlier calculation, not recomputed)
81 more3-des OK
82 more3-inflowinfo GLOSS+1 (reverse water-filling); 0.072 and R(D) table reproduced
83 more3-acoustic OK
84 more4-modeq OK (viscosity symbols and numbers verified)
85 more4-peclet GLOSS+1 (cell Peclet number); r and minima verified
86 more4-stretch OK (errors reproduced)
87 more4-lesconv OK (not recomputed: LES-convergence table)
88 more4-thermal CLARIFIED (duplicate sentence), GLOSS+1 (equipartition)

Not recomputed (taken as stated): flame Fisher-KPP speeds, skew-symmetric N=48 blow-up times, alias test energies, SVV test errors, outflow reflection table, LES convergence table, truncated-Burgers equipartition run, resolved-fraction table (Q80).
Figures: none added (chapter already figure-rich). Glosses total: 9.
