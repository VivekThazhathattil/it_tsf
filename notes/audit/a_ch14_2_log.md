# a_ch14_2 log: chapters/ch14_les_filtering_sgs.tex, questions 44-86 (ch14:more-commute ... ch14:iq-2)

Recomputed with numpy (scratchpad scripts, not kept in repo): Q46, Q48, Q50, Q61, Q64, Q69, Q71, Q81, and by hand Q44, 45, 47, 51, 52, 54, 56, 60, 62, 66, 67, 68, 72, 75, 77, 83, 85, 86.

## Substantive errors found (fixed)
- Q71 (more6-favre): the stated numbers did not reproduce. Recomputed: u~ and u-bar differ by up to 48% of u~ (at x~0.1 mm), not 32% at 0.25 mm; the plain-filter analogue of the stress peaks at 0.53 m2/s2, not 1.44. Favre values (0.58, 0.22) and the 48% mass-flux term were correct. Text rewritten; also the density profile was written ambiguously.
- Q58 (more3-optimal): "removes 98% of the error variance" going from rho=0.9 to 0.99 is wrong; 1-rho^2 falls from 0.19 to 0.02, i.e. 90%.
- Q46 (more-dynavg): fraction of negative averaged values was quoted as 0.03%; recomputed 0.12% (3.2 sigma). Fixed to 0.1%.
- Q50 (more2-filtavg): the wavenumber where G=1/2 was given as k*Delta=4.4; correct values are 4.1 (Gaussian) and 3.8 (top-hat).
- Q47 (more-delta): 2.14 -> 2.15 and 1.75 -> 1.76 (rounding of 10^(1/3) and of the rms ratio).
- Q66 (more4-filtshape): unit of Pi was written m^3/s^3, correct m^2/s^3. Also the spectrum normalisation (1/2 factor) made inconsistent with the budget formula; stated explicitly.
- Q55 (more2-apriori): "scale-similarity model diverges when used alone" was unsupported; softened to "insufficiently dissipative (literature, from memory)".

## Per question
44 more-commute: CLARIFIED (grad of Delta explained), GLOSS+1 (commutation error). Derivation and numbers checked (identity d_sigma G = sigma G_ss, 0.6% and 4% examples).
45 more-gradient: GLOSS+1 (backscatter); Taylor derivation, tr(S^3)/omega S omega formula, 0.0196/0.0200 and 0.111/0.125 checked; synthetic test re-run with another seed (corr 0.85/0.87/0.74, mean ratio 0.37/0.33/0.29): OK.
46 more-dynavg: FIXED (0.03% -> 0.1%), CLARIFIED (CLT sentence), GLOSS+1 (Germano identity). Cauchy results (0.379, 6.3%, 0.0127) reproduced.
47 more-delta: FIXED (rounding), CLARIFIED (argument on resolved scales, wall units defined). Scotti et al. already flagged from memory.
48 more-galilean: CLARIFIED (explicit statement that only R and tau are invariant; primes defined), GLOSS+1 (Galilean invariance). 2U(G2u - u) rms 0.49 reproduced.
49 more-scalar: GLOSS+1 (turbulent Prandtl number). All numbers (0.167 K m/s, 200 W/m2, 5.1 W/m2, 40x) checked.
50 more2-filtavg: FIXED (k Delta at G=1/2). Numbers 0.885/0.353/0.082/23% reproduced exactly.
51 more2-cs: OK (Lilly 0.173, formulas, internal consistency with Q74 table checked; model-spectrum table not recomputed, spectrum code not re-derived here).
52 more2-visc: CLARIFIED (one sentence). Formula, 0.444 prefactor, inertial-range row and worked example (eta=0.24 mm, nu_T/nu=14) checked; model-spectrum rows not recomputed.
53 more2-specvisc: GLOSS+1 (spectral eddy viscosity). Plateau formula both forms, Lilly 0.0194, fluxes 52%/26% checked. DNS table taken as given. Kraichnan prefactor flagged "from memory" already.
54 more2-ksgs: CLARIFIED (factor 1.3-1.6). Yoshizawa constants (0.094, 1.05) flagged from memory already; all algebra (0.101, 0.090, 0.93, 0.0300, 0.094) checked.
55 more2-apriori: FIXED (scale-similarity claim softened), CLARIFIED (a priori defined in the question). Table consistency (3x, C_s 0.100/0.104, 10-19%) checked.
56 more3-resolved: OK. -5/3 column, 1.05 coefficient, cell counts (168^3 = 4.7e6, 2850^3 = 2.3e10, ratio 4900) and cost ratio checked. Model-spectrum columns not recomputed.
57 more3-notreynolds: CLARIFIED (variance split notation u^2 = ubar^2 + tau; short answer reworded).
58 more3-negvisc: CLARIFIED (test-filter width formula, hat tau defined); removed unsupported "vortex pair merging" image. Burgers table taken as given (script data not rerun).
59 more3-infoloss: CLARIFIED (mode counting declared schematic: ignores reality condition and 3 components), GLOSS+1 (mutual information). Table fractions consistent with Q56 energies and Delta/eta column.
60 more3-optimal: FIXED (98% -> 90%). Bits for rho values and 28%/8% checked; Burgers force identity (C=1/24) checked.
61 more3-twomode: CLARIFIED (energy identity stated instead of reference to "previous question"). All numbers reproduced (mean 0.1215, min 0.060, max 0.243, <Pi>=0, half of points with Pi<0).
62 more4-tensor: CLARIFIED (typo, "four flows"), GLOSS+1 (deviatoric). All tensor algebra and table entries (0.0289, 0.231, 1.20, +-0.50) checked.
63 more4-sgsdiss: GLOSS+1 (zeroth law), CLARIFIED (spectrum normalisation in Q66 only). Budget check consistent with table.
64 more4-laminar: OK. Table (nu_T/nu at wall, U_c, U_b, losses) reproduced numerically to 3 digits.
65 more4-realiz: OK. Bound nu_T <= k/(3 s1) and the 4.3x example checked. Sharp-cutoff table not reproduced (domain scale ambiguous in the text); qualitative result (about 1/3 of points negative) reproduced.
66 more4-filtshape: FIXED (units, normalisation of E).
67 more5-helm: OK. Transfer functions, alpha = Delta/sqrt(24), kernels, 3.3e-15 vs 3.2e-3 checked. Germano 1986 citation known to me; not from the book.
68 more5-fdt: GLOSS+1 (Ornstein-Uhlenbeck). Algebra and 1% sampling error checked.
69 more5-leonard: CLARIFIED ("rms" = standard deviation; test filter described). All numbers reproduced (0.056, 0.108, 0.109, 0.0104, means 0.094/0/0.061/0.033, 0.037/0.050/0.015).
70 more5-piv: GLOSS+1 (interrogation window). Model spectrum flagged by the author as "a model of my choice"; table not recomputed.
71 more6-favre: FIXED (see above).
72 more6-abl: OK. All numbers recomputed by hand (eps 2.09e-3, eta 1.13 mm, k_sgs 0.080, |S| 0.089, nu_T 0.26, 0.7%, 140x).
73 more6-models: CLARIFIED (added "Which is best?" paragraph answering the question). Table not recomputed (DNS data not available here).
74 more6-cs: OK, consistent with Q51 table. Model spectrum not recomputed.
75 more6-iv-three: OK. Cost table recomputed from the stated assumptions (1.1e11, 3.4e15, 6.1e17 points; 9e18, 9e24, 9e27 flop; 2.9e13; ratios 3e5, 3e11, 3e14).
76 more6-iv-closure: OK (numbers from DNS taken as given).
77 comp-p2-52: OK.
78 comp-p2-61: CLARIFIED ("continuous linear operator"); 3-point-average gains 0.9992 and 0.70 checked.
79 comp-p2-63: OK.
80 comp-p2-64: GLOSS+1 (aliasing), cross-reference by \qref instead of "the question on the high-pass filter".
81 comp-p2-65: OK. 51% leakage reproduced (0.506).
82 comp-p2-68: FIG ch14_dirichlet (script scripts/fig_audit_ch14_dirichlet.py): Dirichlet kernel K=8, 32 and flat spectrum.
83 comp-p2-70: OK (gains and k Delta = 4.08 checked).
84 lec-p21-1: CLARIFIED (molecular part neglected only for not-too-small C_s, as the table shows). Slope -0.68 vs quoted -0.70 fitted: left as quoted.
85 iq-1: OK. Table recomputed from |S| tau_eta row (0.03, 0.12, 0.44, 1.4, 3.7, 9.4, 23); Pope constants already flagged from memory.
86 iq-2: CLARIFIED (sign convention), FIG ch14_sgsshare (script scripts/fig_audit_ch14_sgsshare.py). 0.17%, 1.1%, 4.3%, 17% checked.

## Not changed / doubtful (left for the user)
- Results from the author's own DNS/Burgers scripts (Q53, 55, 58, 60, 63, 65, 66, 73, 76, 84) and the "model spectrum of this book" tables (Q51, 52, 56, 59, 70, 74) could not be regenerated from the text; only their internal consistency was checked.
- Q59 absolute bit counts depend on a schematic mode counting (now declared as such).
- Facts recalled from memory and flagged in the text: Yoshizawa constants, Kraichnan plateau prefactor, Pr_T range, Scotti-Meneveau-Lilly anisotropy factor, a priori correlations in the literature, Pope model-spectrum constants, Germano (1986) differential filter, Langford and Moser (1999).
- Glosses added: 12 (44, 45, 46, 48, 49, 53, 59, 62, 63, 68, 70, 80). Figures: 2.
