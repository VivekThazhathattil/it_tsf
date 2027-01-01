# Audit log a_ch30_1: chapters/ch30_coherent_structures_wall_turbulence.tex, qa blocks 1-48

Numbers rechecked with numpy/scipy (Cess and van Driest mixing-length channel models, model profiles, quadrant Monte Carlo, friction laws, polymer MDR, spectra/correlation, OMP). \glossa provided once after the first \end{keybox} (already present when I re-read).

## Substantive errors / corrections (first)
- Q44 (exam, flat plate): the streak "frequency" was computed from the spanwise spacing (3.8 mm, 1.2 kHz); a probe sees the streamwise length (1000 wall units = 38 mm), so f = 4.4/0.038 = about 115 Hz. FIXED.
- Q45 (exam, pipe): bulk-velocity weighting written as 2y/R; the area weight is 2(1-y/R)/R. FIXED.
- Q5: eps_w^+ = 0.16 was presented as the full wall dissipation; 0.16 is only the streamwise (du/dy)^2 part (Q39 already said ">=0.16"). FIXED, softened (total about 0.17-0.2, quoted from memory). Also sign of P^+ formula (-<u'v'>) FIXED.
- Q10: table of U^+ at y^+=5, 30, 1000 off by 0.02-0.04 vs recomputation; replaced by recomputed values (Reichardt excess 0.63 not 0.65). FIXED.
- Q14: shear layer placed at the "forward end" of the packet; rewritten as the interface along the line of heads (hedged). FIXED.
- Q35: y^+P^+ at y^+=100 quoted 2.3; recomputation gives 2.0 (Re_tau=1000), 2.3 (5200). FIXED.
- Q38: table (a different mixing-length variant, not reproducible) has U_c^+-U_b^+ = 3.6 vs about 2.6 in DNS; caveat added; inconsistent "<=5 wall units" probe criterion changed to the 20 rule used elsewhere. FIXED.
- Q48: OMP success probabilities depend strongly on amplitude distribution; re-ran (Gaussian: 0.30, 0.58, 0.92, 0.97, 0.99 at m=20,24,32,40,48; +-1 amplitudes: 0.04 at 24, 0.28 at 32, 0.73 at 40, 0.90 at 48, 0.97 at 56). Text amended (m about 50-60). Figure left panel still shows the earlier run (not regenerated; not my figure).
- Q46: histogram MI 0.21 bits; my re-run 0.24 (other seed); softened to about 0.2. FIXED.
- Q32: St(Re=150)=0.183 (was 0.18); street spacing formula rewritten (0.8 U/f). FIXED.
- Q15: "of the order of half" for VLSM energy share softened to 40-50% quoted from memory. FIXED.
- Q29: Fanning vs Darcy factor stated. Q23: delta*, theta undefined: defined. Q25: Re_b undefined: defined. Q12: alpha undefined: defined.

## Verified OK (numbers recomputed)
Q1, Q2 (box area ratio 102), Q3 (lift-up 0.05 t^+), Q6, Q7 (quadrant table), Q8, Q9, Q11 (limits table), Q12, Q13 (A1[ln+5/2]), Q18, Q19, Q20 (FIK table and fractions with Cess model: U_b^+ 15.69/20.30, 0.27/0.43, 0.62/0.82), Q21 (friction tables, ship numbers), Q22, Q23, Q24, Q25, Q26, Q27, Q28, Q29 (MDR numbers), Q30, Q31, Q33, Q34, Q36 (not recomputed, synthetic), Q37 (table), Q40 (invariants, example), Q41 (13.0/15.0), Q42, Q43 (identity and near-wall check), Q47.

## Per question
1 CLARIFIED GLOSS+1 (wall units)
2 GLOSS+1 (periodic boundary conditions)
3 GLOSS+1 (transient growth)
4 FIXED (resolvent toy gain wording) GLOSS+2 (non-normal, critical layer)
5 FIXED (eps_w, sign of P) GLOSS+1 (production)
6 GLOSS+1 (pressure-strain)
7 CLARIFIED (share defined) GLOSS+1 (orthant probability)
8 GLOSS+1 (linear stochastic estimation)
9 GLOSS+2 (area proportional to variance, Taylor hypothesis)
10 FIXED (table) GLOSS+1 (buffer region)
11 CLARIFIED (limits attribution) GLOSS+2 (overlap argument, mesolayer)
12 CLARIFIED (alpha) GLOSS+1 (wall-attached eddies)
13 GLOSS+1 (Kolmogorov inertial range)
14 FIXED (shear-layer location) GLOSS+1 (uniform-momentum zones)
15 FIXED (VLSM share softened) GLOSS+1 (inactive motions)
16 CLARIFIED (R definition) GLOSS+1 (Hilbert envelope)
17 GLOSS+1 (scale separation)
18 GLOSS+1 (velocity defect)
19 GLOSS+1 (intermittent edge)
20 OK
21 GLOSS+1 (ITTC line)
22 GLOSS+1 (form drag)
23 CLARIFIED (delta*, theta, H) GLOSS+1 (displacement thickness)
24 GLOSS+1 (spectral methods)
25 CLARIFIED (Re_b)
26 GLOSS+1 (virtual origins)
27 CLARIFIED (sentence on pressure drop) GLOSS+1 (Stokes layer)
28 GLOSS+1 (closed-loop control)
29 CLARIFIED (Fanning/Darcy) GLOSS+1 (Weissenberg number)
30 CLARIFIED (omega_i = alpha c_i) GLOSS+1 (Rayleigh criterion)
31 GLOSS+1 (momentum thickness)
32 FIXED (St, spacing) GLOSS+1 (Hopf bifurcation)
33 OK
34 GLOSS+1 (eddy viscosity)
35 FIXED (y+P+ at 100) GLOSS+1 (Kolmogorov length)
36 GLOSS+1 (Clauser chart)
37 GLOSS+1 (Wiener-Khinchin)
38 FIXED (model caveat, probe criterion)
39 GLOSS+1 (pseudo-dissipation)
40 GLOSS+1 (realisability)
41 GLOSS+1 (ridge)
42 OK
43 GLOSS+1 (Lamb vector)
44 FIXED (streak frequency) GLOSS+1 (1/7 profile)
45 FIXED (weighting)
46 FIXED (MI value softened) GLOSS+1 (KL divergence)
47 CLARIFIED GLOSS+1 (shape factor)
48 FIXED (OMP numbers) GLOSS+1 (incoherent)

Figures: none added (existing figures sufficient). Totals: about 14 errors/inconsistencies fixed, 12 clarifications, 45 glosses, 0 figures.

## Left for the user
- Q38 table (mixing-length variant) and Q36 synthetic table not reproducible from the text; Q48 figure left panel predates the re-run numbers.
- Q5 (eps_w total about 0.17-0.2), Q15 (VLSM share), Q21 (ITTC description), Q11 (mesolayer description) are quoted from memory.
