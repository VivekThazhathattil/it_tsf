# Audit log a_ch07_1 (ch07, questions 1-36)
Numbers re-checked with numpy/scipy (capacity/regime values, E_b/N0 table, water-filling examples, Lloyd-Max tables, AR(1)+ISI example mu=2.0607/77%/0.620/0.562, reverse water-filling 251/298 bit/2.7%, 999/1197 bit/0.9%, BC/MAC numbers, Szego checks).

## Substantive errors / defects found (all fixed)
- Q34 (#300): the numbered justification list had labels (1),(2),(3) that did not match the step numbers (1)-(6) used in the chain of inequalities. Replaced by one paragraph with the correct step numbers.
- Q8 (#275): "price of that last 3 dB of energy saving" was wrong (from eta=1, 0 dB, to the limit is only 1.59 dB). Rewritten.
- Q35 (#302): counting picture claimed the ball has 2^50 points "exactly ~2^(47-50)" and then needed 2^50 balls; exact n=100 count is 2^47.2. Clarified (polynomial factor, rate unaffected).
- Q27 (#294): table entries iteration 5 corrected (-0.736->-0.735, 0.863->0.862).
- Q31 (#298): "Fano-type inequalities" for the converse, but the proof (Q34) uses no Fano; reworded.
- Q14 (#279): sentence "sigma^2=N0/2 per unit time reproduces C_inf" was dimensionally vague; rewritten with the explicit energy count.

## Per question
1 (#268) GLOSS+2 (orthonormal functions, Parseval); isometry phrase clarified.
2 (#269) CLARIFIED (the 1.53 dB shaping-loss remark, was "uncoded shaping").
3 (#270) OK
4 (#271) CLARIFIED (figure used here sits in Q6; pointer added)
5 (#272) OK
6 (#273) OK
7 (#274) OK
8 (#275) FIXED (3 dB sentence), GLOSS+1 (Landauer)
9 (#276) CLARIFIED (removed reference to "original notation of the notes")
10 (#277) OK
11 (#278) CLARIFIED (water-level notation), GLOSS+1 (sub-additivity)
12 (#281) GLOSS+1 (Slater's condition); missing paragraph break fixed
13 (#280) OK
14 (#279) FIXED/CLARIFIED (C_inf link)
15 (#290) OK
16 (#282) OK
17 (#283) OK
18 (#285) GLOSS+1 (Wiener--Khinchin)
19 (#284) OK
20 (#286) GLOSS+1 (spectral factorisation); pointer to Fig. fig-wfcont added
21 (#287) OK
22 (#288) OK
23 (#289) GLOSS+1 (Weierstrass); "eigenvalues are E(k) itself" softened to "values of the spectrum"; general-m step flagged as sketch
24 (#291) OK
25 (#292) OK
26 (#293) GLOSS+1 (log-concave)
27 (#294) FIXED (table)
28 (#295) OK
29 (#296) OK
30 (#297) OK
31 (#298) FIXED (Fano wording)
32 (#301) FIG ch07_audit_Sconvex (scripts/fig_audit_ch07_Sconvex.py, label ch07:fig-audit-Sconvex); CLARIFIED (inequality remark)
33 (#299) OK
34 (#300) FIXED (list labels), GLOSS+1 (Jensen)
35 (#302) FIXED/CLARIFIED (ball count; Gaussian "1.6-4 dB" -> 1.6 to ~4.4 dB; h defined), GLOSS+1 (jointly typical)
36 (#303) GLOSS+1 (superposition coding)

Totals: glosses 11 (+\providecommand{\glossa} added after the first keybox), figures 1, errors fixed 6.
## Left for the user
- Sub-sections after Q36's \end{qa} (Gaussian MAC in detail, butterfly, polar codes, finite blocklength) are outside any qa block and were not edited (numbers checked by eye only: MAC corners A,B, BSC V=0.891 look right).
- Brace count of the whole file is off by 3 outside the qa blocks (all qa blocks balanced); presumably pre-existing/benign macro text, not investigated.
- Q18/Q22 etc. still contain "the notes ..." remarks in corrnote boxes (author's design, left).
- Hirt--Massey/Gallager and Fleischer citations are from the existing text, not verified.
