# a_ch05_1 log: ch05 questions 1-40 (#167 ... #206)
Added `\providecommand{\glossa}[2]{#1}` after the first `\end{keybox}`. All numbers recomputed (numpy/scipy): binomial/typicality exponents, binary entropies, Costa rate, fading Jensen numbers, PAM powers, Q-function values, Shannon-Hartley examples.

## Substantive errors / corrections
- Q39 (#205): 10 MHz capacity was 1.36 Mbit/s, correct value is 1.375 -> 1.38 Mbit/s. FIXED.
- Cross-references: Q8 (#174) cited Q168 for "sphere-packing view" (that is Q167) FIXED; Q24 (#184) cited Q182 for "fair-coin source uncoded over BSC optimal" (that is shown in Q185) FIXED.
- Q19 (#188): "bounded away from 0 for all n" is only true for large n (bound (H-C-1/n)/log|V|). FIXED.
- Q25 (#191) table: capacity symbol C_CSI renamed C_CSI(TR) for consistency. FIXED.
- Q20 (#183): "at most kappa=0.595" -> "fewer than" (strict inequality in the theorem). FIXED.

## Per question
1 (#167) GLOSS+1 (Hamming distance). numbers OK (C(100,11)=2^47.0, 2^50.0).
2 (#170) GLOSS+1 (joint typicality). 1.3e-16 = 2^-52.8 OK.
3 (#168) OK (0.36, 0.375 verified).
4 (#169) GLOSS+1 (type). 0.188, 0.197 verified.
5 (#171) OK. 6 (#172) CLARIFIED (the switch from delta=0.1 to 0.11 in the biased-input example now stated). 0.429 verified.
7 (#173) GLOSS+1 (stop-and-wait ARQ). 8 (#174) FIXED cross-ref. 9 (#175) OK (H(Z)=1.357).
10 (#176) OK. 11 (#178) OK. 12 (#179) OK. 13 (#180) OK.
14 (#177) GLOSS+1 (conditional independence). 15 (#181) OK.
16 (#182) OK. 17 (#186) OK (0.37 verified). 18 (#187) OK (0.59 verified). 19 (#188) FIXED "large n" + ref to Q189.
20 (#183) FIXED strict inequality. 21 (#185) OK. 22 (#189) OK (0.19 verified; eta=(C-H)/3 correct).
23 (#190) GLOSS+1 (Markov's inequality). 24 (#184) FIXED ref; CLARIFIED fourth bullet (was vague); GLOSS+1 (cliff effect).
25 (#191) GLOSS+2 (pilots, Jensen); C_CSI symbol fixed. Numbers 0.519, 0.378, 0.141 verified.
26 (#192) OK. 27 (#193) OK. 28 (#194) OK (0.13 verified).
29 (#195) GLOSS+1 (random binning). Costa formula checked: R(0.5)=0.5, 0.063 for treating S as noise.
30 (#196) OK. 31 (#197) OK (0.134/0.067/0.10/2.0e-3, Q(3), Q(4.75) verified).
32 (#198) OK. 33 (#199) GLOSS+1 (Nyquist sampling theorem); 29.9 and 66.6 kbit/s verified.
34 (#200) GLOSS+1 (Gibbs inequality); entropies 2.047/1.943/1.792, shaping gap 0.2546 verified.
35 (#201) GLOSS+1 (Jensen, with numeric example 1.46 vs 1.73); 1.25/1.73, 2.58/3.33, water level verified.
36 (#202) OK. 37 (#203) OK. 38 (#204) OK (PAM numbers verified).
39 (#205) FIXED 1.36 -> 1.38 Mbit/s.
40 (#206) OK (P=45, 765, 16.5 dB, 28.8 dB verified).

No figures added (chapter already has figures for every geometric/numeric point in the range).
Left for user: Q39 quoted simulation values (e.g. 1250.1+-17.4 in Q7) were not re-run; the "see Q207 shaping gap" reference in Q34 points outside this range and was not verified.
