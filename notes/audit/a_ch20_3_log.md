# a_ch20_3 log (ch20, questions 101-150, 20241011#26 .. 20241027#13)
Numerics rechecked with numpy/scipy (Borel-Cantelli sums and simulation, binomial entropy, mutual informations, SLLN bound, mean free path, rotation average, logistic orbit, walk atom counts, Pareto sim).
## Substantive errors
- 147 (27#10): sigma(X_5) said to have 7 atoms; only 4 states (-3,-1,1,3) are reachable at time 5 (parity). F_5 has 26 atoms (enumerated). Also trivial event X_0=0 replaced. FIXED.
- 149 (27#12): sigma(|S_1|..|S_n|) claimed 2^(n-1) atoms; true counts 1,2,3,6,10 (sign forgotten after each return to 0). FIXED.
- 110 (18... 20241012#15): Pareto simulation numbers (3.003, 1192) not reproducible; replaced with rerun (2.98, 389) and noted run-to-run variability. FIXED.
## Per question (order index: id)
101 20241011#26 OK
102 20241012#1 OK (sums 0.20/1.56/33.6, exceedances 0/1 at n=25/31 last 882360 reproduced)
103 20241012#3 OK
104 20241012#4 OK (H=2.33 bits verified)
105 20241012#5 OK
106 20241012#6 OK (I=0.123 bit verified)
107 20241012#8 OK
108 20241012#9 CLARIFIED (liminf probability argument)
109 20241012#13 OK (1862.5, 0.186, 0.0352 verified)
110 20241012#15 FIXED (Pareto sim numbers)
111 20241013#1 OK (all partial sums verified)
112 20241013#2 OK
113 20241013#3 OK
114 20241013#4 OK
115 20241013#6 OK (0.766, 0.531 verified)
116 20241017#1 OK (n=2.5e25 verified; lambda formula gives 66 nm as stated)
117 20241017#3 OK (I=0.320 bit verified)
118 20241017#6 OK
119 20241017#7 OK
120 20241017#9 OK
121 20241018#3 OK
122 20241018#4 OK
123 20241018#6 OK
124 20241018#10 OK (-0.275 bit verified)
125 20241018#26 OK
126 20241019#11 CLARIFIED (Cramer-Wold notation, vector Z_N) + GLOSS+1; eigenvalues/axes verified
127 20241019#12 OK
128 20241019#32 FIXED (IQR theory value 0.0095 not equal 0.0093 simulated)
129 20241020#8 OK (0.278, 0.737 verified)
130 20241020#12 OK
131 20241020#13 CLARIFIED (joint density under Q); -0.467 verified
132 20241022#1 OK
133 20241022#2 OK
134 20241023#2 OK (0.2048/0.2049 verified)
135 20241023#3 OK
136 20241023#4 GLOSS+1 (Kolmogorov extension)
137 20241023#7 OK (4e-5 verified)
138 20241023#8 CLARIFIED (long-range dependence normalisation)
139 20241027#1 CLARIFIED (ergodic vs mixing wording)
140 20241027#2 CLARIFIED (Slutsky ergodic theorem; self-contained example)
141 20241027#3 CLARIFIED (removed "your statement")
142 20241027#4 OK
143 20241027#5 OK
144 20241027#6 OK (simulation numbers internally consistent)
145 20241027#7 OK
146 20241027#8 FLAGGED (Lorenz lambda_1: literature value quoted from memory, noted in text)
147 20241027#10 FIXED (see above)
148 20241027#11 CLARIFIED (coding H=1,T=0)
149 20241027#12 FIXED (see above)
150 20241027#13 OK
No figures added; no \gloss touched.
