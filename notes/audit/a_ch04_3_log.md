# a_ch04_3: ch04_channels_coding.tex, questions 101-150 (JQ04#3 ... notebook Q818)

All numerical claims recomputed (numpy/scipy: RS example, convolutional encoder, CRC-8 exhaustive tests, Hamming table, ARQ optimum, soft/hard BPSK table, Fano root, BA runs, channel capacities, exhaustive 4-word code search, joint-typicality counts). All were confirmed except as listed.

## Substantive errors / corrections (first)
- 112 (P367): `H(Y|X)=H(Z)=1` is false for a=0 (no noise, H(Z)=0); now stated for a!=0 with a=0 treated separately.
- 123 (P382): the best 4-word code with P_e=0.19 is not unique (e.g. {010,100,101,110} ties); text claimed "up to relabelling". Fixed.
- 142 (P560): fallback header remark was wrong (a fixed known header of ones/zeros cannot distinguish p2=1-p1 from p1). Replaced by the correct remark: use the same header of ones for both hypotheses; the fractions 1-p1 vs 1-p2 differ whenever p1!=p2, so p1+p2!=1 is only needed for the ones-versus-zeros header.
- 144 (Q719): "J jointly concave in (p,Q)" is false (p log Q is not jointly concave). Replaced by: concave in each argument, global optimality via concavity of I in p plus Kuhn-Tucker sufficiency.
- 136 (P395): numerical illustration "0.112<0.112" was vacuous/misleading; now gives correct values for n=10 (0.1116<0.1117, and k=14 gives 0.062). Also reworded the remark on dependence of events.

## Per question
101 GLOSS+2 (finite field, Vandermonde system); CLARIFIED (why q>=n). Numbers OK (1.86e-7 verified).
102 GLOSS+1 (trellis); CLARIFIED (bit numbering 1..14, K=3; verified metric 2 / 1111000 with 1-based numbering).
103 GLOSS+1 (weight enumerator); CLARIFIED (A_w, perfect code wording). All CRC counts and Hamming table verified.
104 OK (Monte-Carlo statements checked logically).
105 CLARIFIED (defined Q(x), E_s, E_b, N_0, phi); table verified to 3 decimals.
106 GLOSS+1 (peeling); CLARIFIED (ripple, degree 1). LT simulation re-run independently: same pattern, overhead numbers rough (kept, flagged as rough already).
107 FIG ch04_arq_frame (ch04:fig-audit-arq-frame); CLARIFIED (n includes header, ideal CRC, h_b defined). Numbers verified.
108 GLOSS+1 (syndromes); CLARIFIED (three errors give odd parity).
109 OK.
110 OK (Fano root 0.373, RHS at 0.3 = 1.72 verified).
111 OK (capacities 0.1798 / 0.1798 / 0.0237 verified).
112 FIXED (see above); CLARIFIED (overlap sentence).
113 CLARIFIED (numbers labelled).
114 OK.
115 OK.
116 OK (0.3113, 0.3219 verified).
117 OK.
118 GLOSS+1 (Kuhn-Tucker conditions); structure kept.
119 OK (0.5757 verified).
120 CLARIFIED (final remark about single-letter optimisation).
121 GLOSS+1 (jointly typical); CLARIFIED (x^n and y^n conditions). Numbers 0.830, 15275, 0.233 verified.
122 OK (0.028, 0.8155, 0.272 verified).
123 FIXED (non-unique optimal code). 0.19, 0.01425, 0.1426 verified.
124 OK (1.41 verified).
125 OK (6.736, 80.8, 86.4 verified).
126 OK.
127 OK (formula and 0.1770, 0.6182, q*=0.4 verified).
128 OK (min capacity 1 bit at {0,1,2}, max 2 verified by Blahut-Arimoto scan).
129 OK.
130 OK.
131 OK.
132 OK.
133 OK.
134 OK.
135 OK.
136 FIXED (numerics, wording).
137 OK (bounds re-derived).
138 FIG ch04_film_zchannel (ch04:fig-audit-film-zchannel). Numbers verified (0.5307 = log2 e / e).
139 OK.
140 OK.
141 OK (0.4282 verified).
142 FIXED (see above).
143 OK (0.4999 / 0.5001 verified).
144 FIXED + GLOSS+1 (alternating maximisation); BA run table verified.
145 OK.
146 OK (k=9,10,11; Pr=0.382 verified).
147 OK (log2|A|=147.19 verified).
148 OK.
149 OK (i_n values verified).
150 OK.
