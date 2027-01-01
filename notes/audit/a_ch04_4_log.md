# a_ch04_4 log (ch04, questions 151-198; Q820 ... PS8.8)
Numerics rechecked with numpy/scipy (BSC tables, Blahut-Arimoto, error exponents, normal approximation, Markov noise entropy rate, Z-channel, clipping power, simulation of random codebook).

## Substantive errors / fixes
- 193 (PS7.1): the strong-typical set as stated allowed pairs outside the support (P^n=0), contradicting the probability bounds; added "no pair with P(a,b)=0" to the question and notation.
- 176 (Q1078): converse stated with liminf R; corrected to limsup R_n <= C.
- 188 (Q1127): "factor of order 10^4" from R=0.3 to 0.7 is wrong (0.178/1.56e-4 ~ 1.1e3); corrected to 10^3.
- 162 (Q1051): "ten times below capacity" (0.053 vs 0.5) corrected to about nine; 0.165 bound now says it is the Fano bound at n=1000, R=0.6; LDPC 0.005 dB threshold flagged as quoted from memory.
- 152 (Q823): "loose by one order of magnitude" replaced by the computed factor 20-30 with the three asymptotic-bound values.
- 160 (Q1042): converse sentence "stays positive" made precise (tends to 1-C/R).
- 168 (Q1063): "What to remember" was vague/misleading; rewritten with the Z-channel numbers.
- 169, 171, 191: minor (log2 -> 1, packet-erasure redundancy 10% -> rate 0.9 / 11% extra, Stein's lemma stated precisely).

## Per question (by order)
151 GLOSS+1 (empirical joint distribution/type) | 152 FIXED, CLARIFIED, GLOSS+2 (false negative, channel dispersion) | 153 GLOSS+1 (converges in probability) | 154 GLOSS+1 (information density) | 155 OK | 156 OK | 157 OK | 158 CLARIFIED, GLOSS+1 (information-stable) | 159 GLOSS+1 (water-filling) | 160 FIXED, GLOSS+1 (Fano) | 161 OK | 162 FIXED | 163 GLOSS+1 (ML decoding); simulation rerun agrees (0.166, range 0.12-0.22) | 164 CLARIFIED (v), Q^{-1} defined, GLOSS+1 (normal approximation); values 0.24/0.41/0.47 confirmed | 165 OK | 166 OK | 167 OK | 168 CLARIFIED | 169 FIXED (minor) | 170 OK (BA 0.354 confirmed) | 171 CLARIFIED | 172 OK | 173 OK | 174 FIG bsc_Iq (ch04_audit_bsc_Iq, ch04:fig-audit-bsc-Iq) | 175 OK | 176 FIXED | 177 OK (Z-channel closed form checked for q=0.2,0.5,0.8) | 178 OK | 179 OK | 180 OK | 181 OK | 182 FIG bec_bsc_cap (ch04_audit_bec_bsc_cap) | 183 OK | 184 OK | 185 OK | 186 GLOSS+1 (strong converse) | 187 CLARIFIED (accent) | 188 FIXED (10^3), CLARIFIED (delta defined), FIG Er_bsc (ch04_audit_Er_bsc) | 189 CLARIFIED (BSC parameters) | 190 OK (Gaussian E_r values confirmed) | 191 CLARIFIED (Stein) | 192 OK (normal approx 0.26/0.42/0.47, clipping 34/19 dB confirmed) | 193 FIXED | 194 OK | 195 OK | 196 OK (numerics 0.38010,...,0.367891 confirmed) | 197 OK | 198 GLOSS+1 (Kuhn-Tucker); BA check 0.535/0.465, 0.4306 confirmed.

Totals: 13 glosses (glossa), 3 figures (scripts/fig_audit_ch04_{bsc_Iq,bec_bsc_cap,Er_bsc}.py), \glossa providecommand already present.
Doubtful / left: several answers (e.g. Q1049, Q1051, Q1057) lack blank lines between bold paragraphs (renders as one block); not changed.
