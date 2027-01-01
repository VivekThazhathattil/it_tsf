# Batch a_ch08_2: ch08_problems1.tex, questions 39-75 (Assignment-5.3#341 ... JQ08#7)
All numerics recomputed (numpy/scipy): die Gibbs law, Chernoff point, Huffman tables, entropies, Poisson/binomial entropies, birthday E[T], shuffle enumeration n=3,5,7, exact binomial test, I(X;sign Y).

## Substantive errors
- Q62 (IQ08#2): the displayed sum for L used depths inconsistent with the listed Huffman depths (s=4 and s=10 terms swapped); total 119/36 was right. FIXED terms to match depths 5,4,4,3,3,3,3,3,3,4,5.
- Q69 (JQ08#1): the non-uniform birthday example said 2^{H_1/2}=4.5 is "the wrong yardstick" although exact E T=3.924 is closer to it than to 2.49. FIXED: exact value given, 4.5 declared coincidental, rigorous union-bound statement added.

## Per question
39 (5.3#341) OK. 40 (5.4#342) OK. 41 (5.5#343) OK numerics; GLOSS+1 (Sanov / conditional limit theorem). 42 (5.6#344) OK. 43 (5.7#345) OK. 44 (5.8#346) OK. 45 (6.1#347) OK. 46 (6.10#356) OK (Chernoff point 0.489, 0.211 bit verified).
47 (4.9#337) CLARIFIED: meaning of the dot-equal symbol, common log base, binary entropy h defined.
48 (6.2#348) OK. 49 (6.3#349) CLARIFIED (stray "table", XOR explained, other sign convention of co-information also refuted); GLOSS+1 (explaining away).
50 (6.4#350) OK. 51 (6.5#351) OK. 52 (6.6#352) OK. 53 (6.7#353) OK.
54 (7.1#357) OK numerics/derivation; GLOSS+1 (union bound). 55 (7.2#358) OK; GLOSS+1 (expurgation).
56 (LEC-p5#11) OK. 57 (LEC-p5#12) OK. 58 (LEC-p6#11) OK. 59 (LEC-p9#1) OK. 60 (LEC-p9#5) OK (exhaustive search, 13.2-bit prefactor verified).
61 (IQ08#1) OK (table verified). 62 (IQ08#2) FIXED + GLOSS+1 (Huffman tree). 63 (IQ08#3) OK numerics (2.214, 1.147 verified); GLOSS+1 (stationary law).
64 (IQ08#4) OK (Poisson(3) H=2.787 bit verified). 65 (IQ08#5) OK; GLOSS+1 (Kelly criterion). 66 (IQ08#6) OK (I=0.0595 bit, 2.33 bit verified).
67 (IQ08#7) CLARIFIED (q_i and z_c defined); GLOSS+1 (power); exact binomial n=15500 verified. 68 (IQ08#8) OK (0.539 bit verified).
69 (JQ08#1) FIXED (see above). 70 (JQ08#2) OK (entropies verified). 71 (JQ08#3) OK; GLOSS+1 (total variation). 72 (JQ08#4) OK (Pelc 25 is from literature, already flagged as not re-derived).
73 (JQ08#5) OK. 74 (JQ08#6) CLARIFIED (part (a) sentence; 13.511e6 bit verified). 75 (JQ08#7) CLARIFIED (existence of all orders now justified by Fisher-Yates tapes; enumeration numbers verified).
No figures added.
