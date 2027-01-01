# a_ch21_2 audit log: ch21_practical_codes.tex, questions 49-96 (1st qa of range: ch21:more4-rlc; last: ch21:cp-p539)

All numerics recomputed (numpy/scipy; Viterbi, BICM Monte Carlo, GF(256), rANS, puncturing search, brute-force checks) unless stated.

## Substantive errors (fixed)
- Q71 (IQ21#4, RAID-6): rebuild risk used 1.28e14 bits but said "4-disk group of 4 TB" (3 surviving disks = 9.6e13 bits, survival 0.38). Now a 5-disk group (16 TB = 1.28e14 bits, 0.28 as stated).
- Q76 (JQ21#5, ARQ): selective repeat with W<RTT: S ~ W(1-p)/RTT = 0.225 (sim 0.224), not "W/RTT=0.25"; text corrected.
- Q86 (P337): Shannon lengths of the geometric pmf were given as (1,4,8,...); correct is (1,4,7,11,14,...). Fixed; the n->infinity unary-optimality claim flagged as quoted from memory.
- Q61 (SECDED): "three to four orders" -> more than four (2.6e-9/6e-14 = 4e4).
- Q60: follow-up question was garbled ("Yes, bounded-distance"); rewritten.
- Q52: sentence on detection vs correction of weight-2 errors was wrong/confusing; rewritten (d=3 so weight-2 never a codeword).
- Q85 (P336 f): prefix-free proof of padding was muddled; rewritten.

## Per question
49 GLOSS+1 (rank over GF(2)); numbers verified (0.711...0.0309, 0.289).
50 GLOSS+1 (cap fraction); algebra of cap condition verified; numbers not recomputed (multi-precision values left as stated; trends consistent).
51 FIXED/CLARIFIED (asymmetry wording), GLOSS+1 (Gibbs); table of 16-bin Huffman numbers reproduced exactly.
52 FIXED (see above), GLOSS+1 (coset leaders); A_w, P_ud, failure numbers, Krawtchouk check verified.
53 CLARIFIED (the "6 dB remainder" sentence), GLOSS+1 (Gray labelling); BER formula, table of Eb/N0 and gaps reproduced.
54 GLOSS+1 (MDS); RS word-error and erasure numbers reproduced (also RS(255,239) curve).
55 GLOSS+1 (Nyquist rate); table and frame-error numbers verified.
56 OK; codewords, leaders (three weight-2 ties for syndrome 111), 0.96926/0.03277, info BER 0.0162 verified.
57 CLARIFIED (labelling defined: Gray 00,01,11,10; natural 00,01,10,11 per axis; equality condition), GLOSS+1 (LLR); table reproduced by Monte Carlo (200k symbols) within +-0.01.
58 GLOSS+1 (union bound); trellis series, bound values, 3.98 dB, 4.8 dB crossing verified; BER at 4 dB (6.2e-4 vs 6.1e-4) re-simulated.
59 FLAG (5K rule of thumb "from memory"); ratios in the table verified arithmetically, full-traceback BER re-simulated.
60 FIXED (follow-up); brute-force (e,f) decodability reproduced exactly.
61 FIXED (orders of magnitude); counts, binomials verified.
62 FLAG (FLAC factor "from memory"); arithmetic verified.
63 OK (macroblock counts verified).
64 OK.
65 OK (qualitative; the random-noise zlib/DCT experiment was not re-run, seed unknown; values plausible).
66 FLAG (2003 date "from memory"); 187:1 and 0.13 bit/pixel verified.
67 CLARIFIED (blank lines inserted), FLAG (list of schemes from memory); Hamming example and numbers verified.
68 OK; g(x), weight distribution sum 128, Hamming bound 15488 verified (minimal polynomials checked by expansion).
69 OK; intervals, 7.19 bit, 8-bit dyadic fit, Huffman 7 bits, entropy 1.157 verified.
70 CLARIFIED (what the 91 and 41 counts are); ISBN example, 41 swaps verified.
71 FIXED (disk count); GF(256) example P=FF, Q=3E and recovery of D1=13, D3=77 reproduced.
72 OK; variances 1.36 and 0.16, canonical codes verified.
73 OK; x=5933 (13 bits), decoding, 9.71 bit verified; the 2e4-symbol experiment not re-run.
74 FLAG (CRIME/BREACH named from memory); counting argument verified.
75 FLAG (standards from memory); d_free table 5,3,3,2 reproduced by exhaustive pattern search (rates 6/7, 7/8 also give 2).
76 FIXED; throughputs 0.056, 0.36, 0.123 verified.
77 OK; loss-probability table reproduced exactly.
78 CLARIFIED (equal-slope statement); slopes and costs verified.
79 OK (proof checked).
80 OK; Huffman merges, 2.02, 1.34, H=2.013, H3=1.270 verified.
81 OK.
82 GLOSS+1 (Kraft sum); answers verified.
83 OK; 51/21, 34/21, H=2.398, H3=1.513 verified.
84 OK.
85 FIXED (f proof wording); (a)-(e) verified.
86 FIXED (Shannon lengths); (a) 96/41, H=2.308, 1/0.9, h(0.1)/0.9 verified.
87 OK.
88 OK (exchange and reduction argument checked; example verified).
89 OK.
90 OK; 63/25, 34/25, H=2.493 verified.
91 OK.
92 OK.
93 OK; brute force over all 3^6 group assignments gives 138/69 = 2.0, as stated.
94 OK; 28/72, 6.72, 6.644 verified.
95 OK; all terms and dyadic interval verified.
96 OK; 25/54, interval, 4 certain bits verified.

Figures: none added (existing figures untouched). No new files.
Doubtful / left for the user: Q50 multi-precision exponent table and Q65, Q73 efficiency experiments not re-run; Q59 traceback table only spot-checked (full-traceback BER and ratios).
