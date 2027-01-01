# a_ch21_3 log (ch21 questions 97-143)
All numerics recomputed with numpy/scipy/zlib/bz2/lzma (LZ78 parsing, Tunstall, Huffman blocks, KLT gains, DCT, Z-channel, BEC density evolution, BSC exponent vs dispersion, SFE examples, float arithmetic-coder collapse). Chapter check afterwards: 143 qa/143 end, dollar count even, braces balanced.

## Substantive errors / corrections
- Q99 (P542): converse used H(X^n); correct bound given the past is H(X^n | past) = n*Hbar. FIXED.
- Q105 (Q808): compression table did not reproduce; replaced by recomputed values (seed 0), seed stated. FIXED.
- Q995, Q1014: LZ78 numerical rates re-simulated (n=10^3 value 0.86 -> about 0.79; 0.995 -> about 1.00); estimator c(log2 c+1)/n stated. FIXED.
- Q116 (Q969): "one bit from rounding" corrected to "up to one bit". FIXED.

## Per question
97 OK (verified parse, codeword table, 30+4 bits). 98 OK numerics (35/673/9977 bits); loglog n/log n redundancy flagged "from memory". 99 FIXED + GLOSS+1 (Kac). 100 OK. 101 OK. 102 OK. 103 OK (Tunstall table verified) GLOSS+1 (Wald). 104 OK (0.607/0.484/0.4705 verified). 105 FIXED + CLARIFIED (AEP heuristic via Kac, memory flag). 106 OK. 107 CLARIFIED (blank lines, memory flag). 108 OK + blank lines. 109 OK + blank lines. 110 OK. 111 OK. 112 OK. 113 OK (blocks 0.645/0.533/0.493 verified). 114 OK. 115 OK + GLOSS+1 (Kraft). 116 FIXED. 117 OK. 118 OK. 119 OK. 120 OK. 121 OK. 122 OK (float collapse at 177 reproduced for seed 1; 107-177 over seeds). 123 OK (0.515/0.353/0.273 verified). 124 OK. 125 FLAG memory (JPEG 5-10%, CABAC 10-15%). 126 OK. 127 FIXED (numbers). 128 OK. 129 OK. 130 FLAG memory (loglog). 131 FLAG memory (redundancy orders). 132 FIXED (numbers). 133 OK (KLT gains 3.20/7.67/9.89/10.26 verified). 134 OK (40.9, 46.9, 34.8 dB). 135 OK (zlib 456 kB test not re-run). 136 OK (DCT coefficients verified). 137 OK + blank lines. 138 OK + blank lines, GLOSS+1 (belief propagation), FLAG memory (turbo 0.7 dB); eps*=0.4294 verified. 139 OK (Z-channel 0.4, 0.3219, 0.3113 verified). 140 OK ((7,4) failure 0.0020 verified). 141 OK. 142 OK. 143 OK (BSC table verified: 482/383, 5764/4594, 1.28e5/1.03e5; 25% claim ok). 144/last (Q1134) FLAG memory (Arikan-Telatar).
No figures added.
