# a_ch22_3 log (ch22, questions 93-138)
Substantive errors/inconsistencies fixed:
- Q96 (rp-conv-4): n=300 value 0.016 was a simulation fluctuation; exact chi-square value 0.014 (S^2: 0.015); other S^2 values updated to exact (0.673, 0.444, 0.157).
- Q130 (IQ22#8): collinearity standard errors 0.315/1.14 replaced by formula values 0.324/1.00; condition number 1.2 -> 1; 44 -> about 45.
- Q127 (IQ22#5): "roughly half the fixed-sample size" corrected to a third to a half (4-5 vs 9; simulated 5.6-6.5 vs 9).
- Q137 (IQ22#15): "zero-mean" contradicted use of sample mean; now unknown mean.
- Q125 (IQ22#3): Anderson-Darling 1% critical value 1.083 flagged as quoted from memory (given as about 1.1).
CLARIFIED: Q93 (D in bits/nats), Q111 (two-sided mean test), Q123 (max distribution step).
GLOSS+1: Q125 (probability integral transform), Q124 (winner's curse). Blank lines inserted: Q98, Q122.
OK (numbers recomputed with scipy/numpy): 94,95,97,98,99,100,101,102,103,104,105,106,107,108,109,110,112,113,114,115,116,117,118,119,120,121,122,123,124,126,128,129,131-136,138. Simulations in IQ22#10 and #13 reproduced (within MC error).
FIG: none.
