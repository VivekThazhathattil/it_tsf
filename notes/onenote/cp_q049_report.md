# cp_q049 report (batch q049, Q958..Q982)
WROTE Q958 -> ch01:cp-q958
DUP Q960 -> ch21:huffman (same 0.4,0.2,0.2,0.1,0.1 example: L, H, redundancy)
WROTE Q959 -> ch21:cp-q959
WROTE Q961 -> ch21:cp-q961
WROTE Q962 -> ch01:cp-q962
WROTE Q963 -> ch21:cp-q963
WROTE Q964 -> ch21:cp-q964
WROTE Q965 -> ch21:cp-q965
DUP Q966 -> ch21:sfe (step-by-step SFE construction with example) and ch01:lec-p2-13
DUP Q967 -> ch01:lec-p2-13 (length rule, CDF role, why +1 digit suffices)
WROTE Q968 -> ch21:cp-q968
WROTE Q969 -> ch21:cp-q969
WROTE Q970 -> ch21:cp-q970
DUP Q971 -> ch01:lec-p2-13 (role of CDF/midpoint; proof is in ch21:cp-q968)
DUP Q972 -> ch21:cp-q969 (per-symbol bounds 1<=r_i<2 are in that answer)
WROTE Q973 -> ch21:cp-q973
DUP Q974 -> ch21:cp-q973 (identical to Q973)
WROTE Q975 -> ch21:cp-q975
WROTE Q976 -> ch21:cp-q976
WROTE Q977 -> ch01:cp-q977
WROTE Q978 -> ch21:cp-q978
DUP Q979 -> ch21:arith (idea of arithmetic coding vs Huffman)
DUP Q980 -> ch21:arith (step-by-step interval encoding; also IQ21#2, JQ01#2)
DUP Q981 -> ch21:arith / ch21:huffblock (integer-length loss, skewed sources)
DUP Q982 -> ch21:cp-q807 (AEP/source coding theorem justification of arithmetic coding)
Counts: WROTE 15 (ch01: 3, ch21: 12), DUP 10, SKIP 0.
Corrections: Q969 source says Shannon-Fano-Elias satisfies H<=L<H+1 in the question; correct is H+1<=L<H+2 (the source's H<=L<H+2 is true but loose; SFE length = Shannon length + 1 exactly). Q978 source calls SFE encoding O(l_i) arithmetic; since SFE is a fixed symbol code, a codeword table makes encoding O(1) as for Huffman, so the real difference is construction/numerics/decoding style, not asymptotics. Q976 source says uniform dyadic gives L=H+1 (correct) and r~2 for p=0.99 (r=1.985). Q970 source's "L_SFE>=L_Sh>=L_Huff typically" made exact (L_SFE=L_Sh+1).
Numbers verified in notes/onenote/cp_q049_verify.py (Shannon-Fano split computed for (0.35,0.17,0.17,0.16,0.15): lengths 2,2,2,3,3, L=2.31 vs Huffman 2.30; prefix-free check on 200 random pmfs).
Caveat: statements about Shannon-Fano having no strong guarantee and the names Faller-Gallager-Knuth/Vitter are from memory at a qualitative level only.
