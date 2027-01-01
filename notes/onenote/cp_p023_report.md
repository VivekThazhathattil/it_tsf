# cp_p023 report (P542..P558)
WROTE P542 -> ch21:cp-p542
WROTE P543 -> ch21:cp-p543
WROTE P544 -> ch21:cp-p544
WROTE P545 -> ch21:cp-p545
WROTE P546 -> ch21:cp-p546
WROTE P547 -> ch16:cp-p547
DUP P548 -> ch16:more4-threemac (modulo-2 adder case; the multiplicative +-1 channel is the same channel after relabelling -1,1 as bits)
WROTE P549 -> ch16:cp-p549
WROTE P550 -> ch16:cp-p550
WROTE P551 -> ch16:cp-p551
WROTE P552 -> ch16:cp-p552
WROTE P553 -> ch16:cp-p553
DUP P554 -> ch17:sw-extremes (Y=g(X) region)
WROTE P555 -> ch17:cp-p555 (general p, r; existing ch17 questions use a fair X)
DUP P556 -> ch16:q-bc (max{P1,P2} <= P <= P1+P2 argument is its "dependence on marginals only" paragraph)
DUP P557 -> ch16:q-bc-converse (same chain of inequalities with U_i=(W2,Y1^{i-1}))
WROTE P558 -> ch16:cp-p558
Counts: WROTE 13, DUP 4, SKIP 0. Chapters: ch21 5, ch16 7, ch17 1.
Notes: source answers were empty; all solutions written fresh. P544 (a) parse checked by running LZ78 (8 phrases + leftover "1"); P546 table of R(D) and P552 best symmetric rate (~0.47) and P555/P558 numbers computed in notes/onenote/cp_p023_verify.py. P543 assumes length field ceil(log2 M) and a flag on each literal (k_min=3 either way). P557 and P556 could be argued to be fuller than the existing answers (P557 asks reasons for each step incl. R1 part and time-sharing), judged same task.
