# a_ch37_3 log: ch37 qa blocks 95-141 (AIQG#30 ... AQ2C#15)
Numbering by order: 95-126 = AIQG#30-61, 127-128 = AIQI#16-17, 129-139 = AIQJ#1-11, 140-141 = AQ2C#14-15.
## Substantive errors fixed
- 97 (G32): crawler timing (0.017 s vs 0.2 s, ~12x) is impossible with 8 workers (max 8x, ideal 25 ms); replaced by the bound and a note on timer resolution.
- 102 (G37): "632 093 distinct keys" is impossible for a stream over 10^5 keys; re-ran: ~6.5e4 distinct, Counter+nlargest ~0.05 s; m=100 overcount 1, smallest counter ~7030 (m=1000 values reproduced: 0, 457).
- 125 (G60): list shows 6 duplicates, text said seven and "crash after row 6"; fixed.
- 129 (J1): "here the 100 and 100 would merge" referred to non-existent equal amounts; reworded as an example.
- 130 (J2): claim that ceil(total/size) has off-by-one errors was wrong (floor and floor+1 do); fixed.
- 101 (G36): "orders 1 and 4" should be customers (query groups by customer).
- 98 (G33): samples listed as t=0..7 but only 7 samples (none at t=6); clarified.
## Per question
95 OK. 96 OK. 97 FIXED (above). 98 CLARIFIED. 99 OK. 100 OK. 101 FIXED. 102 FIXED + GLOSS+1 (lazy deletion). 103 OK. 104 OK. 105 OK. 106 OK. 107 OK.
108 OK. 109 CLARIFIED ((a*)*b not parsed by the DP). 110 OK. 111 GLOSS+1 (path compression). 112 OK. 113 OK. 114 OK (C(n)=2F_{n+1}-1, 635621 and 20899 digits checked).
115 OK. 116 OK (1004 comparisons checked). 117 OK. 118 OK. 119 OK. 120 CLARIFIED + GLOSS+1 (LSH); S-curve values recomputed (0.98/0.19/0.001 at J=0.58), note added that 1 of 15 at b=8 is a fluctuation; the experiment itself not re-run.
121 CLARIFIED (cluster count wording; pair labelling). 122 OK. 123 CLARIFIED. 124 GLOSS+1 (salting); 28.5% and 9.4x reproduced.
125 FIXED + GLOSS+1 (idempotence). 126 OK. 127 OK (23%, 24 heavy keys reproduced). 128 OK (1060 rows checked).
129 FIXED. 130 FIXED. 131 CLARIFIED (clock-offset wording; 0.31 = P(Z>0.5)). 132 GLOSS+1 (Laplace mechanism); sd 339, 34 checked.
133 OK. 134 OK (28 h checked). 135 OK. 136 OK. 137 OK. 138 OK (fib(80), 78 hits/81 misses checked). 139 OK (not run, flagged in text).
No figures added.
