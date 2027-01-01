# a_ch16_1: ch16, questions 1-47 (audit log)

All numerics recomputed with numpy/scipy (scratchpad scripts); duality (Q30) code reproduced (max deviation 1.9e-4).

## Substantive errors found and fixed
- Q28 (Marton): bin-size condition was stated for the total codebook rates (`R~1+R~2 > I(U1;U2)`); correct covering condition is on the bin sizes `(R~1-R1)+(R~2-R2) > I(U1;U2)`. Idea paragraph rewritten.
- Q33: chain rule quoted for the wrong order (`I(X2;Y)+I(X1;Y|X2)` for order 1->2); fixed. "Common mistake" sentence about strongest-first SIC was muddled; rewritten.
- Q19: "iff H(S1,S2) <= sum capacity" was wrong (only a necessary condition); fixed. Added the clarification why 1.585 > 1.5 is no contradiction (correlated inputs).
- Q44 (exam MAC): the point (1,1) lies on the horizontal edge R2=1, not "vertical"; fixed. Added note that the 0.667 time-division value is without power boost (with boost 0.843; superposition still 19 percent better).
- Q32: Cover-Thomas network information theory is Chapter 15 only (Ch. 14 is Kolmogorov complexity); fixed and flagged from memory.
- Q11: rate splitting text implied K+1 virtual users for any K; corrected (2 users: 3 virtual users; general 2K-1, flagged from memory) and gave the actual argument.
- Q10: Rezaeian-Grant 2004 computes the sum capacity, not weighted sum rates; fixed/flagged. `h` in Python code gave NaN at p=0,1; replaced by xlogy form.
- Q6: "the strong signal that is decoded second" was wrong for order 1->2 (user 2, the weaker, is decoded second); fixed.
- Q13: last paragraph contradicted itself (weak-first argument vs. small-signal argument); rewritten correctly.
- Q41: treat-as-noise total power 30.6N should be 30.8N (0.9686/0.0314); fixed.
- Q37: S2 maximiser G=1.62 (was 1.61), S3 maximiser G=2.27 (was 2.28); the quoted ALOHA simulation value 0.376 could not be reproduced (my run 0.372; sampling error 0.003), reworded.
- Q25: EPI step mixed nats/bits; clarified.
- Q15: K=30 sum rate 4.12 (was 4.11). Q16: 1.777 (was 1.776). Q47: "more than 2.3 times" -> "about 2.3 times" (0.840/0.368 = 2.28).

## Flagged "from memory" (cannot verify here)
Q10 Rezaeian-Grant scope; Q11 2K-1 virtual users (Grant et al.); Q17 Willems tightness; Q21 attribution Bergmans (achievability) / Gallager (converse); Q26 BSC/BEC thresholds (2p, 4p(1-p), h(p), El Gamal-Kim/Nair; arithmetic checked, derivation not); Q32 Cover-Thomas chapter number.

## Per question
1 OK. 2 OK. 3 CLARIFIED (max H(Y)=1.5 confirmed by grid scan). 4 OK. 5 GLOSS+1 (cut-set bound). 6 FIXED (see above). 7 OK (gated example verified). 8 OK. 9 OK (converse chain checked). 10 FIXED (reference scope, code NaN), caption CLARIFIED. 11 FIXED, GLOSS+1 (polymatroid), FIG ch16_ratesplit (fig-audit-ratesplit); all six K=3 corner points recomputed OK. 12 CLARIFIED (interpretation paragraph). 13 FIXED. 14 OK (3.336/2.309/1.03/69 percent verified). 15 FIXED (4.12), GLOSS+1 (degree of freedom). 16 FIXED (1.777), GLOSS+1 (Jensen); 1.453, 0.967 verified. 17 FIXED/CLARIFIED (cut-set remark), GLOSS+1 (block-Markov). 18 OK (rho*=0.7116, 1.285 verified). 19 FIXED. 20 OK. 21 FIXED (attribution, from memory). 22 OK (table verified). 23 OK. 24 OK (all numbers verified). 25 CLARIFIED (nats/bits), GLOSS+1 (EPI). 26 CLARIFIED (from-memory flag, closing remark). 27 OK (numbers verified). 28 FIXED, GLOSS+1 (dirty-paper coding). 29 OK (duality numbers verified). 30 OK (2e-4 verified). 31 OK. 32 FIXED (reference). 33 FIXED. 34 OK. 35 OK (BEC/BSC numbers verified). 36 OK. 37 FIXED. 38 OK (2.907, 3.659, 4.399, 5.131, 5.686 verified). 39 OK. 40 OK (4.73, 6.22, 6.24 and converged powers verified). 41 FIXED (30.8N). 42 OK. 43 OK (Monte Carlo numbers verified). 44 FIXED. 45 OK. 46 OK (K=114, 32, 18, 0.394, 1.428 verified). 47 FIXED (2.3x wording, throughput units).

Added `\providecommand{\glossa}[2]{#1}` after the first `\end{keybox}` (no `\gloss` providecommand exists in this chapter).
Figure: figures/ch16_ratesplit.pdf from scripts/fig_audit_ch16_ratesplit.py (new file, no existing figure overwritten).
