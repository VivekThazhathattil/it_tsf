# a_ch19_1 log (ch19, questions 1-43)
Added `\providecommand{\glossa}` after the first keybox. Recomputed with numpy/scipy (scratchpad scripts).
## Substantive errors found and fixed
- Q6: CSIR capacity at snr=0.316 is 0.36 bit (text said 0.31).
- Q7: B=4 outage at 20 dB is 2.4e-7, not ~1e-8; exact values for B=1..4 added.
- Q10: "diversity removes the variance" was wrong (Jensen costs 0.16 bit); rewritten.
- Q20: "10 dB farther" for snr_E 3 -> 1 was about 5 dB; fixed.
- Q25: log log argument (levels K ~ log snr, bits log K) fixed; "16 coefficients in 8 symbols" reworded.
- Q32: Phi(-4.94) -> Phi(-4.93); muddled Rayleigh pitfall rewritten.
- Q36: outage probability does have a closed form; added and checked against table.
- Q42: rank-one limit eigenvalue was wrong (16|s|^2 with s one Rayleigh gain, 4.64 bit), fixed.
- Q43: "rises four times more slowly" -> faster.
- Q14/Q17: ZF M=10 8.7->8.3, MR 10.4->10.3; MIMO-BC ZF 4.4->4.2, DPC 17.7->17.8 (recomputed; the figure PNGs were not regenerated).
- Q1/Q2: coherence time constant 0.4 -> 0.423/f_D (2.3 ms, 45 ms, 220 blocks); level-crossing claim corrected.
- Q9: singular values squared are POD energies. Q13: caption gives exact BER values too. Q19/Q22/Q24/Q30/Q39: wording/precision fixes.
## Per question
1 FIXED+GLOSS2 | 2 FIXED+GLOSS1 | 3 CLARIFIED | 4 OK | 5 OK | 6 FIXED+GLOSS1 (limited-feedback law flagged from memory) | 7 FIXED | 8 CLARIFIED | 9 FIXED | 10 FIXED | 11 GLOSS1 | 12 CLARIFIED+GLOSS1 | 13 FIXED(caption) | 14 FIXED | 15 GLOSS1 | 16 OK | 17 FIXED | 18 GLOSS1 | 19 CLARIFIED | 20 FIXED | 21 OK | 22 FIXED+GLOSS1 | 23 OK (Z-channel numbers verified) | 24 FIXED | 25 FIXED | 26 OK (nu=1.229, band 0.455, C=3.76 verified) | 27 OK (3.37,3.54,3.70,3.747 verified) | 28 OK (numbers verified) | 29 OK | 30 CLARIFIED (remark (i) flagged from memory) | 31 OK | 32 FIXED | 33 OK | 34 FIXED (mud-pulse rate flagged; capacity 3.2, 1.9 verified) | 35 OK (table within MC noise) | 36 FIXED | 37 OK (table verified) | 38 OK (table verified) | 39 CLARIFIED | 40 OK | 41 OK (5.55/4.06) | 42 FIXED | 43 FIXED
No figures added (existing ones sufficient).
