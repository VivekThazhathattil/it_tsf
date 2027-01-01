# a_ch09_1 (ch09_problems_ii.tex, questions 1-26)
Added \providecommand{\glossa}[2]{#1} after the first keybox. Numerics re-checked (python): repetition code, quantised MI (0.269/0.274/0.440/0.633), saddle-point table (1.98/1.83/0.997, 0.486), fading with/without CSIR, train sum, Hamming/Z-channel/Gaussian entropies by hand.
## Substantive errors / inconsistencies
- Q12 (8.4): statement mixed nats (h=-int f ln f) with 2^{-n(h+-eps)}; set now defined with e^{-n(h+-eps)}.
- Q18 (8.10): "each doubling of rate costs 3 dB" wrong; correct: each extra bit/s/Hz of spectral efficiency costs ~3 dB.
- Q15 (8.7): "Plain-words picture" paragraph and the inequality display were inside the question argument braces; moved the display into the question and the picture out; defined D(W||Q|P) in the statement.
- Q14 (8.6): claim that a Gaussian-designed codebook "cannot do worse" for any noise softened (needs matched decoder; only mutual information is proved).
- Q21 (9.3): "gain stays near 0.21 bit at high SNR" corrected to 0.19-0.21 (computed), low-SNR value added.
- Q26 (9.8): Jensen step skipped the factor i^2>=1; made explicit.
## Per question
1 CLARIFIED (point-to-point wording), GLOSS+1 (Fano). 2 OK. 3 OK. 4 OK. 5 FIXED (Jacobsthal "doubles" -> ratio tends to 2). 6 OK. 7 OK. 8 OK.
9 FIXED (removed meta "original solution typo" remark; eps defined). 10 OK. 11 OK. 12 FIXED (nats), GLOSS+1 (rounded cubes). 13 OK. 14 FIXED (soften). 15 FIXED (structure). 16 FIXED (soften turbulence remark). 17 FIXED ("Feinstein-type" instead of unverified "dependence-testing" label). 18 FIXED (3 dB). 19 CLARIFIED (meta remark removed). 20 CLARIFIED (soften "bits through queues" attribution). 21 FIXED (numbers), GLOSS+1 (chain rule), CLARIFIED (CSIR). 22 OK. 23 CLARIFIED (meta remark removed). 24 OK. 25 OK. 26 FIXED (Jensen step).
No figures added (chapter already well illustrated).
