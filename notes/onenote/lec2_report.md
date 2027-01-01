# lec2 report (pages 4, 5, 6 = IT Exercises set-1, set-2, set-3; 86 images, all read)

Result: pages 4-6 reproduce Assignment-1, Assignment-2, Assignment-3 (every problem is already in ch08 as `Assignment-N\#k`). Only three new, more specific questions were written (diagnosis of errors in the pasted solutions); everything else is DUP.
New tags use k beyond the item count of the page (p5 has 10 problems, p6 has 10): LEC-p5\#11, LEC-p5\#12, LEC-p6\#11.

page | item | status
--- | --- | ---
4 | Q1 limsup/liminf exercises (imgs 01-06, 07, 08, 09, 10) | DUP Assignment-1.\#304 (ch08_problems1.tex, section "Limits, supremum/infimum and tail inequalities")
4 | Q2 Markov/Chebyshev/weak law, equality example (imgs 11-14) | DUP Assignment-1.2\#305
4 | Q3 piece of cake (img 15) | DUP Assignment-1.3\#306 (ch08:fig-cake)
4 | Q4 AEP and source coding (imgs 16-17) | DUP Assignment-1.4\#307
4 | Q5 typical set calculation (imgs 18-21) | DUP Assignment-1.5\#308
5 | Q1 min Q-weight theorem, handwritten proof (imgs 01-10) | DUP Assignment-2.1\#309
5 | Q2 log-sum inequality, statement + Jensen proof (imgs 11-13) | DUP Assignment-2.2\#310
5 | Q2 second ("without Jensen") proof, imgs 14-17 | WRITTEN ch08:lec-p5-11 (the proof is invalid; diagnosis and repair)
5 | Q3 derivative of binary entropy at 0 and 1 (imgs 18-20) | DUP Assignment-2.3\#311
5 | Q4 instantaneous codes are uniquely decodable (imgs 21-24) | DUP Assignment-2.4\#312
5 | Q5 H(X)=H(g(X)) for invertible g (imgs 25-28) | DUP Assignment-2.5\#313
5 | Q6 H(X given Y=y) can exceed H(X) (imgs 29-31) | DUP Assignment-2.6\#314 for the answer; the flawed "weighted average" argument of imgs 30-31 is WRITTEN ch08:lec-p5-12
5 | Q7 entropy of functions H(g(X)) <= H(X) (img 32) | DUP Assignment-2.7\#315
5 | Q8 zero conditional entropy (imgs 33-34) | DUP Assignment-2.8\#316
5 | Q9 entropy of a sum (imgs 35-36) | DUP Assignment-2.9\#317
5 | Q10 infinite entropy (img 37) | DUP Assignment-2.10\#318
6 | Q1 Cesaro mean (imgs 01-03) | DUP Assignment-3.1\#319 (the pasted proof is only a sketch and the sign of b_n for odd n is -1/n; the book's proof is complete)
6 | Q2 Fekete's lemma (imgs 04-06) | DUP Assignment-3.2\#320
6 | Q3 time's arrow (imgs 07-10) | DUP Assignment-3.3\#321 / 4.8\#336; the invalid index-shift step of imgs 09-10 and a non-reversible example are WRITTEN ch08:lec-p6-11 (figure ch08_lec_arrow)
6 | Q4 pairwise independence (imgs 11-14) | DUP Assignment-3.4\#322
6 | Q5 functions of a stochastic process (img 15) | DUP Assignment-3.5\#323
6 | Q6 Markov chain transitions (imgs 16-19) | DUP Assignment-3.6\#324
6 | Q7 Huffman 20 questions (imgs 20-21) | DUP Assignment-3.7\#325
6 | Q8 Shannon code (imgs 22-23) | DUP Assignment-3.8\#326
6 | Q9 optimal codes for dyadic distributions (imgs 24-25) | DUP Assignment-3.9\#327
6 | Q10 mismatched code, excess length (imgs 26-28) | DUP Assignment-3.10\#328 (the handwritten claim "if P^n and Q^n converge the excess is 1, if they diverge it is infinite" is wrong; the book's per-letter result H+D+O(1/n) is correct)

Unreadable: none. Every image belongs to one of the items above (statement, pasted solution, handwritten solution or table).
Figures: scripts/fig_lec2_arrow.py -> figures/ch08_lec_arrow.pdf (viewed at 70 dpi, nothing clipped), used in ch08:lec-p6-11 as ch08:fig-lec-arrow.
Verification: log-sum identity sum a log(a/b) = A log(A/B) + A D(w||v) checked on random vectors; the time-arrow example entropies (0.46900 bit for n=1..4, both directions) computed by exhaustive enumeration in the figure script.
Self-check of lec2.tex: 3 qa blocks (begin/end balanced), braces balanced, labels unique (ch08:lec-p5-11, ch08:lec-p5-12, ch08:lec-p6-11, ch08:fig-lec-arrow), figure file exists and is used; no \qref/\cref used.
