# a_ch34_2 log: ch34, qa blocks 50-98 (PS#M19 .. ML27#1)
## Substantive errors (fixed)
- 50 PS#M19: uniform attention gives (n-1)/2n = 46% (not 50%) of weight on future tokens.
- 52 PS#M20: 3D field 256^3 in 8^3 patches gives 32768 tokens (1.1e9 scores), not 2e5 (4e10).
- 57 PS#M26: the example sentence has 11 words -> 38 ordered pairs (34 is for 10 words).
- 62 PS#G6: layer norm of a 2-vector gives (1,-1) for all three tokens, not (0.826,-0.826); pre-norm arrangement stated.
- 73 PS#G21: truncated-SVD errors recomputed: 0.97, 0.79, 0.61, 0.33 (text had 0.80, 0.62); flagged as one random draw.
## Per question (order of \begin{qa})
50 FIXED, GLOSS+1 (cross-entropy); 51 CLARIFIED (window = w keys per query); 52 FIXED; 53 OK; 54 OK (softmax-backward formulas rederived);
55 OK; 56 OK (JS value -log4, D*=0.9 checked), GLOSS+1 (Jensen-Shannon); 57 FIXED; 58 OK (bigram counts checked); 59 OK (10^8, 4.2e22 checked);
60 OK (196, 256, 768, 25600 checked); 61 OK; 62 FIXED (recomputed whole pipeline: A, AV, probabilities OK); 63 OK (recomputed);
64 OK (all gradients recomputed); 65 GLOSS+1 (rank collapse); 66 OK (38,597,376); 67 OK; 68 OK (BPE merges and lowest segmentation traced);
69 OK; 70 OK; 71 OK (1.9e12, 19200); 72 OK (two-token example checked); 73 FIXED; 74 OK (softmax and kernel values checked);
75 OK; 76 OK (noise std 0.084, 0.154 checked); 77 OK (alpha, eta, 0.98->0.82 checked); 78 OK, GLOSS+1 (bias correction); 79 OK (Reddi example rerun: Adam +0.9998, AMSGrad -0.9998; eps and decay numbers checked);
80 OK (rho table recomputed); 81 OK (kappa, eta, alpha recomputed), GLOSS+1 (condition number); 82 OK (RMSprop steps checked);
83 OK; 84 OK; 85 OK, GLOSS+1 (NTK); 86 OK; 87 OK, GLOSS+1 (reverse mode); 88 OK; 89 OK; 90 OK (1.056^1000 ~ 1e23), GLOSS+1 (von Neumann analysis);
91 OK; 92 OK; 93 OK; 94 CLARIFIED (Nu quoted at Pr=1); 95 OK (factor 96, exponent 1.65); 96 OK; 97 OK; 98 OK, GLOSS+1 (dimensional collapse).
Numerical claims of experiments marked "computed" by earlier authors (OP1-OP4 tables, ML22 tables, ML27) were not rerun; only recomputed items listed above.
No figures added. Added \providecommand{\glossa} (it was missing).
