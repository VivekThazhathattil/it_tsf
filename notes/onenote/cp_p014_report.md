# cp_p014 report (items P321..P355)
WROTE P321 -> ch01:cp-p321
WROTE P322 -> ch01:cp-p322
WROTE P323 -> ch01:cp-p323
WROTE P324 -> ch21:cp-p324
WROTE P325 -> ch21:cp-p325
WROTE P326 -> ch21:cp-p326
DUP P327 -> ch08:Assignment-3.7#325 (Huffman 20 questions; qa has no \label)
WROTE P328 -> ch02:cp-p328
WROTE P329 -> ch01:cp-p329
WROTE P330 -> ch01:cp-p330
WROTE P331 -> ch01:cp-p331
WROTE P332 -> ch01:cp-p332
WROTE P333 -> ch01:cp-p333
WROTE P334 -> ch21:cp-p334
WROTE P335 -> ch21:cp-p335
WROTE P336 -> ch21:cp-p336
WROTE P337 -> ch21:cp-p337
WROTE P338 -> ch01:cp-p338
WROTE P339 -> ch01:cp-p339
WROTE P340 -> ch01:cp-p340
WROTE P341 -> ch01:cp-p341
WROTE P342 -> ch01:cp-p342
WROTE P343 -> ch01:cp-p343
WROTE P344 -> ch01:cp-p344
WROTE P345 -> ch01:cp-p345
WROTE P346 -> ch21:cp-p346
WROTE P347 -> ch01:cp-p347
DUP P348 -> ch08:Assignment-3.8#326 (Shannon code, parts a and b; no \label)
DUP P349 -> ch08:Assignment-3.9#327 (dyadic distributions; no \label)
WROTE P350 -> ch01:cp-p350
WROTE P351 -> ch01:cp-p351
WROTE P352 -> ch01:cp-p352
WROTE P353 -> ch01:cp-p353
WROTE P354 -> ch21:cp-p354
WROTE P355 -> ch01:cp-p355
Counts: WROTE 32, DUP 3, SKIP 0. By chapter: ch01 22, ch02 1, ch21 9.
Corrections/caveats:
- Source answers existed only for P321-P325; P321 (L2<=L1 then L1<=L2) kept, P322 fine (D>=3), P323 rewritten with an explicit counting argument, P324 code kept (checked: L=2.02 binary, 1.34 ternary), P325 merges redone (same lengths (2,2,2,3,3)), optimality for the uniform source argued via the three full 5-leaf trees.
- P337(b): the garbled pmf was read as p_i = 0.9*0.1^(i-1) (geometric); optimal lengths l_i=i (unary).
- P354: the source text omitted the procedure; restated as "merge the two earliest signals, new availability max+1".
- P343(b) (infinite decoding delay for a complete non-prefix code): proved only for non-UD codes and for {0,01,11}; for general UD codes checked computationally (30 binary codes, lengths<=4, Kraft sum 1, all have a Sardinas-Patterson cycle; script cp_p014_sp_check.py), general proof not given and stated as such in the answer.
- P328 uses the stationary law (2/9,4/9,3/9): 4/3 bit = entropy rate. P352 mixing result 54/23 vs sequential 55/23 (Huffman, verified).
- Verification script: notes/onenote/cp_p014_verify.py (run with plain python; numpy needed).
