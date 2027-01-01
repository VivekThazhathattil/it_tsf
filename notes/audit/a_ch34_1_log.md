# Audit log a_ch34_1: ch34, qa blocks 1-49

Method: all numbers recomputed with numpy/scipy (UAT errors, momentum/GD/Adam iteration counts, positional-encoding dot products, ELBO identities and gradient-estimator variances, JS divergences, flow density/variance/Jacobian, Tweedie check, InfoNCE with optimal critic, IB numbers and slope, Prandtl f(1e6), swimmer value iteration V*=5.250 from scripts/fig34_rl.py conventions, BERT/GPT parameter counts); the rest checked by hand.

## Substantive errors / corrections
- Q39 (ps-m1): "embeddings add 23.8e6 for vocabulary 30522" was wrong for the word table alone (30522x768=23.4e6); 23.8e6 includes BERT-base position and segment tables. FIXED (both numbers now stated, cross-ref to ps-m16).
- Q28 (closure): "within 2%" for mean 3.80 vs 3.72 (2.2%) softened to "within about 2%".

## Per question
1 OK (XOR table, counts checked)
2 OK; GLOSS+1 (automatic differentiation)
3 OK (errors 0.211...0.0003 and slope reproduced)
4 OK (variance propagation, 2^-25, 5e-33 reproduced by hand)
5 OK (GD 0.98; Polyak 0.0331/0.669/0.818, 56 iterations and Adam 122 reproduced; GD "about 360" is 343 by simulation, left as an estimate)
6 OK (floor 0.0556, layer-norm example)
7 OK (4.3e9, 36864, 511 receptive field, 0.35 noise)
8 OK (f^k numbers)
9 OK; GLOSS+1 (softmax); 3-key example reproduced
10 OK (rotation, d=64 dot products 23.50 at k=5, 0.658 at k=10)
11 OK (12nd^2+2n^2d, n*=6d, 8.6/25.8 GMAC)
12 OK (PCA/AE numbers taken from script output, 1727x ratio consistent)
13 OK; GLOSS+1 (reparameterisation); ELBO -1.8717, -3.8224, -2.8777, KL 1.951 / 1.006 reproduced; std of reparam estimator is exactly s/0.5=1.8 (text 1.83 is a finite-sample value)
14 OK (JS/ln2 0.486, 0.913, 0.994 at mu=3, 0.9999 at 4)
15 OK (mass 0.9995, peaks 0.203 at +-2.32, trough 0.0997, variance 4.62, det 1.3528)
16 OK; GLOSS+1 (score); Tweedie 1.9094 reproduced
17 OK; GLOSS+1 (perplexity); 1.4855/1.6183/0.1328 bits, factor 405 reproduced
18 OK (InfoNCE optimal-critic values reproduced to 0.02)
19 OK (0.347, 0.203, 0.091, ceiling 0.549, slope 1.77 at sigma_T^2=1.83)
20 OK (rate-distortion identities and beta table)
21 OK (8.5 bits vs 20.7 bits; text/compression numbers from script, not re-run)
22 CLARIFIED (current/terminal convention made explicit); GLOSS+1 (Banach); V*=5.2504 reproduced with the script's convention
23 OK
24 OK (bandit gradient, variances 0.889 and ratio 4)
25 OK (Burgers solution and residual verified analytically, 61 parameters)
26 OK (heat multipliers e^{-nu k^2 T})
27 OK (law of total variance, 1-0.56^2=0.69)
28 FIXED (2% softened)
29 OK; GLOSS+1 (Cayley--Hamilton); S^3 = (1/2)tr(S^2) S + det S I verified
30 OK (Prandtl f(1e6)=0.011647)
31 OK (6.57e9, 3.9e22 FLOP, 2.15 GB cache)
32 OK
33 OK (5258 parameters, receptive field 8)
34 OK (cross-correlation example)
35 CLARIFIED (63 points x 0.1 = 6.3 is only approximately 2 pi; stated)
36 OK
37 OK
38 OK
39 FIXED (embedding count)
40 OK
41 OK
42 OK
43 OK
44 OK
45 OK (width 2662 for 85M)
46 OK
47 OK (all BERT-base counts recomputed: 109,482,240)
48 OK
49 OK (masked softmax numbers reproduced)

## Totals
Errors fixed: 2 (1 factual number, 1 over-tight claim). Clarified: 2. Glosses: 7. Figures: 0. Added \glossa providecommand (already present when checked).
## Doubtful, left
- Q5 text "about 360" iterations for GD vs 343 in simulation (it is an estimate formula, fine).
- Q12, Q21, Q23, Q30 simulation-based numbers (autoencoder, text compression, Q-learning, leakage) not re-run; plausible but unverified.
