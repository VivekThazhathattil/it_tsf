# a_ch23_2 log (ch23, questions 44-86)
## Substantive errors / inconsistencies fixed
- Q47 Henon: lambda1/lambda2 recomputed (2e6 steps): 0.4194/-1.6233 (text had 0.4209/-1.6249); h_KS 0.605 bit, D_KY 1.258. Q49 updated consistently; slope 1.22 -> 1.23.
- Q57 OU forecast: shift/narrowing crossover is at lambda t ~ 0.12 (caption said 0.3); "almost a delta function" at lambda t = 0.1 removed (s=0.43).
- Q83 boids: text claimed exponential growth from 1e-9 at rate 0.75, inconsistent with its own numbers (7e-9 at t=10); reworded (initial delay, rate 0.78 for t=10-30). Not re-run.
- Q52 FNN: "zero reached at m=4" corrected (0.003 at m=4).
- Q48: sine noise defined; AR(1) sample-entropy ordering softened (re-run gave 0.63 vs logistic 0.64).
- Q61: wrong justification ("data processing") replaced by non-negativity of relative entropy.
- Q63, Q86: overstated claims (fractal forced; Lorenz Hausdorff dim) softened. Q56: FSLE wording.
## Per question (OK unless noted)
44 FIXED (windows multiple of 6; N>=5 d! flagged from memory); 45 OK (recomputed); 46 OK (TE table recomputed exactly); 47 FIXED, GLOSS+1 (Kaplan-Yorke); 48 FIXED; 49 FIXED (+ flagged 10^{D/2} from memory); 50 CLARIFIED, GLOSS+1 (Theiler window); numbers not re-run; 51 OK (all numbers recomputed); 52 FIXED; 53 OK (recomputed, r3 range, sigma3, phi33); 54 OK (lambda values recomputed); 55 OK (not re-run); 56 FIXED (wording; norms recomputed OK); 57 FIXED; 58 OK; 59 OK (Riccati and Wiener integral recomputed); 60 OK; 61 FIXED (MI table not independently recomputed, grid check inconclusive, corr values confirmed); 62 OK; 63 FIXED (bound derivation re-derived OK); 64 FIXED (flagged from memory); 65-68 OK; 69 OK (toy network recomputed: eigenvalue -0.471, s_i, closeness, Spearman 0.97/-0.12/0.35); 70 OK (thresholds classical; Lyapunov scan not re-run); 71-82 OK (arithmetic checked); 83 FIXED; 84 OK; 85 OK (V*=3.35e4 confirmed by maximisation on the ellipsoid); 86 FIXED.
No figures added. Existing henon figure (ch23_more3_henon) not regenerated; its running exponents converge to the corrected values within its length.
