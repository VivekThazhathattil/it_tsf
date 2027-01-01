# a_ch24_2 log (ch24, questions 47-92)
All numerical claims recomputed (numpy/scipy/sympy) unless noted. Substantive errors first.
## Errors found and fixed
- Q70 (pseudovector): dual formula w_k = (1/2) eps_kij Omega_ij gives -omega/2; corrected to omega_k = -eps_kij Omega_ij.
- Q71 (mixed partials): claimed viscous NS solutions are smooth for all time; qualified (2D yes, 3D is the Millennium problem).
- Q80 (rotation matrix): R-dot R^T equals the flow rotation-rate tensor only when F=I; stated.
- Q84 (Millennium): Lorenz-63 lambda_1 0.903 -> 0.906 (standard parameters).
- Q64 (barge): max righting arm at loll case ~0.1 m -> 0.08 m (exact computation); other GZ, loll 14.2 deg confirmed.
- Q73 (elliptic): numerical response 0.023 at 0.45 -> 0.020 (FD recomputation, source at centre).
- Q48 (Couette): sanity check was muddled (600 vs 140 W/m2); rewritten for P=0: 225 W/m2 per wall vs k*4*dT/h = 224. DeltaT_max = mu U^2/(8k)=0.80 K (equal wall temperatures, correct) and 1.012 K for P=1 confirmed; the insulated-wall factor-2 issue does not apply to this question.
- Q49 (ship): Re ratio 120 not 125 (nu differs).
- Q65 (drain): added caveat that pipe friction (fL/d~1.9 at Re 7e4) exceeds 1+K; numbers 854/871 s, 45.7/45.2 s, 2.94/2.74 s confirmed.
## Per question
47 CLARIFIED (centripetal vs centrifugal wording). 48 FIXED (sanity check). 49 FIXED. 50 OK. 51 OK (spectrum-model bit counts not recomputed, already labelled rough model estimate; Re^{9/4}, 8.7 bits, 3.3 GB checked). 52 OK. 53 CLARIFIED (aorta regime flagged from memory). 54 OK. 55 FLAGGED (Hagenbach m~1.1 quoted from memory); numbers OK. 56 GLOSS+1 (Buckingham-Pi); Blasius numbers OK. 57 OK (all table entries recomputed analytically). 58 CLARIFIED (Lamb-Oseen wording, de Bruijn reference flagged from memory); numbers OK. 59 OK. 60 GLOSS+1 (Fokker-Planck); KL numbers OK. 61 OK. 62 OK (t99 46.98 s, half 7.34 s). 63 OK. 64 FIXED. 65 FIXED. 66 CLARIFIED (entropy sign argument, small-strength coefficient checked); numbers OK. 67 OK. 68 GLOSS+1 (Ekman layer); numbers OK. 69 OK. 70 FIXED. 71 FIXED. 72 GLOSS+1 (characteristics). 73 FIXED. 74 OK (sympy check). 75-79 OK. 80 FIXED. 81-83 OK (spectral errors recomputed). 84 FIXED. 85-92 OK.
No figures added; no new files.
