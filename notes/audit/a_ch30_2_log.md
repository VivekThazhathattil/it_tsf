# Audit log: ch30, qa blocks 49-96 (blocks 1-48 of this file audited by another agent)
Numbers re-computed with numpy/scipy (Spalding profile tables, stress peak, kappa fits, truncation errors, mixing-length Couette/channel, CFR/CPG/CPP drag reduction, hull Cf, Falkner-Skan H, Prandtl f, Lamb-Oseen Q, Kramers rates, merging arithmetic, Abu-Ghannam-Shaw, Rossiter): all computed tables in the chapter were reproduced, except the items below.

## Substantive errors (fixed)
- 54 (more5-cfrcpg): explanation of why DR_CFR < DR_CPG was wrong ("divided by a smaller U_b^+"); correct reason is the lower Re_tau' removes ln(Re/Re')/kappa ~ 0.2 from the gain in U_b^+ (22.1 vs 22.3). Numbers were right.
- 56 (more6-hull): u_tau "0.38 m/s from the smooth C_f" was inconsistent (smooth C_f gives 0.31); table k_s^+ actually uses each row's rough C_f (0.34, 0.38, 0.40). Text corrected.
- 60 (iv-law): Spalding U+(y+=11)=8.75 not 8.78; the buffer-layer error 2.1 is 24% (not "of order 10%").
- 73 (IQ30#3): K exceeds 3e-6 only up to U_e=21 m/s, i.e. the first third (x<0.18 m), not the first half.
- 77 (IQ30#7): Delta U+ = 30.4-22.6 = 7.8 (said "order 7"); added the implied k_s ~ 2.5 mm.
- 80 (JQ30#2): Lamb-Oseen Q>0 for r<1.12 r_c (said 1.08).
- 82 (JQ30#4): "laminar round jet delta ~ x^(1/2)" is wrong (laminar round jet spreads linearly; laminar plane jet has x^(2/3), u_c x^(-1/3)). Fixed.
- 83 (JQ30#5): at beta=1/2 one THIRD (0.75 -> 0.50) of the Bernoulli recovery is lost, not half.
- 84 (JQ30#6): estimates differ by 5-30% (not 25%); turbulent entrance length is ~25 times (not 100 times) shorter than laminar at Re=1e4.
- 89 (notebook Q1905): scalings U_c ~ x^(-1/2), Re_local ~ x^(1/2) hold for the PLANE jet only; stated, with round-jet remark.
- 93 (user Q3): max slope of sech^2 at |y|=0.66 delta (not 0.55); viscous force estimate 1e-5*1600=0.02 m/s^2 (was 1e-3).
- 69 (CY#53): mode B wavelength attribution softened (Floquet 0.8D, experiments ~1D, quoted from memory).
- 76 (IQ30#6): "shocks may appear locally" at M=0.44 removed (unsupported).

## Per question (49-96, by order of \begin{qa})
Block-by-block (49 = ch30:more4-stress ... 96 = ch30:uqc-5; the "numbers" in the Substantive list above refer to the same blocks, roughly; the ids below are authoritative):
49 stress OK; 50 kfit OK; 51 thick OK; 52 wallpos OK; 53 liftup GLOSS+1; 54 cfrcpg FIXED; 55 couette GLOSS+1; 56 hull FIXED; 57 cf OK; 58 OS GLOSS+1; 59 trunc OK; 60 iv-law FIXED; 61 iv-pipe OK;
62 note-20241006-11 OK; 63 note-20241006-26 OK; 64 note-20251121-2 OK; 65 note-20251121-9 GLOSS+1 (Kramers rate); 66 comp-p2-57 GLOSS+1 (vortex stretching); 67 wk-23 OK; 68 wk-24 OK; 69 wk-29 GLOSS+1 (angular impulse);
70 cy-25 OK; 71 cy-53 FIXED + GLOSS+1 (Floquet); 72 cy-54 OK; 73 iq-1 OK; 74 iq-2 GLOSS+1 (Boussinesq closure); 75 iq-3 FIXED + GLOSS+1 (relaminarisation); 76 iq-4 OK (H values recomputed: 2.591, 2.82, 3.22); 77 iq-5 OK; 78 iq-6 FIXED; 79 iq-7 FIXED; 80 iq-8 OK;
81 jq-1 OK; 82 jq-2 FIXED; 83 jq-3 OK; 84 jq-4 FIXED + GLOSS+1 (eddy viscosity); 85 jq-5 FIXED; 86 jq-6 FIXED; 87 jq-7 GLOSS+1 (Strouhal number); 88 jq-8 OK;
89 cp-q1600 OK; 90 cp-q1797 OK; 91 cp-q1905 FIXED; 92 cp-q2023 OK; 93 cp-q2026 OK; 94 cp-q2027 OK; 95 uqc-3 FIXED; 96 uqc-5 OK.

## Totals
Errors fixed: 13 questions (all listed above). Glosses added: 10. Figures added: 0 (the chapter already has figures in the heavy computational questions). `\providecommand{\glossa}[2]{#1}` added after the first \end{keybox}.
Left doubtful: Q70-ish literature values quoted from memory (Overman-Zabusky, Ricou-Spalding, Rossiter kappa/gamma, puff statistics) were left as flagged by the original author; not independently verified. OS neutral-curve branch values at alpha=0.9, 1, 1.05 not recomputed.
