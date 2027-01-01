# a_ch05_2 log (ch05, questions 41-80; first = "On the Gaussian channel ... simple encoding scheme", last = "message uniform over 4096 ... feedback")
All numerical claims were recomputed (numpy/scipy); the sources agreed unless listed below.

## Substantive errors / corrections
- Q (fading, #?? "wireless-type channel"): the intuition sentence had Jensen reversed ("a strong moment carries more than a weak one loses"). Fixed: a strong moment gains LESS than a weak moment loses.
- Q (two-hop relay): sanity check (iv) argued C_AF<=C_DF with a hand-waving reason; replaced by SNR_AF<min(s1,s2) => C_AF<min(C1,C2)=C_DF.
- Q (BSC vs BEC): display claimed h_b(d)-d >= 0 for all d, but it is negative for d>0.77 (text said so right after); removed ">=0".
- Q (PIV): "k^-11/3 per mode = turbulent spectrum" is true for 3D modes only; on the 2D grid the shell-integrated spectrum is k^-8/3. Stated explicitly (numbers 11477, 3768/2241, 15474 re-verified).
- Q (worst noise, decoder view): uniform/Laplace numbers corrected 0.751->0.753, 1.985->1.984, 3.585->3.588 (recomputed); "zero mean" added to hypothesis (variance vs second moment).
- Q (feedback BSC, 4096 msgs): scheme description "until half mass reached" was ambiguous; the simulation script uses "set whose mass does not exceed 1/2". Wording fixed. The variant that overshoots gives mean 40 uses instead of 27, so this matters. Re-simulated: mean 27.6 (text 27.1, same seed-level agreement).
- Q (peak constraint): "first order, 0.16 vs 0.161" was misleading (leading-order formula gives 0.18); now gives exact 0.1607 vs 0.1610 (BA recomputed; also 1.536 at A=4, 0.88 offset at A/sigma=16 verified).
- Q (Hamming/Fano): Fano-solution P=0.0265 recomputed as 0.0263; now "0.026" (text and caption). Figure annotation (if it prints 0.0265) not regenerated.

## Per question (by order)
41 CLARIFIED (SNR_norm defined, 9.0 dB). 42 GLOSS+1 (most significant bits); numbers OK. 43 FIXED 1.6->1.66 bit. 44 CLARIFIED (weaker constraint wording). 45 OK. 46 CLARIFIED (R defined). 47 OK. 48 OK. 49 CLARIFIED ("average-power"). 50 FIXED+GLOSS+1 (Blahut-Arimoto). 51 OK. 52 OK. 53 OK. 54 CLARIFIED (removed duplicated sentence).
55 (strong converse) CLARIFIED + GLOSS+1 (channel dispersion); numbers OK. 56 (Schalkwijk-Kailath) GLOSS+1 (doubly exponential); numbers OK. 57 (fading) FIXED + GLOSS+1 (ergodic capacity); numbers OK. 58 (cliff) OK. 59 (worst noise, MI) CLARIFIED. 60 (ARQ) OK. 61 (Fano) OK. 62 (orthogonal) OK (all numbers reproduced). 63 (Gallager exponent) OK. 64 (ADC) OK (table reproduced). 65 (time water-filling) OK. 66 (two-hop) FIXED. 67 (looks) OK. 68 (Eb/N0) OK. 69 (PIV) FIXED. 70 (worst noise, decoder) FIXED. 71 (binary source) CLARIFIED (repetition n=2 sentence). 72 (states) OK. 73 (Hamming/Fano) FIXED. 74 (signal-dependent noise) OK (BA table, kurtosis 2.65 reproduced). 75 (Z-channel) OK. 76 (cascade) CLARIFIED (halving at n=3 stated against C_1). 77 (avg/max error) OK (random simulation not rerun). 78 (BSC vs BEC) FIXED. 79 (stuck cells) OK (formula table reproduced). 80 (feedback) FIXED.
No figures added (none needed). Glossa line already present.
