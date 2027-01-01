# Audit log a_ch32_2 (ch32, qa blocks 48-94)
Numbers rechecked in numpy: POD mode counts, LSE averages, Kalman table, rate-distortion numbers, hot-wire Monte Carlo, PIV-information model, modified-wavenumber table, trilinear example, Welch/phase/jitter/CS/ACF arithmetic, Gauss/Hermite examples, DNS cost table.

## Substantive errors (fixed)
- Q55 (ch32:more3-exam-design): rms of a Gaussian signal has relative error sqrt(T_I/(2T)), not sqrt(T_I/T) (variance error is sqrt(2T_I/T), consistent with Q52). Record length for 1% rms is 5000 T_I = 35 s (was 71 s), ratio to mean record 30 (was 60), samples 8.8e5 / 1.8 MB, "What to remember" 5000 T_I (was 10^4). Figure regenerated as NEW file figures/ch32_audit_design.pdf (script scripts/fig_audit_ch32_design.py); old figure untouched, include and caption updated.
- Q53 (LSE): "error ... increases with p" was backwards; now says the error never increases with p.
- Q58 (hot wire TI): rms-error row of the table adjusted to the recomputed values (-1.0%, -2.5% at TI=0.2, 0.3).
- Q60 (chaos): text said histograms over t>200 but figure uses t>700; clarified.

## Per question
48 GLOSS+1 (Marcenko-Pastur); numbers OK
49 GLOSS+1 (regression dilution); OK
50 OK (7/11 modes for 90/99% recomputed)
51 GLOSS+1 (peak locking); OK
52 OK
53 FIXED (error vs p), GLOSS+1 (orthogonality principle)
54 OK (all arithmetic rechecked)
55 FIXED (rms error, see above), FIG ch32_audit_design (replacement of old figure)
56 CLARIFIED (figure caption on SNR), OK numbers
57 GLOSS+1 (water level); OK
58 FIXED (table rows); OK
59 CLARIFIED (redundant sentence)
60 CLARIFIED (t>700), GLOSS+1 (Lyapunov exponent)
61 GLOSS+1 (innovation); OK
62 OK
63 GLOSS+1 (modified wavenumber); OK
64-68 OK
69-70 OK (not recomputed: simulation tables for overfit, spec, vorticity noise quoted as computed by the existing scripts)
71-94 OK except 82-ish (PSD naming question, 20241020#4) CLARIFIED (energy/variance sentence)
Doubtful (left): Q59 synthetic sub-pixel table and Q69/70 simulation tables were not re-run.
