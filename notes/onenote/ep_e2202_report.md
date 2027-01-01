# ep_e2202 report

WROTE PS1.1 -> ch20:ep-ps1-1
WROTE PS1.2 -> ch20:ep-ps1-2
WROTE PS1.7 -> ch20:ep-ps1-7
WROTE PS1.8 -> ch20:ep-ps1-8
WROTE PS1.9 -> ch20:ep-ps1-9
WROTE PS1.10 -> ch20:ep-ps1-10
WROTE PS2.3 -> ch20:ep-ps2-3
WROTE PS2.4 -> ch20:ep-ps2-4
WROTE PS2.5 -> ch20:ep-ps2-5
WROTE PS2.6 -> ch20:ep-ps2-6
WROTE PS2.7 -> ch20:ep-ps2-7
WROTE PS3.1 -> ch20:ep-ps3-1
WROTE PS4.1 -> ch20:ep-ps4-1
WROTE PS4.2 -> ch20:ep-ps4-2
WROTE PS4.3 -> ch20:ep-ps4-3
WROTE PS4.4 -> ch20:ep-ps4-4
WROTE PS4.5 -> ch20:ep-ps4-5
WROTE PS4.6 -> ch20:ep-ps4-6
WROTE PS5.1 -> ch20:ep-ps5-1
WROTE PS5.2 -> ch20:ep-ps5-2
WROTE PS5.4 -> ch20:ep-ps5-4
WROTE PS5.5 -> ch20:ep-ps5-5
WROTE PS5.6 -> ch20:ep-ps5-6
WROTE PS5.10 -> ch20:ep-ps5-10
WROTE PS6.1 -> ch20:ep-ps6-1
WROTE PS6.2 -> ch20:ep-ps6-2
WROTE PS6.4 -> ch20:ep-ps6-4
WROTE PS6.5 -> ch20:ep-ps6-5
WROTE PS6.6 -> ch20:ep-ps6-6
WROTE PS6.7 -> ch20:ep-ps6-7
WROTE PS9.3 -> ch20:ep-ps9-3

All 31 items placed in ch20 (counts: WROTE 31, DUP 0, SKIP 0).
Near-misses judged NOT duplicates: PS5.2 vs ch20:ps-p4 (MCT/simple-function example; PS5.2 is a multi-part construction), PS5.4 vs ch20:ps-p2 (why non-negativity is needed; PS5.4 proves MCT with an integrable lower bound), PS2.x vs 20240927#12/#15 and 20241012#8 (limsup of shift events / random sequences; PS2.x are real-sequence proofs), PS4.2 vs characteristic-function notes 20240927#23, 20241006#34/#35 (general properties; PS4.2 computes specific ch.f.s).
Caveats: PS5.5 uses P(Z=k)=C/(1+k^2) (C=1/(pi coth pi)=0.3171), as instructed. PS3.1 reads the event as A_1 cap A_3 (the source text says 'union of intervals'). PS9.3 assumes X>0 a.s. and reward credited at cycle end; expectation part via Wald + Fatou. PS6.7 and PS6.4 state the Borel-Kolmogorov explanation in words.
Verified numerically (notes/onenote/ep_e2202_verify.py): triangle 1/2, Exp min/sum, Gaussian (U,V) variances/independence, chi2_2 tail, C and CLT tail via scipy, Lyapunov ratio, Jacobians (sympy), d_n monotone and f_2<=f_3 failure, renewal-reward simulation.
