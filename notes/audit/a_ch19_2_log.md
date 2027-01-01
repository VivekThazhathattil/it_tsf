# Audit log a_ch19_2 (ch19, questions 44-85, from \label{ch19:more-an} to \label{ch19:cp-q1104})

All numerics recomputed with numpy/scipy (scripts in the session scratchpad, not in scripts/). No new figures; no existing figure overwritten.

## Substantive errors (listed first)
- Q78 (IQ19#6, pilot training): rate formula ignored the Rayleigh fading average (used log2(1+SNR_eff) as for a fixed channel), so all numbers (2.50...3.05, perfect CSI 3.46) were wrong for the stated Rayleigh link. FIXED: now R(tau)=(T-tau)/T * E log2(1+a g) (exp. integral), tau=1,2,5,6,10,20 -> 2.08, 2.37, 2.55, 2.55, 2.51, 2.28; perfect CSI 2.91; loss 0.35 bit (12%); T=20: tau*=2 (2.18), T=1000: tau*=20 (2.79). Consistent now with JQ19#1.
- Q75 (IQ19#3, Doppler): "T_c = 0.423/f_d is where the Clarke autocorrelation stays above 0.5" is wrong: J0 = 0.5 at 0.242/f_d; 0.423/f_d lies beyond the first zero (0.383/f_d). FIXED: described as a rule of thumb (flagged "from memory", Rappaport), values for correlation 0.5 added (1.31 ms, 0.093 ms).
- Q81 (JQ19#2, ZF/MMSE): "What to remember" claimed the gap to capacity closes at high SNR for MMSE; contradicts its own table (gap 5 bit at n=4, 20 dB). FIXED: only the ZF-MMSE gap closes.
- Q47 (uplink table): ZF at M=K=16 was 14.5 (MC noise); exact value 16*0.860 = 13.8. FIXED in table, note added; figure ch19_more3_uplink was drawn from the first run (point 0.7 bit high on a scale to 130; not regenerated).
- Q48 (LOS): sigma=(1.417,1.411) not reproducible; centred arrays give (1.4144,1.4141). FIXED.

## Per question
44 more-an: OK (MC re-run agrees +-0.01); GLOSS+1 (null space)
45 more3-wf3: OK all numbers; blank lines inserted
46 more3-strategies: OK all numbers; blank lines, typo-level clarification of Alamouti power split
47 more3-uplink: FIXED (ZF M=16); blank line
48 more3-los: FIXED (singular values); GLOSS+1 (Fresnel approximation)
49 more3-miso: OK (all numbers, null angle 146.3 deg); FLAGGED rank-one optimality as from memory; blank line
50 more4-nr: OK (table within MC error, asymptotes 7.331, 12.68 verified)
51 more4-bwant: OK (all table entries within MC error)
52 more4-jakes: OK (x=1.5211/0.6406, zero 2.405, min -0.403 at 0.610/f_D all verified)
53 more4-rician: OK (quantiles, capacities, estimator verified)
54 more5-alamouti: OK (formula, slopes, 12 dB values, 3 dB shift verified by re-simulation)
55 more5-rgg: CLARIFIED. Re-simulated n=100,400,1600 at c=0,2: P(no isolated node) = 0.35/0.40/0.41 (matches e^-1), P(connected) 0.11/0.19/0.23, so the lag is due to non-isolated small components; sentence rewritten with this check (pair counts themselves not measured; stated).
56 more5-ofdm: OK (ICI, overhead, eta table verified)
57 more5-adapt: OK (thresholds, gaps, table, silent fractions verified)
58 more6-adc: OK (soft, 1/2/3-bit capacities, 2/pi ratio verified)
59 more6-budget: OK (FSPL, rates, 100.7 m, 1005 m, 21.6 m verified)
60 more6-offset: OK (formula and MC table verified); CLARIFIED ("offsets" are log2e*sum psi, to be added to n log2(rho/n)); GLOSS+1 (Bartlett decomposition)
61 more6-capdist: OK (mean, std, quantiles verified)
62 more6-iv-mimogain: OK
63 more6-iv-csit: OK
64 note-20241002-12 (handshake): OK (DH numbers verified)
65 note-20241002-13: OK (man-in-the-middle numbers verified)
66 note-20241003-32: OK
67 note-20241004-4: OK
68 note-answers-13: OK (4^3.5=128, 21 dB)
69 note-answers-14: OK
70 note-answers-15: OK
71 pi-3: OK
72 pi-8: OK (singular values, water-filling threshold 99.7, 13.42/13.40 bit verified)
73 iq-1: OK (table verified); GLOSS+1 (successive interference cancellation)
74 iq-2: OK (std and 1% gains verified)
75 iq-3: see errors above (FIXED); "5G up to 120 kHz" flagged from memory
76 iq-4 (one-time pad): OK (hex XOR and crib verified)
77 iq-5 (passwords): OK (all entropies and times verified)
78 iq-6: FIXED (see above)
79 iq-7: OK (margins verified)
80 jq-1: OK (table, T-dependence verified)
81 jq-2: FIXED (what-to-remember sentence); table verified (8000 draws)
82 jq-3 (PAPR): OK (simulation reproduced within 0.2 dB)
83 jq-4 (birthday): OK
84 jq-5 (RIS): OK (0.617 N^2 + 0.383 N, 37.9 dB verified)
85 cp-q1104: OK (0.239 s, 0.477 s, 25 kbit/s verified)

