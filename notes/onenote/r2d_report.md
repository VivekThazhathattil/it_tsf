# Batch r2d report (ch16, ch17, ch18, ch19, ch21): 26 new questions, labels chNN:jq-k, tags JQ<NN>#k, no figures
Chapters were already dense (60-110 questions each incl. round 1); I stopped where only duplicates or trivia remained (candidates dropped as duplicates: Knopp-Humblet, Korner-Marton, adder MAC, pilot contamination, Alamouti, DMT, hex reuse, hidden terminal, Hamming bound, BWT, LZ, RAID-6).
## ch16 (4)
- jq-1 total vs individual power constraint on Gaussian MAC (computed 2.836 / 2.679 / 2.350 / 1.730)
- jq-2 value of cooperation (3 dB, 0.483 bit at P=10,N=1; computed)
- jq-3 weighted-sum-rate power split on Gaussian BC, window N1/N2 < mu1/mu2 < (N1+P)/(N2+P); verified by grid
- jq-4 two-replica SIC slotted ALOHA (CRDSA-type); simulated M=200, 300 frames; 2-core threshold G=0.5 argued, not simulated separately
## ch17 (5)
- jq-1 SW rate with Markov (bursty) noise: entropy rate 0.1942 vs 0.4395, simulation check
- jq-2 set reconciliation: log2 C(1e6,100)=1468 bits; BCH syndrome bound 2000 bits quoted from design bound (code not built); Merkle estimate is rough
- jq-3 role of U-X-Y Markov chain (counter-example U=Y gives -0.469 bit)
- jq-4 Gacs-Korner common information vs mutual information, 3 examples (computed I)
- jq-5 scalar coset (mod-M) Wyner-Ziv coding, simulated 1e6 samples
## ch18 (5)
- jq-1 index coding on 5-ring: scalar minrank 3 (brute force), vector scheme 5 transmissions/2 bits verified exhaustively; optimality of 2.5 only recalled, flagged
- jq-2 two-way relay: routing/NC/decode-both/compute-and-forward; CF formula checked numerically; lattice decoding not simulated
- jq-3 Foschini-Miljanic power control; rho(F), iteration run
- jq-4 chain of BSCs: hard-decision relays vs decode-and-forward (computed table)
- jq-5 random linear network coding on butterfly: exact formula + Monte-Carlo
## ch19 (5)
- jq-1 pilot length optimisation (lower bound via E1; computed for 0/10/20 dB and T=20/100/1000)
- jq-2 ZF vs MMSE vs capacity, 2x2 and 4x4 (8000 draws)
- jq-3 OFDM PAPR (simulated, QPSK, 4x oversampling)
- jq-4 birthday bound / hash length (computed; 1e12 hashes/s is an assumption)
- jq-5 RIS N^2 scaling (formula and simulation)
## ch21 (7)
- jq-1 Huffman non-uniqueness, min-variance, canonical codes (variances 1.36/0.16 computed)
- jq-2 rANS worked example (verified encode/decode; no renormalisation)
- jq-3 counting argument, compress-then-encrypt (zlib demo)
- jq-4 puncturing of (7,5): d_free 5/3/3/2 by trellis search; pattern search exhaustive over patterns with given weight
- jq-5 ARQ throughput (simulated SR and GBN)
- jq-6 erasure coding vs replication (exact binomial)
- jq-7 rate-distortion optimised mode decision (illustrative made-up R,D points, stated as such)
Caveats: nothing built/run in LaTeX; no figures; no git.
