# iq2 report (ch08, 09, 16, 17, 18, 19, 21): 40 new questions in notes/onenote/iq2.tex
These chapters are already very dense (60-70 questions each), so fewer than 8-12 per chapter were added where no non-duplicate remained. No figures. Nothing was built or compiled; brace/begin-end balance and label uniqueness checked by script. Every number below was computed in Python (numpy/scipy) unless marked.

## ch08 (8) labels ch08:iq-1..8
1 Huffman redundancy on a skewed binary source and blocking; 2 expected yes/no questions for the sum of two dice (Huffman); 3 entropy rate of a random walk on a graph; 4 max entropy on non-negative integers (geometric vs Poisson); 5 horse race / Kelly doubling rate; 6 information of a medical test (base rate); 7 tosses needed to detect a 51% coin; 8 data-processing paradox (denoising).
Verified: Huffman tables k=1..8, dice Huffman (119/36, H=3.274), RW entropy rate (1.0755 analytic, 1.0752 simulated, log2 lambda_max=1.147), geometric/Poisson entropies, Kelly W*=0.085, test MI 0.0595 bit and posterior numbers, coin n=15454 (normal approx) and exact binomial check at n=15500 (power 0.8005), I(X;sign Y)=0.539.
Caveat: horse-race text cites Cover-Thomas ch. 6 from memory.

## ch09 (6) labels ch09:iq-1..6
1 telephone-line Shannon-Hartley and 56k modems; 2 Gaussian source over Gaussian channel uncoded = separation; 3 entropies of Gaussian/Laplace/uniform and constraint-dependence of max entropy; 4 BSC vs BEC, BSC with flip 0.9; 5 hard vs soft decision capacity loss (pi/2); 6 BSC followed by erasures, capacity and cost of guessing.
Verified: all numbers (modem, D=sigma^2/(1+snr), entropies, capacity table via numerical integration, 1.96/1.90/1.74/1.60 dB power gaps).
Caveats: Lloyd-Max 1-bit 0.3634 and 2-bit 0.1175 quoted from memory (Max 1960); "about 50 kbit/s in practice" for 56k modems is general knowledge, not computed.

## ch16 (5) labels ch16:iq-1..5
1 FDMA with bandwidth proportional to power reaches the Gaussian MAC sum capacity; 2 why the cut-set bound is loose for the MAC (coherent gain); 3 SIMO MAC sum capacity vs channel angle; 4 Gaussian BC with equal noise (superposition = time sharing) vs unequal; 5 single-user detection (treating interference as noise) vs pentagon.
Verified: numbers 1.953/1.395/0.558, 1.161 vs 0.792, det K values (121, 21, 71), Monte Carlo SIMO averages (2.49, 4.75, 8.27, 11.6), BC rates, TIN table.
Caveat: statement that Ozarow's feedback region lies inside the cut-set bound is from memory.

## ch17 (6) labels ch17:iq-1..6
1 Korner-Marton (decoder wants only X xor Y); 2 cost-weighted corner of the Slepian-Wolf region; 3 finite-blocklength Slepian-Wolf (normal approx n~3400 vs exact ideal-binning check); 4 chain of 100 sensors; 5 common part (Gacs-Korner) vs noisy correlation; 6 unknown correlation, universal / rate-adaptive coding.
Verified: all numbers; the "exact" finite-length table assumes an ideal binning decoder (corrects all noise patterns up to the ball radius), stated in the text.
Caveat: Korner-Marton converse stated only for the symmetric binary pair; universal SW citation (Csiszar-Korner) from memory; the DVC remark is qualitative.

## ch18 (4) labels ch18:iq-1..4
1 hexagonal frequency reuse SIR and rate per cell (first-tier vs full lattice sum); 2 fractional chromatic number / time-sharing schedule on C5 (LP, C7); 3 COPE X-topology network coding gain 4/3; 4 hidden/exposed terminals, S=G e^{-2G}.
Verified: SIR table (lattice sum), LP optimum 0.4 and 3/7, C5/C7 fractional chromatic numbers.
Caveats: COPE attribution (Katti et al. 2006) from memory; chapter 18 already had random linear network coding, relay-chain reuse, full duplex, AF/DF, so those were not repeated.

## ch19 (7) labels ch19:iq-1..7
1 ZF vs MMSE vs log det for 2x2 (Monte Carlo); 2 channel hardening quantified; 3 Doppler, coherence time, OFDM symbols per Tc; 4 reuse of a one-time pad (leak = key length n bits); 5 password entropy and guessing time; 6 optimal pilot length (lower-bound rate); 7 Rayleigh fade margin and diversity.
Verified: all numbers; XOR example run on real bytes.
Caveats: 10^10 guesses/s is an assumed attacker speed; Clarke Tc=0.423/fd is a convention (others differ by 2-3x, stated); the pilot-rate formula is a lower bound.

## ch21 (4) labels ch21:iq-1..4
1 BCH(15,7) construction, d=5, weight distribution, Peterson decoding (3000/3000 double errors located); 2 arithmetic coding of aabac vs Huffman; 3 ISBN-10 and Luhn check digits (exhaustive checks); 4 RAID-6 P/Q parity in GF(256) with worked example (recovery verified).
Caveats: URE rate 1e-14/bit is an assumed typical specification; Huffman can win on a short string (stated in the text).

## Duplicate screening
Title and keyword screening against all chapters (grep of qa titles). Not repeated: Pinsker, Fano, typical-set/most-likely sequence, Z-channel, BSC cascade, rate splitting, random linear network coding, FD relay, relay-chain reuse, CRC, burst errors, Golomb, RS(255,223), secure handshake, key agreement.
