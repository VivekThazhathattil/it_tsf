# a_ch18_2 (ch18, questions 37-71)
All numerics recomputed (numpy/scipy): DF, Steiner trees (7, LP 1.5), exam IC, two-way relay, funnel, relay DoF table, Z channel, genie, W-curve, switching map, RLNC, pipes (laminar and turbulent), power control, DoF, ETW LP gap grid, reuse, full duplex, PPP, range options, cellular lattice sums, BSC chain, compute-and-forward, minrank of C5. No figure changed; no figure created.

## Substantive errors found and fixed
- 43 (funnel): condition written as N(N+1)<=2x251.4 but evaluated with N(N+1)/2; rewritten. "1/N per probe with one shared channel" was wrong (it is 1/N^2); fixed. Added the freely shared-airtime variant (N<=84).
- 44 (relay DoF): "one bit per 3 dB" for a real link is wrong (half a bit per 3 dB, one bit per 6 dB); fixed.
- 54 (ETW gap): noise doubling costs at most 1 bit with log2(1+.) complex rates, not 1/2 bit; fixed (consistent with the "1 bit per constraint" heuristic).
- 56 (full duplex): "relay at 0 dBm needs 10 dB less" is 20 dB less; fixed. "nothing gets through below 80 dB" softened with numbers.
- 57 (PPP): the question asks for the density that maximises throughput but the answer did not give it; added lambda r^2 ~ 0.10, theta ~ 3.9, T ~ 0.087 (checked by scan); noted that throughput falls again beyond that. Claim about mean interference corrected (infinite for every alpha because of nearby interferers).
- 61 (TWS bound): half-duplex bound "<= 1.7 Mbit/s" was not an upper bound; the best time split gives C1C2/(C1+C2)=2.3 Mbit/s; fixed.
- 65 (ALOHA): per-sender 0.184 was compared with total 0.368 of slotted ALOHA; clarified per-sender vs total and the many-sender case.
- 41: "nine times the treat-as-noise rate" clarified (9x the larger, 30x the smaller rate).
- 51: "network coding sends more than max-flow" corrected to "more than routing".
- 52: power vectors updated to recomputed values (0.657,0.796,0.914; 30 iterations 0.656,0.795,0.913; divergent case 236,283,323).
- 53: L_dB table entries recomputed (0.00, -3.01, 0.00; were -0.02, -3.02, -0.03); figure caption sentence about the vertical/horizontal shift fixed.
- 70: P_succ(101)=0.9705 -> 0.970; model sentence now says only source and bottleneck randomise.

## Per question
37 GLOSS+1 (Grassmann manifold); counting verified. 38 OK. 39 OK (all numbers verified, cut-set 2.0759). 40 OK (7 Steiner trees, LP 1.5 verified). 41 FIXED. 42 OK. 43 FIXED. 44 FIXED. 45 OK. 46 OK (formula and LP values consistent). 47 OK (bound algebra verified). 48 OK (min 1.888 at I=2.70). 49 OK (table and switching-line values verified). 50 OK (all three variants, 897 for 0.99 verified). 51 FIXED (sentence); turbulent 4.535 verified. 52 FIXED (numbers). 53 FIXED (table, caption). 54 FIXED + GLOSS+1 (genie argument); LP gaps 0.874, 0.986, 0.998, 0.9998 and 9.113/7.448/4.158/7.033/5.730 reproduced. 55 CLARIFIED (conflict sentence); table reproduced. 56 FIXED. 57 FIXED. 58 CLARIFIED. 59 CLARIFIED (duplicate "+9 dB"); crossovers 1186 and 2154 m verified. 60 OK. 61 FIXED. 62 OK (lattice sums 1.17, 10.5, 18.7, 57?, 94.5 consistent). 63 OK. 64 CLARIFIED (question wording: overhearing is by Bob and Dave). 65 FIXED. 66 GLOSS+1 (minrank); minrank 3 verified; 5/2 optimality remains "recalled" as the text already says. 67 OK (compute-and-forward threshold 1.5 verified). 68 OK. 69 OK. 70 FIXED. 71 OK (proof checked).

## Doubtful, left
- 54: the "within one bit" argument stays a heuristic (flagged in the text); the theorem is quoted from Etkin-Tse-Wang. 62: N=7 SIR (57.2) not independently reproduced in my quick lattice check (other values matched). Figures ch18_more2_ia (leakage values) not re-run.
- Questions 37-71 contain none of ch18_more_hk, ch18_more_regimes, ch18_more_coop.
