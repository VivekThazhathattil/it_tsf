# Audit log a_ch37_1 (ch37, qa blocks 1-47)
## Substantive errors
- Q4 (floating licence): P(K>=9) for Bin(40,0.1) is 0.0155, not 0.021; "98%" corrected to 98.5% (scipy). Other binomial numbers (0.37, 1.9) verified.
- Q47 (floating point): "Kahan or pairwise reduce error O(n eps) to O(eps log n)" was wrong for Kahan (O(eps)); split into pairwise O(eps log n) and Kahan O(eps), flagged as quoted standard results.
## Per question
1 OK; 2 OK; 3 OK; 4 FIXED (above); 5 OK; 6 OK (heartbeats GLOSS+1); 7 CLARIFIED (lmgrd name sentence was circular); 8 OK (2h/40h=5% checked); 9 OK; 10 OK; 11 OK; 12 OK;
13 OK (hash; 2^-256=8.6e-78 checked; GLOSS+1 avalanche); 14 OK (CIDR counts); 15 OK (GLOSS+1 ephemeral port); 16 OK; 17 OK; 18 CLARIFIED (added missing opt column);
19 OK; 20 OK; 21 OK; 22 OK; 23 OK; 24 OK; 25 OK; 26 OK (Shannon numbers 199 and 797 Mbit/s checked); 27 OK; 28 OK (GLOSS+1 page cache); 29 OK (GLOSS+1 kernel ring buffer);
30 OK (sieving numbers 0.104 s, 0.0085 s, 12x, crossing g/s=24.4 checked); 31 OK; 32 OK; 33 OK; 34 OK (GLOSS+1 software interrupt); 35 OK; 36 OK; 37 OK; 38 OK; 39 OK; 40 OK;
41 OK; 42 OK (RTT sums, 16 ms checked); 43 OK (BDP 6.25 MB, 10 Mbit/s, Mathis 28.5/285 Mbit/s checked); 44 OK (deadlock experiment re-run: one timeout with opposite order, none with same order);
45 OK (page-table arithmetic, 1.25e-6, TLB coverage checked); 46 OK (timings are hardware dependent, not re-run); 47 FIXED (above; 0.1+0.2, eps, cancellation, quadratic, summation numbers re-run and match).
Added `\providecommand{\glossa}` after first keybox. Glosses: 6. Figures: none. Unverified: TM figure step count (8), cache timings in Q46.
