# Audit log: ch34, qa blocks 344-392 (JQ34#2 ... AIQB#8)
## Substantive errors found (fixed)
- 392-range AIQB#7 (multilingual): the English test sentence "The pump is not working" has 23 characters, not 24; corrected to 23/23.
- AIQA#12 (chat history): rolling-summary cost 119,300 tokens (3.2x) could not be reproduced; recomputed under the stated assumptions with the same per-turn convention: 128,800 (3.0x).
- AIQA#3 (tokenisers): BPE tie-break was described as "alphabetically" but the listed merge order corresponds to the alphabetically LAST pair; text corrected (merge list and counts re-run and confirmed).
- AIQA#24: simulated accuracy d'=1, n=64 rerun gives 0.82 (text said 0.81); changed in table and text.
## Per question (order in file)
- JQ34#2 OK. JQ34#3 GLOSS+1 (Jensen). JQ34#4 OK. JQ34#5 CLARIFIED (garbled sentence on rare tokens; lambda defined), GLOSS+1 (diagonal preconditioner); toy numbers re-run, all confirmed.
- JQ34#6 OK. JQ34#7 OK. JQ34#8 OK. JQ34#9 OK (overlap table re-derived). JQ34#10 CLARIFIED (N=500 half-width), numbers confirmed.
- JQ34#11 CLARIFIED (K, z, odot defined). JQ34#12 FIXED-soft (ties statement flagged from memory); KL numbers confirmed.
- AIQA#1 OK (all table entries recomputed). AIQA#2 OK, GLOSS+1 (memory-bound); counts recomputed. AIQA#3 FIXED, GLOSS+1 (Viterbi). AIQA#4 OK (46/18 and 21/18/25 counts, wavelengths confirmed). AIQA#5 OK (ratios confirmed). AIQA#6-#9 OK. AIQA#10 GLOSS+1 (parallel prefix scan).
- AIQA#11 OK. AIQA#12 FIXED. AIQA#13-#17 OK (penalty and EOS-bias numbers recomputed). AIQA#18 OK (simulation re-run, thresholds/coverage confirmed). AIQA#19-#23 OK (toy quadratic and KL fits recomputed). AIQA#24 FIXED. AIQA#25-#27 OK (arithmetic checked; bandit/watermark simulations not rerun). AIQA#28 OK (table reproduced). AIQA#29, #30 OK.
- AIQB#1 GLOSS+1 (McNemar); sample sizes confirmed (870, 312, 1742). AIQB#2-#6 OK (arithmetic confirmed). AIQB#7 FIXED. AIQB#8 OK.
## Not rerun / left doubtful
- Simulated quantities with unspecified generators (JQ34#8 length law, AIQA#25 bandit, AIQA#27 watermark, AIQA#20 MinHash, AIQA#7 random-feature RMSE, AIQB#1 winner's curse, AIQB#8 MMR) were not reproduced; they are labelled as simulations in the text.
- No figures added.
