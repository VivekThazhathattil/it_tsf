# Audit log a_ch34_14 (ch34, qa blocks 638-673; labels ch34:ai-i8 ... ch34:ai2c-13)
Substantive errors fixed:
- 652 (ai-j19): 64-head cache 16.6 GB -> 17.0 GB (1.5 MiB x 10 800 tokens).
- 660 (ai2a-3): load 1e5 tickets/month is 0.04/s, not 1.2/s (peak 0.5-1/s); fixed.
- 650 (ai-j17): mixture numbers rerun: p99 3.5 s (was 4.1), p95 for 8% slow path 3.3 s (was 3.8); conclusion unchanged.
- 658 (ai2a-1): "slightly worse"/"usually marginally better" contradicted the toy (0.55 vs 0.35); reworded, real-run claim marked from memory.
- 665 (ai2b-5): CV of 1/sqrt(v) at t=2 is 1.7-1.9 (heavy-tailed), not 1.66; softened.
- 666 (ai2b-6): rerun gave median 0.74 (not 0.84) at sigma=0.02, L=2000; caveat added (pattern identical).
Per question: 638 GLOSS+2 (loss scaling) ; 639 GLOSS+1 (roofline); 640-649 OK except 645 GLOSS+1 (ring all-reduce); 650 FIXED; 651 OK; 652 FIXED; 653 GLOSS+1 (STE); 654-657 OK; 658 FIXED; 659 OK (numbers rerun); 660 FIXED; 661 OK (rerun); 662-664 OK (arithmetic checked); 665 FIXED; 666 FIXED; 667 OK (rerun, same trend; condition number differs by test matrix); 668 OK (rerun); 669 OK (rerun); 670-673 OK.
Figures: none.
Doubtful: 641, 653, 657, 673 toy numbers (not rerun, no scripts); 667 cond. number 1242 vs 1000 in my rerun.
