# a_ch37_2 log (ch37, qa 48-94: IQ37#7 .. AIQG#29)
Substantive errors: AIQG#16 (ai-g1) wait time: 2nd request of cost 3000 misses 2000 tokens (not 1000); text fixed, result 2.0 s was right.
Other fixes: IQ37#9 "25% more than bound" -> 25-30% (measured 1.25, 1.31); JQ37#2 Zipf setup specified (10^4 keys reproduces 0.34/0.66/0.86); JQ37#13 added seed-variation note; AIQD#48 added exact queueing-theory check (FCFS 5.67, priority 1.89/12.6, p99 29.6 vs 37.9 simulated tail noisy); AIQG#19 fixed-delay 5900 attempts flagged (synchronised theory 5500; not re-derived, left for user).
Gloss: JQ37#3 amortised; JQ37#1 wait-for graph; JQ37#15 Merkle DAG; AIQD#49 Little's law.
Verified OK (recomputed or analytically checked): IQ37#7,8,9,10; JQ37#1-12,14-16; AIQD#45-47,49-51; AIQF#39-43 (Erlang C, availability, retries, hedging); AIQG#17,18,20-29.
Figures: none.
