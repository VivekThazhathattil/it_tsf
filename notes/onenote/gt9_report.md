# gt9 report (S17, S18): all in ch36; 38 questions written, 0 exact DUP, 10 interview-tagged, 4 figures
Partial overlaps handled by a more specific question that links the existing label: ch36:percolation (random f_c; GT17#3 targeted), ch36:sis (GT18#6,#7), ch36:sir (GT18#4,#5,#13), ch36:msf (GT18#1,#19), ch36:consensus (GT18#15,#22), ch36:cascade (GT18#11,#14), ch36:temporal / ch36:multilayer (GT18#25,#26), GT6 May criterion (GT18#23, in words).
Figures: figures/ch36_gt_attack.pdf (scripts/fig_gt9_attack.py), ch36_gt_interdep.pdf (fig_gt9_interdep.py), ch36_gt_ising.pdf (fig_gt9_ising.py), ch36_gt_kuramoto.pdf (fig_gt9_kuramoto.py).
## S17
1 -> ch36:gt-17-1 | 2 -> gt-17-1 | 3 -> gt-17-2 | 4 -> gt-17-2 | 5 -> gt-17-2 | 6 -> gt-17-2 | 7 -> gt-17-3 (random: DUP-linked ch36:percolation) | 8 -> gt-17-3
9 -> gt-17-4 | 10 -> gt-17-4 | 11 -> gt-17-4 | 12 -> gt-17-5 | 13 -> gt-17-6 | 14 -> gt-17-6 | 15 -> gt-17-5, gt-17-7 | 16 -> gt-17-5
17 -> gt-17-8 (also gt-18-12) | 18 -> gt-17-9 | 19 -> gt-17-10 | 20 -> gt-17-11 | 21 -> gt-17-1, gt-17-11 | 22 -> gt-17-12
## S18
1 -> gt-18-1 | 2 -> gt-18-1 | 3 -> gt-18-1 | 4 -> gt-18-1 | 5 -> gt-18-2 | 6 -> gt-18-3 | 7 -> gt-18-3 | 8 -> gt-18-5 (percolation mapping: DUP-linked ch36:sir)
9 -> gt-18-6 (DUP-linked ch36:sis) | 10 -> gt-18-9 | 11 -> gt-18-6 | 12 -> gt-18-7 | 13 -> gt-18-7 | 14 -> gt-18-4 | 15 -> gt-18-8 | 16 -> gt-18-10
17 -> gt-18-11 | 18 -> gt-18-12 | 19 -> gt-18-14 | 20 -> gt-18-13 | 21 -> gt-18-15, gt-18-16 | 22 -> gt-18-17 | 23 -> gt-18-18
24 -> gt-18-19 | 25 -> gt-18-20 | 26 -> gt-18-21 | 27 -> gt-18-22 (undirected: DUP-linked ch36:consensus) | 28 -> gt-18-23, gt-18-19 | 29 -> gt-18-24 | 30 -> gt-18-25, gt-18-26
## Caveats
- Literature values quoted without re-derivation: 2D percolation exponents and p_c=0.5927 (simulation agrees), Sood-Redner voter scaling, Chatterjee-Durrett zero threshold, contact-process lambda_c~1.65 (my ring simulation only brackets 1.55-1.75), Onsager T_c, Buldyrev 2.4554 (reproduced 2.456).
- Not simulated (stated as such in text): scale-free interdependent fragility, activity-driven aggregated-network threshold, awareness-multiplex results.
- Kuramoto on networks: K_c~1/lambda_1 estimate is only a lower guide in my single-run simulation (ER onset ~1.5 K_c, BA ~4 K_c).
