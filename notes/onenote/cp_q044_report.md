# cp_q044 report (Q849..Q860)
DUP Q849 -> ch01:q-props
WROTE Q850 -> ch01:cp-q850
WROTE Q851 -> ch02:cp-q851
WROTE Q852 -> ch02:cp-q852
DUP Q853 -> ch02 block [20250116#51] (entropy rate existence for stationary sources; that block has no \label)
WROTE Q854 -> ch02:cp-q854
DUP Q855 -> ch02:cp-p292
WROTE Q856 -> ch02:cp-q856
WROTE Q857 -> ch01:cp-q857
WROTE Q858 -> ch06:cp-q858
WROTE Q859 -> ch04:cp-q859
DUP Q860 -> ch02:cp-q852 (intuition of uncertainty generation is folded into Q852's answer)
Corrections/caveats: Q850 source implied heavy tails per se break AEP; clarified that infinite entropy is the real condition (finite-entropy heavy tails still satisfy AEP). Q851 source wrote large deviation of -(1/n)log p(X^n) loosely; I used Sanov for the empirical measure. Q858 Gaussian formula: S normalised so (1/2pi)\int S = variance. Numerics checked: truncated entropies for 1/(k log^2 k), non-stationary block example oscillating 1/3..2/3, h_b(0.1)=0.469.
