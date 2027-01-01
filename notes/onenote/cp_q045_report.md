# cp_q045 report (Q861..Q885)
DUP Q861 -> ch02:[20250121#52] (Shannon-McMillan, also #54 Breiman; ch01 t47) (no labels on those ch02 blocks; identified by tag)
DUP Q862 -> ch02:[20250116#51] (two definitions, existence of rate)
DUP Q863 -> ch02:[20250116#51] + ch02:cp-p291 (where stationarity enters is covered; Q866 adds non-stationary failures)
WROTE Q864 -> ch02:cp-q864
DUP Q865 -> ch02:[20250121#55] (Markov entropy rate, both definitions)
WROTE Q866 -> ch02:cp-q866
WROTE Q867 -> ch02:cp-q867
DUP Q868 -> ch20:note-20241003-31 (strict vs wide-sense stationarity)
WROTE Q869 -> ch02:cp-q869
DUP Q870 -> ch02:cp-q864 (i.i.d. as stationary special case, rate comparison)
WROTE Q871 -> ch02:cp-q871
WROTE Q872 -> ch02:cp-q872
DUP Q873 -> ch02:cp-q867 (predictability and compressibility)
WROTE Q874 -> ch02:cp-q874
WROTE Q875 -> ch02:cp-q875
DUP Q876 -> ch02:cp-q867 (Markov source coding with context)
WROTE Q877 -> ch02:cp-q877
WROTE Q878 -> ch02:cp-q878
WROTE Q879 -> ch02:cp-q879
DUP Q880 -> ch02:iq-2 (why no closed form for HMM rate, belief state)
DUP Q881 -> ch02:iq-2 (HMM rate as conditional-entropy limit, sandwich bounds) and ch02:[20250116#51]
DUP Q882 -> ch02:cp-q884 (hidden vs observed process)
WROTE Q883 -> ch02:cp-q883
WROTE Q884 -> ch02:cp-q884
WROTE Q885 -> ch02:cp-q885
Counts: WROTE 14, DUP 10, SKIP 0 (all in ch02).
Corrections to source answers: Q866: source suggested the conditional terms might converge while the block average misbehaves; false (Cesaro), so the two limits never both exist and differ; added a neither-limit-exists example. Q872: source called "H(Xn)=1, block entropy 1" fine; Q884: source said H(Y) may be smaller in the noisy case "in some cases" kept, with explicit bounds added. Q883: Baum-Welch does not itself compute the entropy rate (clarified).
Numbers verified in notes/onenote/cp_q045_verify.py (exact enumeration up to n=18, Monte Carlo N=1e6). Caveat: ch02 blocks [20250116#51], [20250121#52], [20250121#55] have no \label, so DUP targets are given by tag.
