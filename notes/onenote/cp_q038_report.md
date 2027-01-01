# cp_q038 report (Q700..Q724)
WROTE Q700 -> ch02:cp-q700
WROTE Q701 -> ch20:cp-q701
WROTE Q702 -> ch20:cp-q702
WROTE Q703 -> ch20:cp-q703
WROTE Q704 -> ch20:cp-q704
DUP Q705 -> ch01:q-concave (concavity of H via -t log t; the Hessian proof is not in the existing answer)
DUP Q706 -> ch01:q-concave (joint entropy is entropy of the pair pmf)
WROTE Q707 -> ch20:cp-q707
DUP Q708 -> ch20:more-miconvex (also ch04 block 20250222#119)
WROTE Q709 -> ch20:cp-q709
DUP Q710 -> ch02 block [20250128#75] (no label; joint convexity of D)
WROTE Q711 -> ch20:cp-q711
DUP Q712 -> ch20:jensen
WROTE Q713 -> ch20:cp-q713
WROTE Q714 -> ch20:cp-q714
WROTE Q715 -> ch06:cp-q715
WROTE Q716 -> ch20:cp-q716
WROTE Q717 -> ch20:cp-q717
WROTE Q718 -> ch20:cp-q718
WROTE Q719 -> ch04:cp-q719
WROTE Q720 -> ch20:cp-q720
DUP Q721 -> ch20:fano
DUP Q722 -> ch20:fano
DUP Q723 -> ch20:fano
WROTE Q724 -> ch20:cp-q724
## Corrections to source answers
- Q700: the type-class decomposition is algebra, not log-sum; fixed the garbled "Q^n(T(P))<=1" to the e^{-nD} bounds.
- Q703: Mrs. Gerber lemma stated correctly (convexity of u -> h(h^{-1}(u)*p)); EPI is not a log-sum corollary.
- Q704: Klein's inequality is the analogue of D>=0; joint convexity needs Lieb.
- Q701/Q714: EM/ELBO need only D>=0; IB is non-convex.
## Caveats
Numerics verified in python (BA run, Renyi alpha=3 counterexample, Fano M=1024). Q705 Hessian proof omitted as DUP (ch01 gives the equivalent second-derivative proof). Fano derivation in Q724 only restates weaker forms; M-1 vs M denominators handled.
