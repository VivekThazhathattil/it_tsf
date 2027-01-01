# cp_q087 report (Q1764..Q1788)
WROTE Q1764 -> ch29:cp-q1764
WROTE Q1765 -> ch10:cp-q1765
WROTE Q1766 -> ch10:cp-q1766
WROTE Q1767 -> ch10:cp-q1767
WROTE Q1768 -> ch29:cp-q1768
WROTE Q1769 -> ch29:cp-q1769
WROTE Q1770 -> ch29:cp-q1770
DUP Q1771 -> ch29:note-20241016-14
DUP Q1772 -> ch29:more-k41dimensional
WROTE Q1773 -> ch29:cp-q1773
WROTE Q1774 -> ch32:cp-q1774
WROTE Q1775 -> ch29:cp-q1775
DUP Q1776 -> ch20:c2-p48
DUP Q1777 -> ch20:moments
WROTE Q1778 -> ch20:cp-q1778
WROTE Q1779 -> ch11:cp-q1779
DUP Q1780 -> ch29:more-intermittency
DUP Q1781 -> ch20:note-20241006-35
WROTE Q1782 -> ch32:cp-q1782
WROTE Q1783 -> ch11:cp-q1783
WROTE Q1784 -> ch20:cp-q1784
WROTE Q1785 -> ch11:cp-q1785
DUP Q1786 -> ch29:more-intermittency (also ch29:ps-t1)
WROTE Q1787 -> ch29:cp-q1787
DUP Q1788 -> ch29:k62
## Corrections / caveats
- Q1779/Q1783: source says near-wall skewness of u' is negative (ejections dominate); measured S_u is POSITIVE for y+ < ~15 (consistent with ch11 illustrative profile), zero near y+~15, mildly negative farther out. Values quoted are rounded literature values, not recomputed.
- Q1785: source's reflection-symmetry argument is heuristic; reworded, v' near-wall asymmetry stated without sign/value.
- Q1769: source E=4*pi*k^2*Phi; correct isotropic relation is E=2*pi*k^2*Phi_ii (convention caveat noted).
- Q1774: source quotes DNS "N ~ Re^{9/4}" as cost; that is grid points, total cost ~ Re^3 (fixed).
- Q1782: Gaussian flatness-estimator std is sqrt(24/N) (checked by Monte Carlo).
- Q1765: added mean advection (zero in channel, leading term in free shear flows), missing in the source.
- DUPs: Q1788 and Q1780/1786 are judged duplicates of existing questions on refined similarity (K62), flatness/intermittency and scale dependence; Q1786's spatial-vs-temporal distinction is the only part not covered elsewhere.
- Verification script: notes/onenote/cp_q087_verify.py (numbers in Q1764, 1767, 1768, 1773, 1774, 1775, 1778, 1782, 1784 checked). No figures.
