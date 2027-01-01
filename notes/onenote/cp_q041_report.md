WROTE Q774 -> ch01:cp-q774 (also covers Q789 and Q791; p=0.01, n=10 example: typical set is empty for eps=0.02, stronger than the source's ">=0.904")
WROTE Q775 -> ch01:cp-q775
DUP Q776 -> ch02 [20250121#56] / [20250123#57] / [20250123#66] (universal compression via types)
DUP Q777 -> ch04:iq-3 (ML vs typicality decoding; "minimum-entropy decoding" is only an extra remark there)
DUP Q778 -> ch06 [20250325#226] (volume of typical set, Gaussian shell, concentration)
DUP Q779 -> ch01:q-props [20250102#12] (three properties; why "equipartition" is also explained there)
DUP Q780 -> ch01:q-props (WLLN proof of P(A)->1)
DUP Q781 -> ch01:q-props (cardinality bounds)
DUP Q782 -> ch01:q-props (nearly equal probabilities)
WROTE Q783 -> ch01:cp-q783 (also covers Q793, epsilon- vs delta-typical)
DUP Q784 -> ch01:cp-p283
WROTE Q785 -> ch04:cp-q785
WROTE Q786 -> ch02:cp-q786
DUP Q787 -> ch01:more-chernoff / ch01:more-varentropy (finite-n behaviour, epsilon/n tradeoff)
DUP Q788 -> ch01:t47 / ch02 [20250121#52] / ch06 [20250325#226] (SMB theorem, continuous AEP)
DUP Q789 -> ch01:cp-q774
DUP Q790 -> ch06 [20250325#226] (same as Q778)
DUP Q791 -> ch01:cp-q774
DUP Q792 -> ch07:q-rdach
DUP Q793 -> ch01:cp-q783
DUP Q794 -> ch01 [20250102#13] / [20250107#14] (AEP => entropy is the compression limit)
DUP Q795 -> ch01 [20250102#13] (typical-set code, achievability)
DUP Q796 -> ch01 [20250102#13]
DUP Q797 -> ch01 [20250102#13]
WROTE Q798 -> ch01:cp-q798
Counts: WROTE 6 (ch01: 4 [Q774,Q775,Q783,Q798], ch02: 1, ch04: 1), DUP 19, SKIP 0.
Corrections: Q774/Q789/Q791 source claimed "P(A^c) >= 0.904" for p=0.01,n=10,eps=0.02; in fact no k lies in the typical window, so the typical set is empty and P(A^c)=1. Source Q774 said "p != 1/2" suffices: true only for eps small enough (made explicit). Verified numerically in cp_q041_verify.py.
Caveats: several existing chapter questions use auto labels (no explicit \label), so DUP targets cite the tag in brackets. Q777 and Q779 are borderline dups (extra remarks on min-entropy decoding / name "AEP" not written separately).
