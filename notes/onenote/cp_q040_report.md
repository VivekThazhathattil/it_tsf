# cp_q040 report (Q749..Q773)
WROTE Q753 -> ch01:cp-q753
WROTE Q756 -> ch01:cp-q756
WROTE Q758 -> ch01:cp-q758
WROTE Q762 -> ch02:cp-q762
WROTE Q763 -> ch01:cp-q763
WROTE Q771 -> ch01:cp-q771
DUP Q749 -> ch01:20250102#10 (AEP statement)
DUP Q750 -> ch01:q-props
DUP Q751 -> ch01:q-props (item 3, WLLN/Chebyshev proof)
DUP Q752 -> ch01:q-props
DUP Q754 -> ch01:q-thm / ch01:20250102#13 (source coding theorem proof)
DUP Q755 -> ch04:20250305#162 (joint typicality random coding)
DUP Q757 -> ch01:t47 (SMB; non-ergodic case ch01:20250116#44)
DUP Q759 -> ch06:20250327#238 (continuous typical set, volume 2^{nh})
DUP Q760 -> ch17:sw-ach
DUP Q761 -> ch01:t41
DUP Q764 -> ch01:20250102#11
DUP Q765 -> ch01:q-props
DUP Q766 -> ch01:q-props (item 3 incl. Chebyshev bound and example)
DUP Q767 -> ch01:q-props
DUP Q768 -> ch01:cp-q753
DUP Q769 -> ch01:q-thm / ch01:20250102#13
DUP Q770 -> ch04:20250305#162 and ch17:sw-ach
DUP Q772 -> ch01:t47, ch06:20250327#238, ch01:t41
DUP Q773 -> ch02:cp-q762
Corrections: Q762 source says typical set ~ near p; made explicit that the weak set also contains far-away types (e.g. (1/2,1/2,0) for p=(1/2,1/4,1/4)). Q758/Q771 source quoted l_n ~ nH+sqrt(nV)Q^{-1}; checked numerically for Ber(0.1), n=100: normal approx overshoots exact minimum by about 5 bits, stated in answer. Q763 source claimed all-zero atypical; added threshold eps<0.0663 and that the typical set is empty for eps=0.05, n=50.
Caveat: several existing ch01 notebook items have no \label (cited by tag). Numbers verified with numpy/scipy (script in scratchpad, not in repo).
