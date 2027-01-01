WROTE Q914 -> ch01:cp-q914
DUP Q909 -> ch01:20250109#33 (no label; classes of codes)
DUP Q910 -> ch08:Assignment-2.4#312 and ch01:20250109#33 (prefix-free => UD with {0,01,011} example)
DUP Q911 -> ch01:q-kraft
DUP Q912 -> ch01:q-kraft (part c, McMillan)
DUP Q913 -> ch01:cp-p338 (and ch01:lec-p2-2)
DUP Q915 -> ch01:20250116#34 (Huffman optimality)
DUP Q916 -> ch01:q-kraft (part c: nothing gained beyond prefix-free)
DUP Q917 -> ch01:cp-p347 (Sardinas-Patterson)
DUP Q918 -> ch01:q-kraft (part c) and ch01:20250116#39
DUP Q919 -> ch01:q-kraft
DUP Q920 -> ch01:q-kraft
DUP Q921 -> ch01:q-kraft
DUP Q922 -> ch01:q-kraft
DUP Q923 -> ch01:q-kraft (part c)
DUP Q924 -> ch01:q-kraftconv
WROTE Q925 -> ch01:cp-q925
DUP Q926 -> ch01:more4-gallager and ch01:20250116#39
WROTE Q928 -> ch01:cp-q928
WROTE Q929 -> ch01:cp-q929
DUP Q927 -> ch01:20250109#33 (table with {0,01,011}, {0,01,10})
DUP Q930 -> ch01:20250116#39 and ch08:IQ08#1 (integer bottleneck), ch21:IQ21#2 (arithmetic coding)
WROTE Q931 -> ch01:cp-q931
DUP Q932 -> ch01:q-thm
DUP Q933 -> ch01:q-kraftconv and ch01:20250116#38/#39 (lower bound, ceil lengths, H<=L<H+1, blocks)
Corrections: Q910 source first used a non-UD example ({0,01,011}) and then flip-flopped; Q913/Q920/Q927 source claims {0,01} parses ``whenever possible'' loosely (fine); Q928 source treated the repair as a heuristic; Q931 source conflated Shannon-Fano splitting with Shannon code lengths ceil(-log p) (fixed, with counterexample). Q925 source's claim that ``Huffman minimises over the Kraft set'' kept as full-tree argument.
Verification: notes/onenote/cp_q047_verify.py (Huffman lengths, Kraft sums, parse uniqueness for {0,01,11}, Shannon-Fano 2.31 vs Huffman 2.30).
Caveat: nearly all of this batch duplicates the existing Kraft/Huffman block of ch01.
