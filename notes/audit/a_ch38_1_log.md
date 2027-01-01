# a_ch38_1 log (ch38 qa blocks 1-36)
Substantive errors:
- Q13 (fillet/chamfer): claimed the 135-degree chamfer corner has a stress singularity; true only for an internal corner (225-degree re-entrant); outer corners are not singular. FIXED.
- Q18 (overset NaN): 7^300 ~ 3e253 is not near the double limit 1.8e308; overflow occurs at 365 steps (7^365 ~ 3e308). FIXED.
- Q34/A9: error "6e-17" replaced by computed 2e-16 (below 1e-15). FIXED.
Per question:
1 OK (numbers rechecked). 2 OK (values recomputed). 3 FIXED (integral limits; removed garbled degrees/radians phrase), GLOSS+1 (p-adic). 4 OK. 5 OK (muon numbers recomputed). 6 GLOSS+1 (metric). 7 CLARIFIED (rapidity step self-contained). 8 FIXED (break-even distances flagged from memory), GLOSS+1 (skin effect); table recomputed OK. 9 OK. 10 OK. 11 OK (Planck table recomputed: 1.8e-6, 0.78%, 5.96%, 36.6%). 12 OK. 13 FIXED (above), GLOSS+1 (stress concentration factor). 14 OK. 15 OK (85.8 Hz, 134 Hz recomputed). 16 OK. 17 CLARIFIED (dangling "see below"). 18 FIXED (above). 19 CLARIFIED (fragment item 5). 20 CLARIFIED (GL symbols defined), GLOSS+1 (branch point). 21 OK. 22 CLARIFIED ("principal-value" -> principal branch). 23 OK. 24 OK. 25 OK (rotated-cut values verified by hand). 26 GLOSS+1 (Cauchy-Riemann). 27 OK. 28 OK. 29 OK (numerics recomputed). 30 OK (GL saddle recomputed). 31 OK. 32 OK. 33 OK. 34 FIXED (error value). 35 GLOSS+1 (group). 36 OK.
No figures added. Added \providecommand{\glossa} after the keybox.
