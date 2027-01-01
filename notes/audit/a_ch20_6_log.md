# Audit log a_ch20_6: ch20, qa blocks 251-300 (lines ~3230-3683)
Numerics rechecked (python): entropy ratio 0.863, Weyl C(k) values, 2/(Delta T)=0.0048, F_2 free for all 39364 reduced words (len 1-9), SO(3) second moment MC, harmonic series variance, natural density 2/3 and 1/3, capacity 1.161 bit. All agree.

## Substantive errors / corrections first
- 281 (comp-p4-31): claimed completion "smaller than the power set because of cardinality"; both have cardinality 2^c. FIXED: proper subset, same cardinality.
- 276 (comp-p4-26): "Weakening to countable additivity" is wrong direction. FIXED: strengthening.
- 277 (comp-p4-27): "possible exactly when the group contains a paradoxical subgroup" overstated (free subgroup is only sufficient). FIXED; garbled "smallest group example" sentence rewritten.
- 287 (comp-p4-37): "explicit" non-Borel Lebesgue set needs choice. FIXED wording.
- 275 (comp-p4-25): round jet is axisymmetric, not isotropic. FIXED.
- 273 (comp-p4-22): overclaim "every set met in applications can be handled without it"; Solovay model flagged as needing an inaccessible. FIXED/softened.

## Per question (order in file)
251 CLARIFIED (mutual information defined). 252 GLOSS+1 (invariant sigma-algebra); FIXED "exactly 0.500" to three decimals. 253 GLOSS+1 (Liouville). 254 GLOSS+2 (mixing, spectral measure no atoms). 255 OK. 256 OK. 257 GLOSS+1 (Weyl equidistribution); numbers verified. 258 CLARIFIED (translation mod 1) GLOSS+1 (Vitali). 259 GLOSS+1 (finitely additive). 260 OK. 261 OK. 262 GLOSS+1 (pushforward). 263 OK. 264 GLOSS+1 (free group); numeric check restated precisely. 265 GLOSS+1 (tail events); simulation consistent (1.65 vs 1.645 on rerun). 266 OK. 267 OK. 268 OK. 269 OK. 270 OK. 271 OK. 272 OK. 273 FIXED (see above). 274 OK. 275 FIXED. 276 FIXED. 277 FIXED, GLOSS+1 (amenable). 278 OK. 279 OK. 280 OK. 281 FIXED. 282 CLARIFIED (R defined, flagged heuristic). 283 OK. 284 OK. 285 OK (Ulam statement standard, from memory). 286 OK. 287 FIXED. 288 OK. 289 OK. 290 OK. 291 FLAGGED "quoted from memory" (Pawlikowski). 292 OK. 293 OK. 294 OK. 295 OK. 296 OK. 297 OK. 298 OK. 299 OK (Haar Jacobians checked by hand; SO(3) MC max deviation 8.7e-4 for 4e5 samples, text says 1.3e-3, consistent). 300 GLOSS+1 (Banach limits), FIG audit_natdensity (scripts/fig_audit_ch20_natdensity.py, figures/ch20_audit_natdensity.pdf, label ch20:fig-audit-natdensity).
