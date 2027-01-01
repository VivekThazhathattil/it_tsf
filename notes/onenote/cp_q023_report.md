# cp_q023 report (Q382..Q402)
WROTE Q382 -> ch41:cp-q382
WROTE Q383 -> ch41:cp-q383
WROTE Q384 -> ch41:cp-q384
WROTE Q385 -> ch41:cp-q385
WROTE Q386 -> ch41:cp-q386
DUP Q387 -> ch41:cp-q232 (staged in cp_q014: PDE type vs numerical strategy, explicit/implicit for elliptic/parabolic/hyperbolic)
WROTE Q388 -> ch41:cp-q388
WROTE Q389 -> ch41:cp-q389
WROTE Q390 -> ch41:cp-q390
WROTE Q391 -> ch41:cp-q391
WROTE Q392 -> ch41:cp-q392
WROTE Q393 -> ch41:cp-q393
WROTE Q394 -> ch41:cp-q394
WROTE Q395 -> ch41:cp-q395
WROTE Q396 -> ch41:cp-q396
WROTE Q397 -> ch41:cp-q397
WROTE Q398 -> ch41:cp-q398
WROTE Q399 -> ch41:cp-q399
WROTE Q400 -> ch41:cp-q400
WROTE Q401 -> ch41:cp-q401
WROTE Q402 -> ch41:cp-q402

## Corrections to source answers
- Q384: source gave the FTCS fourth-derivative coefficient with reversed sign (alpha^2 dt/2 - alpha dx^2/12); correct is alpha dx^2/12 - alpha^2 dt/2 (as in the source's own Q386). Also oscillations: monotone decay needs r<=1/4 (G<0 beyond), not only r<=1/2.
- Q386: source said mu>0 (r<1/6) gives extra smoothing; for u_t = a u_xx + mu u_xxxx, mu>0 is anti-diffusive (slower decay), mu<0 (r>1/6) adds smoothing; r=1/6 kills the leading error (verified order 4).
- Q385: source suggested dt~dx refinement; impossible for FTCS (stability forces dt=O(dx^2)). Added r=1/6 test (order 4).
- Q395/Q399: source claims BE over-damps heat modes; in fact 1/(1+x) > exp(-x), so BE decays every heat mode too slowly (verified); over-damping applies to oscillatory problems. Wording adjusted.
- Q400: one-step local error of BE is C dt^2 (source wrote C dt); step-size exponent -1/2 unchanged.
- Q393: added fact that BTCS Jacobi rate is 4r/(1+4r) (verified), so Jacobi is fine for moderate r.
## Caveats
- Q395 and Q394/Q390 and ch15:more6-cn (BE vs CN spectral heat equation) are related but written as distinct (different scheme focus/tasks); Q395 overlaps ch15 partially in the g_BE->0 result.
- Numerics checked in notes/onenote/cp_q023_verify.py.
