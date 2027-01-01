"""nb9: how a computer evaluates sqrt(2) and log x (ch32); Thomae 'popcorn' function (ch20)."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs, matplotlib.pyplot as plt, math
from fractions import Fraction
from mpmath import mp, mpf, sqrt as msqrt, log as mlog
mp.dps = 60; true2 = msqrt(mpf(2))
# --- sqrt(2): Newton vs bisection vs digit-by-digit (exact rational arithmetic for Newton)
x = Fraction(1); newt = []
for i in range(7): x = (x + 2/x)/2; newt.append(abs(mpf(x.numerator)/mpf(x.denominator)-true2))
lo, hi = mpf(1), mpf(2); bis = []
for i in range(30):
    m = (lo+hi)/2
    if m*m > 2: hi = m
    else: lo = m
    bis.append(abs((lo+hi)/2-true2))
print('Newton x_k:', [float(Fraction(1)) ] , 'errors', [float(e) for e in newt])
xs = Fraction(1); seq = []
for i in range(5): xs = (xs+2/xs)/2; seq.append(xs)
print('Newton iterates', [str(q) for q in seq[:3]], [float(q) for q in seq])
print('bisection error after 30 steps', float(bis[-1]), '2^-31=', 2.**-31)
# digit-by-digit integer sqrt: isqrt(2*10^(2d))
print('isqrt digits', math.isqrt(2*10**40))
# --- logarithm: argument reduction x=m*2^e then ln m = 2 atanh((m-1)/(m+1)) = 2 sum z^(2j+1)/(2j+1)
def ln_taylor(x, terms):  # naive series for ln(1+u), u=x-1
    u = x-1.; return sum((-1)**(j+1)*u**j/j for j in range(1, terms+1))
def ln_reduced(x, terms):
    m, e = math.frexp(x)  # x = m*2^e, m in [0.5,1)
    m *= 2; e -= 1       # m in [1,2)
    if m > math.sqrt(2): m /= 2; e += 1  # m in [0.707,1.414]
    z = (m-1)/(m+1); s = sum(z**(2*j+1)/(2*j+1) for j in range(terms)); return 2*s + e*math.log(2)
x0 = 1.9; ref = float(mlog(mpf(x0))); terms = np.arange(1, 25)
e1 = [max(abs(ln_taylor(x0, t)-ref), 1e-17) for t in terms]
e2 = [max(abs(ln_reduced(x0, t)-ref), 1e-17) for t in range(1, 25)]
x1 = 1234567.0; ref1 = float(mlog(mpf(x1))); e3 = [max(abs(ln_reduced(x1, t)-ref1), 1e-17) for t in range(1, 25)]
print('ln(1.9) ref', ref, 'naive 10 terms err', e1[9], 'reduced 3 terms err', e2[2], 'reduced 5 terms', e2[4]); m, e = math.frexp(x1); print('1234567 = ', m*2, '* 2^', e-1)
print('ln(1234567) ref', ref1, 'reduced 6 terms err', e3[5])
fig, a0 = plt.subplots(figsize=(4.6, 3.2))
a0.semilogy(range(1, 8), np.maximum(newt, 1e-60), 'ko-', label='Newton'); a0.semilogy(range(1, 31), bis, 'r--', label='bisection'); a0.set_ylim(1e-50, 1)
a0.set_xlabel('iteration'); a0.set_ylabel('$|x_k-\\sqrt{2}|$'); a0.legend(loc='lower left')
fig.tight_layout(); fs.save(fig, 'ch32_note_sqrt', params=dict(note='Newton with exact rationals, bisection'))
fig, a1 = plt.subplots(figsize=(4.9, 3.2))
a1.semilogy(terms, e1, 'ko-', ms=3, label='naive series of $\\ln(1+u)$, $x=1.9$'); a1.semilogy(terms, e2, 'r--s', ms=3, label='after range reduction, $x=1.9$'); a1.semilogy(terms, e3, 'b-.^', ms=3, label='after range reduction, $x=1234567$')
a1.set_xlabel('number of series terms'); a1.set_ylabel('absolute error of $\\ln x$'); a1.legend(loc='lower left', fontsize=7.5); a1.set_ylim(1e-17, 10)
fig.tight_layout(); fs.save(fig, 'ch32_note_log', params=dict(x0=x0, x1=x1))
# --- Thomae
from math import gcd
qmax = 40; pts = [(p/q, 1/q) for q in range(1, qmax+1) for p in range(0, q+1) if gcd(p, q) == 1]
fig, ax = plt.subplots(1, 2, figsize=(9, 3.2))
ax[0].plot(*zip(*pts), 'k.', ms=3); ax[0].axhline(0.1, color='r', ls='--'); ax[0].set_xlabel('$x$'); ax[0].set_ylabel('$f(x)$ (rationals with $q\\leq40$)'); ax[0].text(0.03, 0.9, '(a)', transform=ax[0].transAxes)
for m_ in (5, 10, 20): print('points of [0,1] with f>=1/%d:' % m_, sum(1 for q in range(1, m_+1) for p in range(0, q+1) if gcd(p, q) == 1))
x0 = math.sqrt(2)-1; qm = 600; pts2 = [(p/q, 1/q) for q in range(1, qm+1) for p in range(int((x0-0.03)*q), int((x0+0.03)*q)+2) if gcd(p, q) == 1 and abs(p/q-x0) < 0.03]
ax[1].plot(*zip(*pts2), 'k.', ms=3); ax[1].axvline(x0, color='r', ls='--'); ax[1].set_xlabel('$x$ near $\\sqrt{2}-1$'); ax[1].set_ylabel('$f(x)$ ($q\\leq600$)'); ax[1].set_ylim(0, 0.06); ax[1].text(0.03, 0.9, '(b)', transform=ax[1].transAxes)
for dlt in (0.03, 0.01, 0.003): print('max f within', dlt, 'of sqrt2-1 (q<=600):', max([1/q for q in range(1, qm+1) for p in range(int((x0-dlt)*q), int((x0+dlt)*q)+2) if gcd(p, q) == 1 and 0 < abs(p/q-x0) < dlt] or [0]))
fig.tight_layout(); fs.save(fig, 'ch20_note_popcorn', params=dict(qmax=qmax, qm=qm))
# Cantor pairing: first rationals enumeration
print('Calkin-Wilf first 10:', end=' ')
a = Fraction(1); seqq = []
for i in range(10): seqq.append(a); a = 1/(2*int(a)-a+1)
print([str(q) for q in seqq])
