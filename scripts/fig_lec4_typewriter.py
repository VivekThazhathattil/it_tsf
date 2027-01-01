"""Batch lec4: noisy typewriter with stay probability 1-p (capacity log5-h(p)), checked by Blahut-Arimoto; die composition check; threshold-0 example."""
import os, sys, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
from math import lgamma
h = lambda p: 0.0 if p in (0, 1) else -p*np.log2(p)-(1-p)*np.log2(1-p)
def ba(W, it=2000):
    n = W.shape[0]; q = np.ones(n)/n
    for _ in range(it):
        py = q@W
        d = np.array([np.sum(W[i][W[i] > 0]*np.log2(W[i][W[i] > 0]/py[W[i] > 0])) for i in range(n)])
        q = q*np.exp2(d); q /= q.sum()
    py = q@W
    return sum(q[i]*np.sum(W[i][W[i] > 0]*np.log2(W[i][W[i] > 0]/py[W[i] > 0])) for i in range(n))
def W5(p):
    W = np.zeros((5, 5))
    for i in range(5): W[i, i] = 1-p; W[i, (i+1) % 5] += p
    return W
for p in (0, 0.1, 0.25, 0.5, 0.75, 0.9):
    print('p=%.2f h=%.4f formula %.4f BA %.4f' % (p, h(p), np.log2(5)-h(p), ba(W5(p))))
ps = np.linspace(0, 1, 401); Cp = np.log2(5)-np.array([h(p) for p in ps])
fig, ax = plt.subplots()
ax.plot(ps, Cp, 'k-', label=r'$C(p)=\log_25-h(p)$')
for p in (0.1, 0.25, 0.5): ax.plot([p], [ba(W5(p))], 'ro', mfc='none')
ax.plot([], [], 'ro', mfc='none', label='Blahut-Arimoto')
ax.axhline(0.5*np.log2(5), color='b', ls='--', label=r'zero-error capacity $C_0=1.161$')
ax.axhline(1, color='g', ls=':', label='1 bit (single-letter zero-error)')
ax.set_xlabel('probability $p$ of the next letter being printed'); ax.set_ylabel('bit per use'); ax.set_ylim(0.9, 3.3); ax.legend(loc='upper center', ncol=1)
fs.save(fig, 'ch09_lec_typewriterp', params=dict(letters=5)); plt.close(fig)
# die: exact integer maximiser of the multinomial probability, n=100, mean 5 (counts n1..n6)
n = 100; best = (-1e9, None)
lg = [lgamma(k+1) for k in range(n+2)]
for n6 in range(n+1):
 for n5 in range(n+1-n6):
  for n4 in range(n+1-n6-n5):
   for n3 in range(n+1-n6-n5-n4):
    r = n-n3-n4-n5-n6; m = 500-(3*n3+4*n4+5*n5+6*n6)-r
    n2 = m
    n1 = r-n2
    if n2 < 0 or n1 < 0: continue
    c = (n1, n2, n3, n4, n5, n6)
    lp = lg[n]-sum(lg[k] for k in c)-n*np.log(6)
    if lp > best[0]: best = (lp, c)
print('die exact max composition', best[1], 'log2 prob', best[0]/np.log(2))
from scipy.optimize import brentq
f = lambda b: sum(i*np.exp(b*i) for i in range(1, 7))/sum(np.exp(b*i) for i in range(1, 7))-5
b = brentq(f, 0, 3); P = np.exp(b*np.arange(1, 7)); P /= P.sum(); print('beta', b, 'P*', P.round(4), '100P*', (100*P).round(2))
D = lambda Q, R: sum(q*np.log2(q/r) for q, r in zip(Q, R) if q > 0)
U = np.ones(6)/6
for nm, Q in (('P*', P), ('80/20', np.array([.2, 0, 0, 0, 0, .8])), ('33/34/33', np.array([0, 0, 0, .33, .34, .33])), ('exact', np.array(best[1])/100)):
    print(nm, 'D(Q||U)=%.4f' % D(Q, U), 'mean', (Q*np.arange(1, 7)).sum())
# D(P||Phat) with Phat the empirical law is the wrong objective: its minimum over P is 0 at P=Phat (any Phat)
Ph = np.array(best[1])/100; print('D(Ph||Ph)=', D(Ph, Ph))
# threshold-0 toy example
P0 = np.array([.7, .3]); P1 = np.array([.4, .6]); print('ratios', P1/P0, 'D1(ratio>=1)=', np.where(P1/P0 >= 1)[0], 'P0(D1)', P0[1], 'P1(D1^c)', P1[0])
