"""Round 4 figures for ch16: rectangle trap, cloud decoding, power-space feasibility, three MACs."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs
from figstyle import plt, LS
Cf = lambda x: 0.5*np.log2(1+x)
# 1 rectangle vs pentagon
p1, p2 = 10., 4.
c1, c2, cs = Cf(p1), Cf(p2), Cf(p1+p2)
print('C1,C2,Csum', c1, c2, cs, 'corners', Cf(p1/(1+p2)), Cf(p2/(1+p1)))
fig, ax = plt.subplots()
ax.plot([0, c1, c1, 0, 0], [0, 0, c2, c2, 0], 'r--', label='wrong: rectangle $C_1\\times C_2$')
A = (c1, cs-c1); B = (cs-c2, c2)
ax.fill([0, c1, c1, cs-c2, 0], [0, 0, cs-c1, c2, c2], color='0.85')
ax.plot([0, c1, c1, cs-c2, 0], [0, 0, cs-c1, c2, c2], 'k-', label='capacity region (pentagon)')
ax.plot([c1], [c2], 'rs'); ax.annotate('claimed $(C_1,C_2)$', (c1, c2), (1.05, 1.5), fontsize=9, arrowprops=dict(arrowstyle='->'))
ax.plot([1.7], [1.1], 'b^'); ax.annotate('$(1.7,1.1)$: sum $2.8>1.953$', (1.7, 1.1), (0.55, 0.45), fontsize=9, arrowprops=dict(arrowstyle='->'))
ax.plot([A[0], B[0]], [A[1], B[1]], 'ko')
ax.set_xlabel('$R_1$ (bit per channel use)'); ax.set_ylabel('$R_2$ (bit per channel use)'); ax.set_xlim(0, 2.0); ax.set_ylim(0, 1.75)
ax.legend(loc='upper left', fontsize=8); fig.tight_layout()
fs.save(fig, 'ch16_more4_rect', params=dict(p1=p1, p2=p2))
# 2 cloud decoding
P, N1, N2 = 10., 1., 4.
al = np.linspace(0, 1, 401)
R2 = Cf((1-al)*P/(al*P+N2)); R1s = Cf(al*P/N1); R1n = Cf(al*P/(N1+(1-al)*P))
for a in (0.2, 0.5, 0.8):
    print('alpha', a, 'R1 sic', Cf(a*P/N1), 'R1 noise', Cf(a*P/(N1+(1-a)*P)), 'R2', Cf((1-a)*P/(a*P+N2)),
          'cloud SNR at rx1', (1-a)*P/(a*P+N1), 'rx2', (1-a)*P/(a*P+N2))
fig, ax = plt.subplots()
ax.plot(R1s, R2, 'k-', label='strong user decodes the cloud first (capacity)')
ax.plot(R1n, R2, 'r--', label='strong user treats the cloud as noise')
for a, m in ((0.2, 'o'), (0.5, 's'), (0.8, '^')):
    ax.plot(Cf(a*P/N1), Cf((1-a)*P/(a*P+N2)), 'k'+m); ax.plot(Cf(a*P/(N1+(1-a)*P)), Cf((1-a)*P/(a*P+N2)), 'r'+m)
ax.set_xlabel('strong-user rate $R_1$ (bit/use)'); ax.set_ylabel('weak-user rate $R_2$ (bit/use)')
ax.legend(loc='upper right'); ax.set_xlim(0, 1.9); fig.tight_layout(); fs.save(fig, 'ch16_more4_cloud', params=dict(P=P, N1=N1, N2=N2))
# 3 power-space feasibility
R1t, R2t = 1.0, 0.8
a, b, s = 2**(2*R1t)-1, 2**(2*R2t)-1, 2**(2*(R1t+R2t))-1
print('thresholds', a, b, s, 'TIN product', a*b)
fig, ax = plt.subplots()
x = np.linspace(0, 15, 400)
ax.fill_between(x, np.maximum(b, np.maximum(s-x, 0)), 15, where=x >= a, color='0.85')
ax.axvline(a, color='b', ls='-.', label='$p_1\\geq%.2f$' % a); ax.axhline(b, color='r', ls='--', label='$p_2\\geq%.3f$' % b)
ax.plot(x, s-x, 'k-', label='$p_1+p_2\\geq%.2f$' % s)
ax.plot([a, s-b], [s-a, b], 'ko')
t = np.linspace(0, 15, 400)
ax.plot(t, b*(1+t), 'c:', label='TIN user 2: $p_2\\geq %.2f(1+p_1)$' % b); ax.plot(a*(1+t), t, 'm-.', label='TIN user 1: $p_1\\geq %.0f(1+p_2)$' % a)
ax.set_xlim(0, 15); ax.set_ylim(0, 15); ax.set_xlabel('$p_1=P_1/N$'); ax.set_ylabel('$p_2=P_2/N$')
ax.legend(loc='upper right', fontsize=8); fig.tight_layout(); fs.save(fig, 'ch16_more4_powerspace', params=dict(R1=R1t, R2=R2t))
# 4 three MACs with same single-user capacities (1,1)
fig, ax = plt.subplots()
ax.plot([0, 1, 1, 0, 0], [0, 0, 1, 1, 0], 'k-', label='separate outputs $Y=(X_1,X_2)$: sum $2$')
ax.plot([0, 1, 1, 0.5, 0, 0], [0, 0, 0.5, 1, 1, 0], 'r--', label='binary adder $Y=X_1+X_2$: sum $3/2$')
ax.plot([0, 1, 0, 0], [0, 0, 1, 0], 'b-.', label='modulo-2 adder $Y=X_1\\oplus X_2$: sum $1$')
ax.set_xlabel('$R_1$ (bit per channel use)'); ax.set_ylabel('$R_2$ (bit per channel use)'); ax.set_xlim(0, 1.1); ax.set_ylim(0, 1.6)
ax.legend(loc='upper center', fontsize=8); fig.tight_layout(); fs.save(fig, 'ch16_more4_threemac')
# check by brute-force mutual information for the adder and xor
import itertools
def sumcap(f):
    from collections import Counter
    py = Counter(); 
    for x1, x2 in itertools.product((0,1),(0,1)): py[f(x1,x2)] += .25
    return -sum(v*np.log2(v) for v in py.values())
print('H(Y) adder', sumcap(lambda a,b:a+b), 'xor', sumcap(lambda a,b:a^b))
