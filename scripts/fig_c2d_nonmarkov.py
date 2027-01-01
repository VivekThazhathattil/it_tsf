"""Hidden-variable toy for the non-Markov (memory) character of averaged equations: x slow 'mean', y hidden 'fluctuation'."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs, matplotlib.pyplot as plt
from scipy.linalg import expm
a, c = 1.0, 1.0
def full(gam, b, y0, t):
    A = np.array([[-a, c], [b, -gam]]); return np.array([(expm(A * ti) @ np.array([1.0, y0]))[0] for ti in t])
t = np.linspace(0, 6, 241); rate = a - c * 0.5   # b*c/gam = 0.5 in both cases
mark = np.exp(-rate * t)
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2), sharey=True)
for A_, gam, b, lab in [(ax[0], 1.0, 0.5, r'$\gamma=1$'), (ax[1], 20.0, 10.0, r'$\gamma=20$')]:
    for y0, ls, col in [(0.0, '-', 'k'), (1.0, '--', 'r'), (-1.0, ':', 'c')]:
        A_.plot(t, full(gam, b, y0, t), ls=ls, color=col, label=r'full, $y(0)=%+g$' % y0)
    A_.plot(t, mark, ls='-.', color='b', label='Markov closure')
    A_.set_xlabel('$t$'); A_.text(0.95, 0.55, lab, transform=A_.transAxes, ha='right')
ax[0].set_ylabel('$x(t)$'); ax[0].legend(loc='upper right', fontsize=8, bbox_to_anchor=(1.0, 0.95))
fig.tight_layout()
print([ (g, [round(full(g,b,y0,[1.0,3.0])[i],4) for y0 in (0,1,-1) for i in (0,1)]) for g,b in [(1.0,0.5),(20.0,10.0)]], np.exp(-rate*np.array([1,3])))
fs.save(fig, 'ch12_c2_nonmarkov', params=dict(a=a, c=c, cases='gamma=1,b=0.5; gamma=20,b=10'))
