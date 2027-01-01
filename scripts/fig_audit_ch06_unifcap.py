import numpy as np, figstyle as fs
from scipy import special
plt = fs.plt; LS = fs.LS
L = np.log2(np.e)
a1 = np.linspace(0.02, 1, 200); a2 = np.linspace(1, 4, 200)
I = lambda a: np.where(a <= 1, a/2*L - np.log2(a), L/(2*a))
cap = lambda a: np.where(a >= 1, 1/a, np.log2(1+1/a))
fig, ax = plt.subplots(1, 2, figsize=(7.6, 3.0))
a = np.linspace(0.05, 4, 400)
ax[0].plot(a, I(a), 'k-', label=r'$I(X;Y)$, uniform input')
ax[0].plot(a, np.where(a >= 1, 1/a, np.nan), 'r--', label=r'$C=1/a$ ($a\geq1$, two-point input)')
ax[0].plot(a, np.where(a < 1, np.log2(1+1/a), np.nan), 'b-.', label=r'bound $\log_2(1+1/a)$ ($a<1$)')
am = np.arange(1, 8); ax[0].plot(1/am, np.log2(am+1), 'bo', ms=4, label=r'$C=\log_2(m+1)$ at $a=1/m$')
ax[0].set_yscale('log'); ax[0].set_ylim(0.2, 6); ax[0].set_yticks([0.25,0.5,1,2,4]); ax[0].set_yticklabels(['0.25','0.5','1','2','4']); ax[0].minorticks_off(); ax[0].set_xlim(0, 4); ax[0].set_xticks([0,1,2,3,4])
ax[0].set_xlabel(r'noise width $a$ (input width $=1$)'); ax[0].set_ylabel('bit per use'); ax[0].legend(loc='upper right', fontsize=7)
y = np.linspace(-2.5, 2.5, 2000); a_ = 1.5
w = lambda c: ((y >= c-a_/2) & (y <= c+a_/2))/a_
ax[1].plot(y, 0.5*w(-.5)+0.5*w(.5), 'r-', label=r'two-point input $X=\pm\frac{1}{2}$')
fx = ((np.abs(y) <= .5)).astype(float); fz = ((np.abs(y) <= a_/2)).astype(float)/a_
dy = y[1]-y[0]; fy = np.convolve(fx, fz, mode='same')*dy
ax[1].plot(y, fy, 'k--', label=r'uniform input')
ax[1].set_xlabel('output $y$'); ax[1].set_ylabel('density $f_Y(y)$'); ax[1].legend(loc='upper right', fontsize=7)
ax[1].set_xlim(-2, 2); ax[1].set_ylim(0, 1.0)
fig.tight_layout(); fs.save(fig, 'ch06_audit_unifcap', params=dict(a_panel_b=1.5))
