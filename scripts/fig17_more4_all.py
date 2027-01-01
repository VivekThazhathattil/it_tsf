"""Round 4 figures for ch17: naive conditional-entropy trap, rho estimation, one-helper tradeoff, k side sensors."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs
from figstyle import plt
hb = lambda p: -p*np.log2(p)-(1-p)*np.log2(1-p)
# 1 SW region trap (binary symmetric, p=0.11)
p = 0.11; HXY = hb(p); Hj = 1+HXY
print('H(X|Y)', HXY, 'H(X,Y)', Hj)
fig, ax = plt.subplots()
# region: R1>=H(X|Y), R2>=H(Y|X), R1+R2>=H(X,Y); vertices (HXY,1),(1,HXY) and corners to box
ax.fill([HXY, HXY, 1, 1.2, 1.2], [1.2, 1, HXY, HXY, 1.2], color='0.85')
ax.plot([HXY, HXY, 1, 1.2], [1.2, 1, HXY, HXY], 'k-', label='SW region boundary')
ax.plot([HXY], [HXY], 'rs', label='both at $H(\\cdot|\\cdot)$: $(0.50,0.50)$')
ax.plot([0, Hj], [Hj, 0], 'b-.', label='$R_1+R_2=H(X,Y)=1.50$')
ax.plot([HXY, 1], [1, HXY], 'ko')
ax.axvline(HXY, color='c', ls=':'); ax.axhline(HXY, color='c', ls=':')
ax.set_xlim(0, 1.2); ax.set_ylim(0, 1.2); ax.set_xlabel('$R_1$ (bit per sample)'); ax.set_ylabel('$R_2$ (bit per sample)')
ax.legend(loc='lower left', fontsize=8); fig.tight_layout(); fs.save(fig, 'ch17_more4_naive', params=dict(p=p))
# 2 estimating rho
rng = np.random.default_rng(1)
sav = lambda r: -0.5*np.log2(1-r**2)
def ci(r, n): z = np.arctanh(r); s = 1/np.sqrt(n-3); return np.tanh(z-1.96*s), np.tanh(z+1.96*s)
rho = 0.9; N = 200; r_ = 0.8; Neff = N*(1-r_**2)/(1+r_**2)
print('saving true', sav(rho), 'CI iid', [sav(c) for c in ci(rho, N)], 'Neff', Neff, 'CI eff', [sav(c) for c in ci(rho, Neff)], 'rho CI', ci(rho, N), ci(rho, Neff))
# Monte Carlo: AR(1) pair with exponential autocorrelation r_, coverage of naive and eff CI
def sim(M=2000):
    cov_n = cov_e = 0; rs = []
    for _ in range(M):
        e1 = rng.standard_normal(N); e2 = rng.standard_normal(N); a = np.empty(N); b = np.empty(N)
        a[0] = rng.standard_normal(); b[0] = rng.standard_normal(); s = np.sqrt(1-r_**2)
        for t in range(1, N): a[t] = r_*a[t-1]+s*e1[t]; b[t] = r_*b[t-1]+s*e2[t]
        x = a; y = rho*a+np.sqrt(1-rho**2)*b
        rh = np.corrcoef(x, y)[0, 1]; rs.append(rh)
        lo, hi = ci(rh, N); cov_n += lo <= rho <= hi
        lo, hi = ci(rh, Neff); cov_e += lo <= rho <= hi
    return cov_n/M, cov_e/M, np.std(np.arctanh(rs))
print('coverage naive, eff, sd(z) vs 1/sqrt(Neff-3)', sim(1500), 1/np.sqrt(Neff-3), 1/np.sqrt(N-3))
r = np.linspace(0.05, 0.98, 200)
fig, ax = plt.subplots()
ax.plot(r, sav(r), 'k-', label='saving $-\\frac{1}{2}\\log_2(1-\\rho^2)$')
for n, c, ls, lab in ((N, 'r', '--', '$N=200$ independent samples'), (Neff, 'b', '-.', '$N_{\\rm eff}=44$ (correlated record)')):
    lo = np.tanh(np.arctanh(r)-1.96/np.sqrt(n-3)); hi = np.tanh(np.arctanh(r)+1.96/np.sqrt(n-3))
    ax.plot(r, sav(lo), c+ls, label=lab+', 95% band'); ax.plot(r, sav(hi), c+ls)
ax.plot([rho], [sav(rho)], 'ko'); ax.set_ylim(0, 4)
ax.set_xlabel('correlation coefficient $\\rho$'); ax.set_ylabel('saving (bit per sample)'); ax.legend(loc='upper left', fontsize=8)
fig.tight_layout(); fs.save(fig, 'ch17_more4_rho', params=dict(rho=rho, N=N, Neff=Neff))
# 3 one-helper tradeoff
rho = 0.9; D = 0.1
R1 = lambda R2: 0.5*np.log2((1-rho**2+rho**2*2.0**(-2*R2))/D)
for R2 in (0, 0.5, 1, 2, 4): print('R2', R2, 'R1', R1(R2), 'sum', R1(R2)+R2)
print('no SI', 0.5*np.log2(1/D), 'WZ', 0.5*np.log2((1-rho**2)/D))
R2 = np.linspace(0, 4, 300)
fig, ax = plt.subplots()
ax.plot(R2, R1(R2), 'k-', label='rate for $X$, $R_1(R_2)$')
ax.plot(R2, R1(R2)+R2, 'r--', label='total $R_1+R_2$')
ax.axhline(0.5*np.log2(1/D), color='b', ls='-.', label='no side information'); ax.axhline(0.5*np.log2((1-rho**2)/D), color='c', ls=':', label='ideal side information $Y$')
ax.set_xlabel('rate $R_2$ spent on the helper $Y$ (bit per sample)'); ax.set_ylabel('bit per sample'); ax.set_ylim(0, 5.5); ax.legend(loc='upper left', fontsize=8)
fig.tight_layout(); fs.save(fig, 'ch17_more4_helper', params=dict(rho=rho, D=D))
# 4 k side sensors
sig2 = 1.0; k = np.arange(0, 21)
def var_post(kk, c):
    if kk == 0: return 1.0
    S = sig2*((1-c)*np.eye(kk)+c*np.ones((kk, kk))); o = np.ones(kk)
    return 1/(1+o@np.linalg.solve(S, o))
for c in (0, 0.5):
    v = np.array([var_post(i, c) for i in k]); print('c', c, 'var', v[[0, 1, 3, 7, 9, 15, 20]], 'saving', (0.5*np.log2(1/v))[[1, 3, 7, 15, 20]])
    if c == 0: print('closed form 1/(1+k)', 1/(1+k[[1, 3, 7, 9]]))
    else: print('closed form', 1/(1+k[[1, 3, 7, 20]]/(sig2*(1+(k[[1, 3, 7, 20]]-1)*c))))
D = 0.1
fig, ax = plt.subplots()
for c, col, ls, lab in ((0, 'k', '-', 'independent sensor noise'), (0.5, 'r', '--', 'noise correlation $0.5$')):
    v = np.array([var_post(i, c) for i in k]); ax.plot(k, 0.5*np.log2(1/v), col+ls, marker='o', ms=3, label='saving, '+lab)
ax.plot(k, 0.5*np.log2(1+k)*0+0.5*k, 'b-.', label='$k$ times the saving of one sensor')
ax.set_xlim(0, 20); ax.set_ylim(0, 4); ax.set_xlabel('number of side sensors $k$'); ax.set_ylabel('saving (bit per sample)')
ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.2), fontsize=8); fig.tight_layout(); fs.save(fig, 'ch17_more4_ksens', params=dict(sig2=sig2))
