import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs
from figstyle import plt, LS
from scipy import stats, special
rng = np.random.default_rng(20)
log2 = np.log2
def Hb(p): p = np.clip(p, 1e-300, 1); return -p*log2(p)
def hb(p): return Hb(p)+Hb(1-p)
OUT = {}
# 1 CLT/LLN
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0))
N = 2000; x = rng.exponential(1.0, N); ax[0].plot(np.arange(1, N+1), np.cumsum(x)/np.arange(1, N+1), 'k-', lw=1)
for i, c in enumerate('rb'):
    y = rng.exponential(1.0, N); ax[0].plot(np.arange(1, N+1), np.cumsum(y)/np.arange(1, N+1), c+LS[i+1], lw=1)
ax[0].axhline(1, color='g', ls=':'); ax[0].set_xscale('log'); ax[0].set_xlabel('number of samples $n$'); ax[0].set_ylabel('running mean $\\bar X_n$')
for n, c, l in [(1, 'k', LS[0]), (4, 'r', LS[1]), (30, 'b', LS[2])]:
    m = rng.exponential(1.0, (100000, n)).mean(1); z = (m-1)*np.sqrt(n)
    h, e = np.histogram(z, bins=80, range=(-3, 5), density=True); ax[1].plot(0.5*(e[1:]+e[:-1]), h, c, ls=l, label=f'$n={n}$')
zz = np.linspace(-3, 5, 300); ax[1].plot(zz, stats.norm.pdf(zz), 'g:', lw=2, label='Gaussian')
ax[1].set_xlabel('$\\sqrt{n}(\\bar X_n-1)$'); ax[1].set_ylabel('PDF'); ax[1].legend(); ax[1].set_xlim(-3, 5)
fs.save(fig, 'ch20_lln_clt', params=dict(N=N, dist='Exp(1)'))
# 2 concentration
n = 100; p = 0.5; t = np.linspace(0.0, 0.5, 200); k = np.ceil(n*(p+t))
exact = stats.binom.sf(k-1, n, p)
cheb = np.minimum(1, p*(1-p)/(n*t**2+1e-300)); hoef = np.exp(-2*n*t**2)
tq = np.clip(p+t, 1e-9, 1-1e-9); kl = tq*np.log(tq/p)+(1-tq)*np.log((1-tq)/(1-p)); chern = np.exp(-n*kl)
mark = np.minimum(1, p/(p+t))
fig, ax = plt.subplots(figsize=(5.2, 3.4))
for (y, l, c, s) in [(mark, 'Markov', 'm', LS[3]), (cheb, 'Chebyshev', 'c', LS[2]), (hoef, 'Hoeffding', 'b', LS[1]), (chern, 'Chernoff (KL)', 'r', LS[4]), (exact, 'exact', 'k', LS[0])]:
    ax.semilogy(t, y, c, ls=s, label=l)
ax.set_ylim(1e-25, 2); ax.set_xlabel('deviation $t$ of the sample mean above $1/2$'); ax.set_ylabel('$\\Pr(\\bar X_n\\geq \\frac{1}{2}+t)$'); ax.legend(ncol=2, loc='lower left')
fs.save(fig, 'ch20_concentration', params=dict(n=n, p=p))
i = np.argmin(abs(t-0.2)); OUT['conc t=.2'] = dict(exact=exact[i], mark=mark[i], cheb=cheb[i], hoef=hoef[i], chern=chern[i])
# 3 surprise & entropies bar
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0))
p = np.linspace(1e-3, 1, 400); ax[0].plot(p, -log2(p), 'k'); ax[0].plot(p, -np.log(p), 'r--'); ax[0].set_xlabel('probability $p$'); ax[0].set_ylabel('surprise $-\\log p$'); ax[0].legend(['bits ($\\log_2$)', 'nats (ln)']); ax[0].set_ylim(0, 6)
ax[1].plot(p, hb(p), 'k'); ax[1].set_xlabel('probability $p$ of heads'); ax[1].set_ylabel('$H$ (bits)'); ax[1].plot([0.5], [1], 'ro'); ax[1].plot([0.1], [hb(0.1)], 'bs')
fs.save(fig, 'ch20_surprise')
OUT['hb(.1)'] = hb(0.1); OUT['hb(.01)'] = hb(.01)
# 4 maxent: same variance
s = 1.0; xx = np.linspace(-4, 4, 800)
a = np.sqrt(3)*s; b = s/np.sqrt(2)
fig, ax = plt.subplots(figsize=(5.2, 3.3))
ax.plot(xx, stats.norm.pdf(xx, 0, s), 'k', label=f'Gaussian, $h={0.5*log2(2*np.pi*np.e):.3f}$')
ax.plot(xx, stats.laplace.pdf(xx, 0, b), 'r--', label=f'Laplace, $h={log2(2*b*np.e):.3f}$')
ax.plot(xx, np.where(abs(xx) < a, 1/(2*a), 0), 'b-.', label=f'uniform, $h={log2(2*a):.3f}$')
ax.set_xlabel('$x/\\sigma$'); ax.set_ylabel('PDF'); ax.legend(); fs.save(fig, 'ch20_maxent')
OUT['h gauss/lap/uni'] = (0.5*log2(2*np.pi*np.e), log2(2*b*np.e), log2(2*a))
# 5 diffent pitfall: quantised entropy vs delta
fig, ax = plt.subplots(figsize=(5.2, 3.3))
dl = np.logspace(-2.5, 0.5, 60); Hq = []
for d in dl:
    edges = np.arange(-8, 8+d, d); pm = np.diff(stats.norm.cdf(edges)); pm = pm[pm > 0]; Hq.append(-(pm*log2(pm)).sum())
ax.semilogx(dl, Hq, 'k', label='$H(X_\\Delta)$ (exact)'); ax.semilogx(dl, 0.5*log2(2*np.pi*np.e)+log2(1/dl), 'r--', label='$h(X)+\\log_2(1/\\Delta)$')
ax.set_xlabel('bin width $\\Delta$ (in units of $\\sigma$)'); ax.set_ylabel('bits'); ax.legend(); fs.save(fig, 'ch20_quantised_h')
# 6 KL asymmetry: fit Gaussian to bimodal mixture
from scipy.optimize import minimize
g = np.linspace(-12, 12, 6000); dg = g[1]-g[0]
P = 0.5*stats.norm.pdf(g, -3, 1)+0.5*stats.norm.pdf(g, 3, 1)
def kl(p, q): m = p > 1e-300; return np.sum(p[m]*np.log(p[m]/np.maximum(q[m], 1e-300)))*dg
f = lambda th, fw: kl(P, stats.norm.pdf(g, th[0], np.exp(th[1]))) if fw else kl(stats.norm.pdf(g, th[0], np.exp(th[1])), P)
fwd = minimize(f, [0, 1], args=(True,), method='Nelder-Mead').x
rev = minimize(f, [2.5, 0], args=(False,), method='Nelder-Mead').x
fig, ax = plt.subplots(figsize=(5.2, 3.3))
ax.plot(g, P, 'k', label='$P$ (bimodal)'); ax.plot(g, stats.norm.pdf(g, fwd[0], np.exp(fwd[1])), 'r--', label='$\\min_Q D(P\\|Q)$')
ax.plot(g, stats.norm.pdf(g, rev[0], np.exp(rev[1])), 'b-.', label='$\\min_Q D(Q\\|P)$'); ax.set_xlim(-8, 8); ax.set_xlabel('$x$'); ax.set_ylabel('PDF'); ax.legend(fontsize=8)
fs.save(fig, 'ch20_kl_asym'); OUT['kl fits'] = (fwd[0], np.exp(fwd[1]), rev[0], np.exp(rev[1]))
# 7 Fano
fig, ax = plt.subplots(figsize=(5.2, 3.3)); M = 8
pe = np.linspace(0, 1-1/M, 300); ax.plot(hb(pe)+pe*log2(M-1), pe, 'k'); ax.set_xlabel('$H(X|Y)$ (bits)'); ax.set_ylabel('$P_e$'); ax.set_xlim(0, 3)
ax.fill_between(hb(pe)+pe*log2(M-1), pe, 1, color='0.9'); ax.text(0.3, 0.85, 'allowed region\n$M=8$')
fs.save(fig, 'ch20_fano')
# 8 de Bruijn / EPI: h(X+sqrt(t)Z) for X uniform; Fisher info numeric
xg = np.linspace(-12, 12, 8001); dx = xg[1]-xg[0]; f0 = np.where(abs(xg) <= 1, 0.5, 0.0)
def conv(t):
    s = np.sqrt(t); ker = stats.norm.pdf(xg, 0, s); return np.convolve(f0, ker, 'same')*dx
ts = np.logspace(-2, 1.3, 40); hs = []; Js = []
for t in ts:
    f = conv(t); m = f > 1e-300; hs.append(-(f[m]*np.log(f[m])).sum()*dx); d = np.gradient(f, dx); Js.append(np.sum(d[m]**2/f[m])*dx)
hs = np.array(hs); Js = np.array(Js); dh = np.gradient(hs, ts)
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0))
ax[0].semilogx(ts, hs, 'k', label='$h(X+\\sqrt{t}\\,Z)$'); ax[0].semilogx(ts, 0.5*np.log(2*np.pi*np.e*(1/3+ts)), 'r--', label='Gaussian, same variance'); ax[0].set_xlabel('$t$'); ax[0].set_ylabel('nats'); ax[0].legend()
ax[1].loglog(ts, dh, 'k', label='$dh/dt$ (numerical)'); ax[1].loglog(ts, 0.5*Js, 'r--', label='$\\frac{1}{2}J(X+\\sqrt{t}Z)$'); ax[1].set_xlabel('$t$'); ax[1].legend()
fs.save(fig, 'ch20_debruijn'); OUT['debruijn rel err mid'] = abs(dh[20]-0.5*Js[20])/dh[20]
# 9 Renyi
fig, ax = plt.subplots(figsize=(5.2, 3.3)); pm = np.array([0.5, 0.25, 0.125, 0.0625, 0.0625]); al = np.linspace(0.01, 10, 400)
def Ren(pm, a): return np.where(abs(a-1) < 1e-6, -(pm*log2(pm)).sum(), log2((pm**a).sum())/(1-a))
ax.plot(al, [Ren(pm, a) for a in al], 'k', label='$(1/2,1/4,1/8,1/16,1/16)$')
pu = np.array([0.9, 0.025, 0.025, 0.025, 0.025]); ax.plot(al, [Ren(pu, a) for a in al], 'r--', label='$(0.9,4\\times0.025)$')
ax.set_xlabel('order $\\alpha$'); ax.set_ylabel('$H_\\alpha$ (bits)'); ax.legend(); fs.save(fig, 'ch20_renyi')
OUT['renyi'] = (Ren(pm, 0.0001), Ren(pm, 1), Ren(pm, 2), Ren(pm, 1e4), (pm**2).sum(), Ren(pu, 1), Ren(pu, 2), -log2(0.9))
# 10 Sanov convergence
fig, ax = plt.subplots(figsize=(5.2, 3.3)); q = 0.7; p0 = 0.5
Dq = q*log2(q/p0)+(1-q)*log2((1-q)/(1-p0))
for n, c, l in [(10, 'r', LS[1]), (50, 'b', LS[2]), (200, 'm', LS[3]), (1000, 'g', LS[4])]:
    ks = np.arange(0, n+1); fr = ks/n; lp = stats.binom.logpmf(ks, n, p0)/np.log(2); ax.plot(fr, -lp/n, c, ls=l, label=f'$n={n}$')
fr = np.linspace(1e-3, 1-1e-3, 400); ax.plot(fr, fr*log2(fr/p0)+(1-fr)*log2((1-fr)/(1-p0)), 'k', label='$D(\\tau\\|P)$')
ax.set_xlabel('empirical fraction of ones $\\tau$'); ax.set_ylabel('$-\\frac{1}{n}\\log_2\\Pr$ (bits)'); ax.set_ylim(0, 1.2); ax.legend(fontsize=8)
fs.save(fig, 'ch20_sanov'); OUT['Dq'] = Dq
# 11 estimation: plug-in bias on binned Gaussian
K = 64; edges = np.linspace(-4, 4, K+1); ptrue = np.diff(stats.norm.cdf(edges, 0, 1)); ptrue /= ptrue.sum(); Ht = -(ptrue*log2(ptrue)).sum()
Ns = np.unique(np.logspace(1.3, 5, 14).astype(int)); res = {'pi': [], 'mm': [], 'sd': []}
for N in Ns:
    pl = []; mm = []
    for r in range(200):
        cnt = rng.multinomial(N, ptrue); ph = cnt/N; m = cnt > 0; Hh = -(ph[m]*log2(ph[m])).sum(); pl.append(Hh); mm.append(Hh+(m.sum()-1)/(2*N)/np.log(2))
    res['pi'].append(np.mean(pl)); res['mm'].append(np.mean(mm)); res['sd'].append(np.std(pl))
fig, ax = plt.subplots(figsize=(5.2, 3.3))
ax.semilogx(Ns, res['pi'], 'ro-', ms=3, label='plug-in'); ax.semilogx(Ns, res['mm'], 'bs--', ms=3, label='Miller--Madow'); ax.axhline(Ht, color='k', label='true')
ax.set_xlabel('number of samples $N$'); ax.set_ylabel('estimated entropy (bits)'); ax.legend(); fs.save(fig, 'ch20_estimation', params=dict(K=K))
OUT['Ht'] = Ht; OUT['est'] = list(zip(Ns, np.round(res['pi'], 3), np.round(res['mm'], 3)))
# 12 Interaction info XOR numbers & Gaussian-binned
OUT['xor'] = 'I(X;Y)=0, I(X;Y|Z)=1'
for k, v in OUT.items(): print(k, v)
