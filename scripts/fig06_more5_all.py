import numpy as np, figstyle as fs
from scipy import integrate, special, stats
plt = fs.plt; LS = fs.LS; L2 = np.log(2)
hG = 0.5*np.log2(2*np.pi*np.e)
phi = stats.norm.pdf
def hnum(f, lo, hi, pts=None):
    g = lambda x: -f(x)*np.log2(f(x)) if f(x) > 1e-300 else 0.0
    return integrate.quad(g, lo, hi, points=pts, limit=400)[0]
# ---- Q1 transformations of h
print('hG', hG)
for name, g, lg in [('3X', lambda x: 3*x, lambda x: np.log2(3)+0*x), ('exp X', np.exp, lambda x: x/L2), ('X^3', lambda x: x**3, lambda x: np.log2(3*x**2)),
                    ('Phi(X)', stats.norm.cdf, lambda x: np.log2(phi(x))), ('tanh X', np.tanh, lambda x: np.log2(1/np.cosh(x)**2))]:
    sh = integrate.quad(lambda x: phi(x)*lg(x), -12, 12, points=[0], limit=400)[0]; print(name, 'E log g\'', sh, 'h(Y)', hG+sh)
# chi2_1
hc = hnum(lambda y: stats.chi2.pdf(y, 1), 0, 60, pts=[1e-6, 1e-3, 1]); naive = hG+integrate.quad(lambda x: phi(x)*np.log2(2*abs(x)), -12, 12, points=[0], limit=400)[0]
print('chi2_1 true', hc, 'naive', naive, 'diff', naive-hc)
a = np.linspace(0.05, 6, 120); dh = [integrate.quad(lambda x: phi(x)*np.log2(aa/np.cosh(aa*x)**2), -12, 12, limit=200)[0] for aa in a]
rng = np.random.default_rng(3); xs = rng.standard_normal(400000)
def hhist(y, nb=400):
    c, e = np.histogram(y, bins=nb, density=True); w = np.diff(e); m = c > 0; return -np.sum(c[m]*np.log2(c[m])*w[m])
fig, axs = plt.subplots(1, 2, figsize=(7.6, 3.1))
x = np.linspace(-3.5, 3.5, 600); axs[0].plot(x, phi(x), 'k-', label='$X$: $\\mathcal{N}(0,1)$')
y = np.linspace(-0.9995, 0.9995, 4000); a0 = 2.0; fy = phi(np.arctanh(y)/a0)/a0/(1-y**2); axs[0].plot(y, fy, 'r--', label='$Y=\\tanh(2X)$'); axs[0].set_ylim(0, 2.0)
axs[0].set_xlabel('value $x$ or $y$'); axs[0].set_ylabel('probability density'); axs[0].legend(loc='upper left', fontsize=8)
axs[1].plot(a, hG+np.array(dh), 'k-', label='formula $h(X)+E\\log_2|g\'(X)|$'); ca = np.array([0.25, 0.5, 1, 1.5])
hm = [hhist(np.tanh(c*xs)) for c in ca]; axs[1].plot(ca, hm, 'rs', label='histogram estimate'); axs[1].axhline(hG, color='b', ls=':', label='$h(X)$')
axs[1].set_xlabel('gain $a$ in $Y=\\tanh(aX)$'); axs[1].set_ylabel('$h(Y)$ (bit)'); axs[1].legend(loc='lower center', fontsize=8); axs[1].set_ylim(-2.5, 2.5)
fig.tight_layout(); fs.save(fig, 'ch06_more5_transform')
print('tanh formula vs hist', [(c, hG+integrate.quad(lambda x: phi(x)*np.log2(c/np.cosh(c*x)**2), -12, 12)[0], h) for c, h in zip(ca, hm)])
# ---- Q2 generalised Gaussian
from scipy.special import gamma as G
def gg(beta):
    al = np.sqrt(G(1/beta)/G(3/beta))   # unit variance
    f = lambda x: beta/(2*al*G(1/beta))*np.exp(-np.abs(x/al)**beta)
    h = hnum(f, -60, 60, pts=[0]); J = beta**2*G(2-1/beta)/(al**2*G(1/beta))
    Jq = integrate.quad(lambda x: (beta*np.abs(x/al)**(beta-1)/al)**2*f(x), -60, 60, points=[0], limit=400)[0] if beta > 1 else np.nan
    kurt = G(5/beta)*G(1/beta)/G(3/beta)**2
    return h, J, Jq, kurt
bs = np.array([0.75, 1, 1.5, 2, 3, 4, 6, 10]); rows = [gg(b) for b in bs]
for b, (h, J, Jq, k) in zip(bs, rows): print('GG beta', b, 'N/var', 2**(2*h)/(2*np.pi*np.e), '1/(J var)', 1/J, 'Jq', Jq, 'flatness', k)
print('uniform N/var', 6/(np.pi*np.e), 'laplace', np.e/np.pi)
bb = np.linspace(0.6, 12, 200); R = np.array([gg(b) for b in bb])
fig, ax = plt.subplots(); ax.plot(bb, 2**(2*R[:, 0])/(2*np.pi*np.e), 'k-', label='$N(X)/\\sigma^2$ (entropy power)'); ax.plot(bb, 1/R[:, 1], 'r--', label='$1/(J\\sigma^2)$ (Fisher bound)')
ax.axhline(1, color='b', ls=':', label='$\\sigma^2/\\sigma^2=1$'); ax.axhline(6/(np.pi*np.e), color='g', ls='-.', lw=0.8, label='uniform limit $6/(\\pi\\mathrm{e})$')
ax.set_xscale('log'); ax.set_xlabel('shape exponent $\\beta$ of $f\\propto\\exp(-|x/\\alpha|^\\beta)$'); ax.set_ylabel('ratio to the variance'); ax.legend(loc='lower center', fontsize=8); ax.set_ylim(0, 1.15)
fig.tight_layout(); fs.save(fig, 'ch06_more5_stam')
# ---- Q3 AR(1)
def ar1(a, n, N, rng):
    x = np.empty((N, n)); x[:, 0] = rng.standard_normal(N)
    for t in range(1, n): x[:, t] = a*x[:, t-1]+np.sqrt(1-a*a)*rng.standard_normal(N)
    return x
a = np.exp(-0.1); rate = 0.5*np.log2(2*np.pi*np.e*(1-a*a)); print('a', a, 'rate', rate, 'I1', -0.5*np.log2(1-a*a))
rng = np.random.default_rng(5); nmax = 8; X = ar1(a, nmax, 400000, rng); hn = [0.0]
for n in range(1, nmax+1):
    S = np.cov(X[:, :n].T).reshape(n, n); hn.append(0.5*(n*np.log2(2*np.pi*np.e)+np.linalg.slogdet(S)[1]/L2))
hn = np.array(hn); nn = np.arange(1, nmax+1); inc = np.diff(hn); print('h_n', hn[1:], 'incr', inc, 'h_n/n', hn[1:]/nn)
th = hG+(nn-1)*rate-0*nn; print('theory h_n', th)
dt = np.linspace(0.005, 3, 300); r = 0.5*np.log2(2*np.pi*np.e*(1-np.exp(-2*dt))); print('zero crossing', -0.5*np.log(1-1/(2*np.pi*np.e)))
fig, axs = plt.subplots(1, 2, figsize=(7.6, 3.1))
axs[0].plot(nn, hn[1:]/nn, 'ks', label='$h_n/n$ (simulation)'); axs[0].plot(nn, th/nn, 'k-', lw=0.8); axs[0].plot(nn[1:], inc[1:], 'ro', label='$h_n-h_{n-1}$ (simulation)'); axs[0].axhline(rate, color='b', ls='--', label='entropy rate $%.3f$ bit' % rate)
axs[0].set_xlabel('block length $n$'); axs[0].set_ylabel('bit per sample'); axs[0].legend(fontsize=8); axs[0].set_xlim(0.5, 8.5)
axs[1].plot(dt, r, 'k-', label='entropy rate $\\bar h$'); axs[1].plot(dt, -0.5*np.log2(1-np.exp(-2*dt)), 'r--', label='$I(X_n;X_{n-1})$'); axs[1].axhline(0, color='0.5', lw=0.6)
axs[1].set_ylim(-4, 5); axs[1].set_xscale('log'); axs[1].set_xlabel('sampling interval $\\Delta/T$'); axs[1].set_ylabel('bit per sample'); axs[1].legend(fontsize=8, loc='upper right')
fig.tight_layout(); fs.save(fig, 'ch06_more5_ar1')
# ---- Q4 entropic CLT
ns = np.array([1, 2, 3, 4, 6, 8, 12, 16, 24, 32]); Du = []; De = []
xg = np.linspace(-12, 12, 2**17+1); dx = xg[1]-xg[0]
fU = np.where(np.abs(xg) <= np.sqrt(3), 1/(2*np.sqrt(3)), 0.0); fU[np.abs(np.abs(xg)-np.sqrt(3)) < dx/2] *= 0.5
def conv_n(f, n):   # density of the sum of n copies (FFT), returns on same grid
    F = np.fft.rfft(np.fft.ifftshift(f)*dx); return np.fft.fftshift(np.fft.irfft(F**n, len(f)))/dx
for n in ns:
    # uniform: S_n = sum/sqrt n ; density of sum on grid scaled: use Irwin-Hall via stats
    s = stats.irwinhall(n); hsum = s.entropy()/L2   # sum of U(0,1): var n/12
    # variance-1 version: S=(sum - n/2)*sqrt(12/n): h = h(sum)+log2 sqrt(12/n)
    hu = hsum+0.5*np.log2(12/n); Du.append(hG-hu)
    he = stats.gamma(n).entropy()/L2-0.5*np.log2(n); De.append(hG-he)
Du = np.array(Du); De = np.array(De)
for n, u, e in zip(ns, Du, De): print('n', n, 'D_unif bit', u, 'n^2 D', u*n*n, 'D_exp bit', e, 'n D', e*n, 'pred exp 1/(3n ln2)', 1/(3*n*L2))
print('triangle check', 0.5*np.log2(np.e)+0.5*np.log2(6), 'D2', hG-(0.5*np.log2(np.e)+0.5*np.log2(6)))
fig, ax = plt.subplots(); ax.loglog(ns, Du, 'ko-', label='uniform summands'); ax.loglog(ns, De, 'rs--', label='exponential summands')
ax.loglog(ns, 1/(3*ns*L2), 'b:', label='$1/(3n\\ln2)$'); ax.set_xlabel('number of summands $n$'); ax.set_ylabel('$D(f_n\\|\\mathcal{N})=h(\\mathcal{N})-h(S_n)$ (bit)'); ax.legend(fontsize=8, loc='lower left')
fig.tight_layout(); fs.save(fig, 'ch06_more5_clt')
