"""ch20 round-6 figures: Gaussian-process entropy rate, strong DPI, canonical-correlation MI, Han inequality, 2x2 MI, 12-coin puzzle."""
import numpy as np, figstyle as fs, itertools
from scipy.linalg import toeplitz
from functools import lru_cache
plt = fs.plt; rng = np.random.default_rng(66)
H2 = lambda p: -p*np.log2(p)-(1-p)*np.log2(1-p)
# (A) Gaussian process entropy rate: AR(1) and resonant AR(2); h_n = h(X_n|X_1..X_{n-1}) = 0.5 log2(2 pi e det K_n/det K_{n-1})
print('--- A entropy rate')
def cond_ent(acf, nmax):
    out = []; prev = 1.0
    for n in range(1, nmax+1):
        d = np.linalg.det(toeplitz(acf[:n])); out.append(0.5*np.log2(2*np.pi*np.e*d/prev)); prev = d
    return np.array(out)
def szego(S):  # S on f in [0,1) grid, mean of ln S -> prediction variance
    return np.exp(np.mean(np.log(S)))
nn = np.arange(1, 13)
rho = 0.9; acf1 = rho**np.arange(40)
c1 = cond_ent(acf1, 12)
f = (np.arange(200000)+.5)/200000; S1 = (1-rho**2)/np.abs(1-rho*np.exp(-2j*np.pi*f))**2*1.0
# AR(2) resonant: x_t = a1 x_{t-1}+a2 x_{t-2}+e, poles r e^{+-i w}
r, w = 0.95, 2*np.pi*0.12; a1, a2 = 2*r*np.cos(w), -r*r
Sraw = 1/np.abs(1-a1*np.exp(-2j*np.pi*f)-a2*np.exp(-4j*np.pi*f))**2; var = np.mean(Sraw)  # variance for unit innovation
acf2 = np.real(np.fft.ifft(np.r_[Sraw, Sraw[::-1]*0][:len(Sraw)]))  # placeholder, replaced below
# exact acf by inverse FFT of the sampled spectrum
Sk = 1/np.abs(1-a1*np.exp(-2j*np.pi*np.fft.fftfreq(2**18))-a2*np.exp(-4j*np.pi*np.fft.fftfreq(2**18)))**2
acf2 = np.real(np.fft.ifft(Sk))[:40]; sig2 = acf2[0]; acf2n = acf2/sig2
c2 = cond_ent(acf2n, 12)
hmarg = 0.5*np.log2(2*np.pi*np.e)
pred1 = szego(S1); pred2 = szego(Sraw/var)
print('AR1 rho=0.9: h_n:', np.round(c1[:6], 4), ' limit 0.5log2(2 pi e (1-rho^2)) = %.4f ; Szego %.4f' % (0.5*np.log2(2*np.pi*np.e*(1-rho**2)), 0.5*np.log2(2*np.pi*np.e*pred1)))
print('AR2: h_n:', np.round(c2[:8], 4), ' Szego %.4f ; marginal %.4f ; var %.4f, pred var ratio %.4f (1/var=%.4f)' % (0.5*np.log2(2*np.pi*np.e*pred2), hmarg, var, pred2, 1/var))
print('mutual info of X_t with its infinite past: AR1 %.4f AR2 %.4f bit' % (hmarg-0.5*np.log2(2*np.pi*np.e*pred1), hmarg-0.5*np.log2(2*np.pi*np.e*pred2)))
for ratio in [2, 1, 0.5, 0.1]:
    p = np.exp(-ratio); print('dt/T=%.1f rho=%.4f corr^2=%.4f I(X_t;X_{t-1})=%.4f bit, rate per T: %.4f' % (ratio, p, p**2, -0.5*np.log2(1-p**2), -0.5*np.log2(1-p**2)/ratio))
fig, ax = plt.subplots(1, 2, figsize=(7.6, 3.2))
ax[0].plot(nn, c1, 'ko-', label='AR(1), $\\rho=0.9$'); ax[0].axhline(0.5*np.log2(2*np.pi*np.e*(1-rho**2)), color='k', ls=':', lw=.8)
ax[0].plot(nn, c2, 'r^--', label='AR(2) resonant'); ax[0].axhline(0.5*np.log2(2*np.pi*np.e*pred2), color='r', ls=':', lw=.8); ax[0].axhline(hmarg, color='b', ls='-.', label='marginal $h(X_1)$')
ax[0].set_xlabel('sample index $n$'); ax[0].set_ylabel('$h(X_n|X_{n-1},\\dots,X_1)$ (bit)'); ax[0].legend(fontsize=8)
ax[1].semilogy(f[:100000], S1[:100000], 'k-', label='AR(1)'); ax[1].semilogy(f[:100000], Sraw[:100000]/var, 'r--', label='AR(2) resonant'); ax[1].set_xlabel('frequency $f\\Delta t$'); ax[1].set_ylabel('spectrum (unit variance)'); ax[1].legend(fontsize=8)
fig.tight_layout(); fs.save(fig, 'ch20_more6_szego', params=dict(rho=rho, r=r, w=w))
# (B) strong DPI for BSC
print('--- B SDPI'); d = 0.1; eta = (1-2*d)**2
Ik = lambda n: 1-H2((1-(1-2*d)**n)/2)
print('delta=0.1 eta=%.3f; I_n:' % eta, [round(Ik(n), 5) for n in range(0, 7)], ' ratios', [round(Ik(n+1)/Ik(n), 4) for n in range(0, 7) if n > 0 or True][1:7] )
print('n=10: delta_n=%.4f I=%.5f ; bound eta^10 I1 = %.5f' % ((1-(1-2*d)**10)/2, Ik(10), eta**9*Ik(1)))
# search sup of I(U;Y)/I(U;X) with U binary, X|U ~ Bern(a_u), Y BSC(d)
best = 0
for eps in [0.4, 0.2, 0.1, 0.05, 0.01, 0.001]:
    p = 0.5; a0, a1 = 0.5-eps, 0.5+eps
    def MI(a0, a1, ch):
        b0 = a0*(1-ch)+(1-a0)*ch; b1 = a1*(1-ch)+(1-a1)*ch; m = 0.5*(b0+b1)
        return H2(m)-0.5*(H2(b0)+H2(b1))
    print('eps=%.3f  I(U;X)=%.6f I(U;Y)=%.6f ratio %.4f' % (eps, MI(a0, a1, 0), MI(a0, a1, d), MI(a0, a1, d)/MI(a0, a1, 0)))
rs = []
for _ in range(200000):
    a0, a1 = rng.random(2); pu = rng.random(); 
    I0 = H2(pu*a0+(1-pu)*a1+1e-300) if False else None
# random search with weights
def MIw(pu, a0, a1, ch):
    b0 = a0*(1-ch)+(1-a0)*ch; b1 = a1*(1-ch)+(1-a1)*ch; m = pu*b0+(1-pu)*b1
    return H2(m)-pu*H2(b0)-(1-pu)*H2(b1)
mx = 0
for _ in range(300000):
    pu, a0, a1 = rng.uniform(0.02, .98), rng.uniform(0.01, .99), rng.uniform(0.01, .99)
    i0 = MIw(pu, a0, a1, 0)
    if i0 > 1e-6: mx = max(mx, MIw(pu, a0, a1, d)/i0)
print('random search sup ratio (should be <= eta): %.4f' % mx)
ns = np.arange(0, 13); fig, ax = plt.subplots(figsize=(5.2, 3.3)); ax.semilogy(ns, [Ik(n) if n > 0 else 1.0 for n in ns], 'ko-', label='$I(X;Y_n)$, exact'); ax.semilogy(ns, [eta**n for n in ns], 'r--', label='$\\eta^n$ with $\\eta=(1-2\\delta)^2$')
ax.semilogy(ns[1:], [(1-2*d)**(2*n)/(2*np.log(2)) for n in ns[1:]], 'b-.', label='asymptote $(1-2\\delta)^{2n}/(2\\ln2)$'); ax.set_xlabel('number of noisy stages $n$'); ax.set_ylabel('information about the input (bit)'); ax.legend(fontsize=8); fig.tight_layout(); fs.save(fig, 'ch20_more6_sdpi', params=dict(delta=d))
# (C) canonical-correlation MI and plug-in bias
print('--- C canonical')
def gmi(Z, p):
    C = np.cov(Z.T, bias=False); A = C[:p, :p]; B = C[p:, p:]
    return 0.5*np.log2(np.linalg.det(A)*np.linalg.det(B)/np.linalg.det(C))
p = q = 3; Ntr = [20, 40, 80, 160, 320, 1000]
# true: correlation matrix with canonical correlations 0.8,0.5,0.2
rc = np.array([0.8, 0.5, 0.2]); Ctrue = np.block([[np.eye(3), np.diag(rc)], [np.diag(rc), np.eye(3)]]); Itrue = -0.5*np.sum(np.log2(1-rc**2)); print('true I = %.4f bit' % Itrue)
Lc = np.linalg.cholesky(Ctrue); res = []; resi = []
for N in Ntr:
    e = np.mean([gmi(rng.standard_normal((N, 6))@Lc.T, 3) for _ in range(1500)]); i0 = np.mean([gmi(rng.standard_normal((N, 6)), 3) for _ in range(1500)]); res.append(e); resi.append(i0)
    print('N=%4d: dependent mean %.4f (bias %.4f) | independent mean %.4f (pq/(2N ln2)=%.4f)' % (N, e, e-Itrue, i0, p*q/(2*N*np.log(2))))
# canonical corr from the true matrix check
M = np.linalg.inv(Ctrue[:3, :3])@Ctrue[:3, 3:]@np.linalg.inv(Ctrue[3:, 3:])@Ctrue[3:, :3]; print('canonical corr from matrix', np.sqrt(np.sort(np.linalg.eigvals(M).real)[::-1]))
fig, ax = plt.subplots(figsize=(5.2, 3.3)); ax.semilogx(Ntr, res, 'ko-', label='dependent (true $I=%.3f$)' % Itrue); ax.axhline(Itrue, color='k', ls=':', lw=.8); ax.semilogx(Ntr, resi, 'rs--', label='independent (true $I=0$)')
ax.semilogx(Ntr, [p*q/(2*N*np.log(2)) for N in Ntr], 'b-.', label='$pq/(2N\\ln2)$'); ax.set_xlabel('number of samples $N$'); ax.set_ylabel('plug-in estimate (bit)'); ax.legend(fontsize=8); fig.tight_layout(); fs.save(fig, 'ch20_more6_canon', params=dict(rc=list(rc)))
# (D) Han
print('--- D Han')
def Hset(pm, S):  # pm shape (2,)*n
    n = pm.ndim; ax_ = tuple(i for i in range(n) if i not in S); m = pm.sum(axis=ax_) if ax_ else pm; m = m[m > 0]; return -np.sum(m*np.log2(m))
def han(pm):
    n = pm.ndim; return [np.mean([Hset(pm, S) for S in itertools.combinations(range(n), k)])/k for k in range(1, n+1)]
pm = rng.dirichlet(np.ones(16)*0.3).reshape(2, 2, 2, 2); print('random pmf: H_k/k =', np.round(han(pm), 4))
x = np.zeros((2, 2, 2)); 
for a, b in itertools.product([0, 1], repeat=2): x[a, b, a ^ b] = .25
print('XOR: ', np.round(han(x), 4), ' triple H=%.4f' % Hset(x, (0, 1, 2)), 'pairs/2 = %.4f' % (3*2/2))
eq = np.zeros((2, 2, 2)); eq[0, 0, 0] = eq[1, 1, 1] = .5; print('copies: ', np.round(han(eq), 4))
mn = 1e9
for _ in range(20000):
    pm3 = rng.dirichlet(np.ones(8)*rng.choice([0.1, 0.5, 2])).reshape(2, 2, 2); h = Hset(pm3, (0, 1, 2)); pairs = sum(Hset(pm3, S) for S in itertools.combinations(range(3), 2))/2; mn = min(mn, pairs-h)
print('min slack of H(123) <= (H12+H13+H23)/2 over 20000 random pmfs: %.6f' % mn)
# Gaussian AR(1) n=6
n = 6; K = 0.8**np.abs(np.subtract.outer(np.arange(n), np.arange(n)))
hg = lambda S: 0.5*np.log2((2*np.pi*np.e)**len(S)*np.linalg.det(K[np.ix_(S, S)]))
hk = [np.mean([hg(list(S)) for S in itertools.combinations(range(n), k)])/k for k in range(1, n+1)]; print('Gaussian AR1 h_k/k:', np.round(hk, 4), ' h(1)=%.4f' % hmarg)
fig, ax = plt.subplots(figsize=(5.2, 3.3)); ax.plot(range(1, 5), han(pm), 'ko-', label='random 4-bit pmf'); 
ax.plot(range(1, n+1), hk, 'r^--', label='Gaussian AR(1), $\\rho=0.8$ (differential, bit)'); ax.set_xlabel('subset size $k$'); ax.set_ylabel('$H_k/k$ (bit)'); ax.legend(fontsize=8); fig.tight_layout(); fs.save(fig, 'ch20_more6_han')
# (E) 2x2 MI
print('--- E 2x2')
def mi22(p11, pa=.2, pb=.2):
    P = np.array([[1-pa-pb+p11, pb-p11], [pa-p11, p11]]); Pa = P.sum(1); Pb = P.sum(0); m = P > 0
    return np.sum(P[m]*np.log2(P[m]/np.outer(Pa, Pb)[m])), P
for p11 in [0.04, 0.08, 0.12, 0.16, 0.2]:
    I, P = mi22(p11); rho_ = (p11-0.04)/0.16; print('p11=%.2f MI=%.4f bit corr=%.3f P=%s' % (p11, I, rho_, np.round(P, 3).tolist()))
print('H(0.2)=%.4f' % H2(0.2))
xs = np.linspace(0.0401, 0.2, 200); fig, ax = plt.subplots(figsize=(5.2, 3.3)); ax.plot(xs, [mi22(x)[0] for x in xs], 'k-'); ax.plot([0.12], [mi22(0.12)[0]], 'ro'); ax.axhline(H2(0.2), color='b', ls='-.', lw=.8); ax.set_xlabel('$\\Pr(X=1,Y=1)$'); ax.set_ylabel('mutual information (bit)'); fig.tight_layout(); fs.save(fig, 'ch20_more6_mi22')
xs2 = np.linspace(0.0, 0.039, 50)
# (F) coin puzzle solver
print('--- F coins')
@lru_cache(None)
def solv(g, h, l, e, d):
    if h+l+2*e <= 1: return True
    if d == 0 or h+l+2*e > 3**d: return False
    for hl in range(h+1):
     for hr in range(h-hl+1):
      for ll in range(l+1):
       for lr in range(l-ll+1):
        for el in range(e+1):
         for er in range(e-el+1):
            L = hl+ll+el; R = hr+lr+er
            for gl in range(0, g+1):
                gr = L+gl-R
                if gr < 0 or gl+gr > g: continue
                if L+gl == 0: continue
                # outcomes
                a = (0, hl+el, ll+er and 0, 0)  # placeholder
                left = (g+ (h+l+e)-(hl+el+ll+er)*0, 0, 0, 0)
                tot = h+l+e+g
                # left heavy: H on left, L on right, E-left heavy, E-right light
                nh, nl = hl+el, lr+er  # careful: L-coins on right are light
                s1 = (tot-nh-nl, nh, nl, 0)
                nh2, nl2 = hr+er, ll+el
                s2 = (tot-nh2-nl2, nh2, nl2, 0)
                off_h, off_l, off_e = h-hl-hr, l-ll-lr, e-el-er
                s3 = (tot-off_h-off_l-off_e, off_h, off_l, off_e)
                if all(solv(*s, d-1) for s in (s1, s2, s3)): return True
    return False
print('12 coins, 3 weighings (find coin and whether heavy/light):', solv(0, 0, 0, 12, 3)); print('13 coins:', solv(0, 0, 0, 13, 3)); print('3 coins, 2 weighings:', solv(0, 0, 0, 3, 2), ' 4 coins 2 weighings:', solv(0, 0, 0, 4, 2), '; counting bound n<=(3^d)/2: d=2:%.1f d=3:%.1f d=4:%.1f' % (9/2, 27/2, 81/2))
for n_ in range(2, 15): print(n_, solv(0, 0, 0, n_, 3), end=' | ')
print()
# first weighings that work for 12
ok = []
for k in range(1, 7):
    # k v k, all unknown
    nh = k; s1 = (12-2*k, k, k, 0); s3 = (2*k, 0, 0, 12-2*k)
    ok.append((k, solv(*s1, 2) and solv(*s3, 2)))
print('first weighing k v k feasible:', ok)
