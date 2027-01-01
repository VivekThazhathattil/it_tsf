"""Transfer entropy in unidirectionally coupled logistic maps x -> y."""
from fig23_common import *
r = 3.9; f = lambda u: r*u*(1-u)
def sim(eps, nor=400, T=5000, burn=500, seed=0):
    rg = np.random.default_rng(seed); x = rg.uniform(0.2, 0.8, nor); y = rg.uniform(0.2, 0.8, nor); X = np.empty((T, nor)); Y = np.empty((T, nor))
    for i in range(burn+T):
        x, y = f(x), (1-eps)*f(y)+eps*f(x)
        if i >= burn: X[i-burn] = x; Y[i-burn] = y
    return X, Y
def te(src, dst, B=6):
    # T_{src->dst} = I(dst_{n+1}; src_n | dst_n), uniform bins on [0,1], history length 1; all in bits
    s = np.minimum((src[:-1]*B).astype(int), B-1).ravel(); d0 = np.minimum((dst[:-1]*B).astype(int), B-1).ravel(); d1 = np.minimum((dst[1:]*B).astype(int), B-1).ravel()
    c = np.bincount((d1*B+d0)*B+s, minlength=B**3).reshape(B, B, B).astype(float); p = c/c.sum()   # [d1,d0,s]
    p_d0 = p.sum((0, 2)); p_d1d0 = p.sum(2); p_d0s = p.sum(0); T = 0.0
    for a in range(B):
        for b in range(B):
            for k in range(B):
                if p[a, b, k] > 0: T += p[a, b, k]*np.log2(p[a, b, k]*p_d0[b]/(p_d1d0[a, b]*p_d0s[b, k]))
    return T
eps = np.arange(0, 1.001, 0.05); TX = []; TY = []; err = []
for e in eps:
    X, Y = sim(e); TX.append(te(X, Y)); TY.append(te(Y, X)); err.append(np.abs(Y[-1]-X[-1]).mean())
    print(round(e, 2), round(TX[-1], 4), round(TY[-1], 4), 'sync err', err[-1], flush=True)
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0))
ax[0].plot(eps, TX, 'k-o', ms=3, label=r'$T_{X\to Y}$'); ax[0].plot(eps, TY, 'r--s', ms=3, label=r'$T_{Y\to X}$')
ax[0].set_xlabel(r'coupling $\epsilon$'); ax[0].set_ylabel('transfer entropy (bit)'); ax[0].legend()
X, Y = sim(0.2, 1, 60, 500, 1); ax[1].plot(X[:, 0], 'k-o', ms=2, lw=0.6, label='$x_n$ (driver)'); ax[1].plot(Y[:, 0], 'r--s', ms=2, lw=0.6, label='$y_n$ (driven), $\\epsilon=0.2$')
ax[1].set_xlabel('iteration $n$'); ax[1].set_ylabel('state'); ax[1].legend(fontsize=7, loc='lower right', ncol=1)
fs.save(fig, 'ch23_te', params=dict(r=r, B=6, orbits=400, T=5000))
