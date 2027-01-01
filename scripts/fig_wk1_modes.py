"""wk1: (a) noise-induced loss of phase locking of two coupled shear-layer oscillators; (b) transfer entropy vs lag with a common driver."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs, matplotlib.pyplot as plt
from scipy.special import i0, i1
rng = np.random.default_rng(2)
# (a) dDelta = -K sin(Delta) dt + sqrt(2 D) dW; stationary p ~ exp((K/D) cos Delta); R=<cos Delta>=I1(K/D)/I0(K/D)
Ds = np.array([0.05, 0.1, 0.2, 0.5, 1, 2, 5]); fig, ax = plt.subplots(); Dd = np.logspace(-2, 1, 200)
for i, (K, lab) in enumerate([(2.0, r'strong coupling, $K=2$'), (0.5, r'weak coupling, $K=0.5$')]):
    ax.semilogx(Dd, i1(K/Dd)/i0(K/Dd), color=fs.C['kr'[i]], ls=fs.LS[i], label=lab+' (exact)')
    sim = []
    for D in Ds:
        dt = 0.01; n = 20000; M = 400; d = rng.uniform(-np.pi, np.pi, M); acc = 0; cnt = 0
        for s in range(n):
            d += -K*np.sin(d)*dt+np.sqrt(2*D*dt)*rng.standard_normal(M)
            if s > 5000 and s % 20 == 0: acc += np.cos(d).mean(); cnt += 1
        sim.append(acc/cnt)
    ax.plot(Ds, sim, 'o', color=fs.C['kr'[i]], mfc='none'); print(K, np.round(sim, 3), np.round(i1(K/Ds)/i0(K/Ds), 3))
ax.set_xlabel(r'phase-noise intensity $D$ (rate units of $K$)'); ax.set_ylabel(r'locking $\langle\cos\Delta\rangle$'); ax.legend(); fig.tight_layout()
fs.save(fig, 'ch27_wk_locking', params=dict(K=[2, .5], dt=.01))
# (b) Gaussian (linear) transfer entropy TE_{X->Y}(lag) = 1/2 ln(var(Y_t|Y_{t-1}) / var(Y_t|Y_{t-1}, X_{t-lag}))
n = 200000; d = 3; Tu = np.zeros(n); As = np.zeros(n); Aa = np.zeros(n); W = np.zeros(n)
e = rng.standard_normal((4, n))
for t in range(d+1, n):
    Tu[t] = 0.9*Tu[t-1]+e[0, t]
    As[t] = 0.7*As[t-1]-0.3*Tu[t-d]+e[1, t]
    Aa[t] = 0.7*Aa[t-1]+0.3*Tu[t-d]+e[2, t]
def te_lag(x, y, lag):
    # predict y[t] from y[t-1] with and without x[t-lag]
    t0 = max(lag, 1); yt = y[t0:]; y1 = y[t0-1:-1]; xl = x[t0-lag:len(x)-lag]
    r0 = np.var(yt-np.c_[y1]@np.linalg.lstsq(np.c_[y1], yt, rcond=None)[0]); A = np.c_[y1, xl]; r1 = np.var(yt-A@np.linalg.lstsq(A, yt, rcond=None)[0])
    return 0.5*np.log(r0/r1)
lags = np.arange(1, 11)
t1 = [te_lag(Tu, As, l) for l in lags]; t2 = [te_lag(Tu, Aa, l) for l in lags]; t3 = [te_lag(As, Aa, l) for l in lags]; t4 = [te_lag(Aa, Tu, l) for l in lags]
sur = [te_lag(np.roll(Tu, 50000), As, l) for l in lags]
for nm, v in [('Tu->As', t1), ('Tu->Aa', t2), ('As->Aa', t3), ('Aa->Tu', t4), ('shifted surrogate', sur)]: print(nm, np.round(v, 4))
# conditioning on Tu removes the spurious As->Aa
def te_cond(x, y, z, lag, lz):
    t0 = max(lag, lz, 1); yt = y[t0:]; y1 = y[t0-1:-1]; xl = x[t0-lag:len(x)-lag]; zl = z[t0-lz:len(z)-lz]
    def r(A): return np.var(yt-A@np.linalg.lstsq(A, yt, rcond=None)[0])
    return 0.5*np.log(r(np.c_[y1, zl])/r(np.c_[y1, zl, xl]))
print('As->Aa given Tu(t-3):', np.round([te_cond(As, Aa, Tu, l, d) for l in lags], 4))
fig, ax = plt.subplots()
for i, (v, lab) in enumerate([(t1, r'$T_{Tu\to A_s}$'), (t2, r'$T_{Tu\to A_a}$'), (t3, r'$T_{A_s\to A_a}$ (no direct link)'), (t4, r'$T_{A_a\to Tu}$ (reverse)')]):
    ax.plot(lags, v, color=fs.C['krbc'[i]], ls=fs.LS[i], marker='os^v'[i], ms=4, label=lab)
ax.set_xlabel('lag $\\ell$ (samples)'); ax.set_ylabel('transfer entropy (nat)'); ax.legend(); fig.tight_layout()
fs.save(fig, 'ch23_wk_te', params=dict(n=n, delay=d, a_s=.7, c=.3))
