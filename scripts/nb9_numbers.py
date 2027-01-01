"""nb9: numbers quoted in notes/onenote/nb9.tex (information-theory items and transfer-entropy test)."""
import numpy as np, math
from math import comb, log2, log
h = lambda p: -p*log2(p)-(1-p)*log2(1-p)
print('h(0.1)', h(0.1), 'C_BSC(0.1)', 1-h(0.1))
# Hamming(7,4) over BSC(0.1)
p = 0.1; print('Hamming(7,4) rate', 4/7, 'P(block error)', 1-((1-p)**7+7*p*(1-p)**6)); print('repetition-3 error', 3*p**2*(1-p)+p**3)
# M_n
print('ceil(2^(0.5*7))', math.ceil(2**3.5), '2^3.5', 2**3.5)
# false alarm/missed detection gaussian
from scipy.stats import norm
for t in (0.5, 1.5): print('t', t, 'alpha', norm.sf(t), 'beta', norm.cdf(t-1))
# likelihood ratio
print('E_P logLambda nats', 0.6*log(1.2)+0.4*log(0.8), 'bits', (0.6*log(1.2)+0.4*log(0.8))/log(2), 'n=100 60 heads ln', 60*log(1.2)+40*log(0.8), math.exp(60*log(1.2)+40*log(0.8)))
# capacity estimate
N = 10000; k = 1020; d = k/N; se = math.sqrt(d*(1-d)/N); C = 1-h(d); dC = log2((1-d)/d)
print('delta_hat', d, 'se', se, 'C_hat', C, 'dC/ddelta', dC, 'se(C)', dC*se, 'C range', 1-h(d-se), 1-h(d+se))
print('3 kHz telephone: W log2(1+1000)', 3000*log2(1001))
# packing example n=20
n = 20; print('2^(n h)', 2**(n*h(0.1)), 'C(20,2)', comb(20, 2), 'Stirling', 2**(n*h(0.1))/math.sqrt(2*math.pi*n*0.1*0.9), 'noise ball n=100 bits', 100*h(0.1), 'max M bits', 100*(1-h(0.1)))
# pilot estimation
for T in (1, 10): print('pilot T', T, 'mse at SNR 10', 1/(T*10))
print('path loss ratio 4^3.5', 4**3.5, 10*math.log10(4**3.5))
# r(n,eps): Bernoulli(0.1), n=100, cover most probable 2^r sequences
from scipy.stats import binom
n, p = 100, 0.1
probs = []; counts = []
for kk in range(0, n+1): probs.append(p**kk*(1-p)**(n-kk)); counts.append(comb(n, kk))
cum_seq = 0; cum_p = 0; rows = []
order = list(range(0, n+1))
def cover(M):
    rem = M; pp = 0
    for kk in order:
        take = min(rem, counts[kk]); pp += take*probs[kk]; rem -= take
        if rem == 0: break
    return pp
for r in (0, 5, 10, 15, 20, 30, 40, 47, 50):
    print('r=%d bits: covered prob %.5f, error %.5f' % (r, cover(2**r), 1-cover(2**r)))
# smallest r for eps
for eps in (0.99, 0.9, 0.5, 0.1, 0.01, 0.001):
    lo = 0
    while 1-cover(2**lo) > eps: lo += 1
    print('eps', eps, 'r', lo, 'bits/symbol', lo/n)
print('H bits/sym', h(0.1), '0.9^100', 0.9**100)
# Newton 2D example
F = lambda v: np.array([v[0]**2+v[1]**2-4, v[0]*v[1]-1]); J = lambda v: np.array([[2*v[0], 2*v[1]], [v[1], v[0]]])
v = np.array([2., 1.]); print('newton 2D')
for i in range(6):
    print(i, v, np.linalg.norm(F(v))); v = v-np.linalg.solve(J(v), F(v))
# transfer entropy test: nonlinear coupling vs linear
rng = np.random.default_rng(0); T = 2_000_000
x = rng.standard_normal(T); w = rng.standard_normal(T)
def te_gauss(x, y):
    Y1 = y[2:]; Y0 = y[1:-1]; X0 = x[1:-1]
    A = np.c_[Y0, np.ones_like(Y0)]; r1 = Y1-A@np.linalg.lstsq(A, Y1, rcond=None)[0]
    B = np.c_[Y0, X0, np.ones_like(Y0)]; r2 = Y1-B@np.linalg.lstsq(B, Y1, rcond=None)[0]
    return 0.5*np.log(r1.var()/r2.var())
def te_bin(x, y, nb=12):
    q = lambda a: np.digitize(a, np.quantile(a, np.linspace(0, 1, nb+1)[1:-1]))
    Y1 = q(y[2:]); Y0 = q(y[1:-1]); X0 = q(x[1:-1])
    def H(*a):
        idx = np.zeros(len(a[0]), int)
        for z in a: idx = idx*nb+z
        c = np.bincount(idx).astype(float); c = c[c > 0]/len(idx); return -(c*np.log(c)).sum()
    return H(Y1, Y0)-H(Y0)-H(Y1, Y0, X0)+H(Y0, X0)
for name, c1, c2 in (('linear', 0.8, 0.0), ('quadratic', 0.0, 0.8)):
    y = np.zeros(T)
    for t in range(T-1): pass
    # vectorised AR(1) driven: y_{t+1}=0.5 y_t + c1 x_t + c2 x_t^2 + 0.5 w_t  (loop via scipy lfilter)
    from scipy.signal import lfilter
    drive = c1*x[:-1]+c2*(x[:-1]**2-1)+0.5*w[:-1]
    y[1:] = lfilter([1.0], [1.0, -0.5], drive)
    print(name, 'TE gaussian (nats)', te_gauss(x, y), 'TE binned (nats)', te_bin(x[:], y[:]), 'binned reverse y->x', te_bin(y, x))
