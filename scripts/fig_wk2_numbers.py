"""Numbers and figures for batch wk2 (items 13-17, 18, 24): coloured noise, mixing channels, TPM capacity, signal-dependent noise, modes."""
import os, sys, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs
import matplotlib.pyplot as plt
rng = np.random.default_rng(1)
def wf(lam, P):
    lam = np.sort(lam); n = len(lam)
    for m in range(n, 0, -1):
        nu = (P + lam[:m].sum()) / m
        if nu >= lam[m-1]: break
    p = np.maximum(nu - lam, 0); return 0.5*np.log2(1 + p/lam).sum(), p, nu
# ---- item 13: coloured (shedding-like) noise covariance, N time samples
N, f0, tc, s2 = 64, 0.2, 20., 1.0
i = np.arange(N); lag = i[:, None] - i[None, :]
K = s2*np.exp(-np.abs(lag)/tc)*np.cos(2*np.pi*f0*lag)
lam = np.linalg.eigvalsh(K)[::-1]
print('13 tr K/N', np.trace(K)/N, 'top eig', lam[:4], 'min', lam.min(), 'sum top4/tr', lam[:4].sum()/lam.sum())
P = 1.0*N  # total power = N*P0 with P0 = 1 (SNR 0 dB per sample vs total noise variance)
Cc, p, nu = wf(lam, P); Cw = 0.5*np.log2(1 + P/N/s2)*N
print('13 capacity coloured', Cc/N, 'white', Cw/N, 'active', (p > 0).sum(), 'nu', nu)
# naive: ignore colour, put power uniformly
Cu = 0.5*np.log2(1 + P/N/lam).sum(); print('13 uniform power on coloured', Cu/N)
# ---- item 14: 2x2 mixing
def mix(c, rho, s2n=0.5):
    H = np.array([[1, c], [c, 1]]); Kx = np.array([[1, rho], [rho, 1]])
    Ky = H@Kx@H.T + s2n*np.eye(2)
    Ixy = 0.5*np.log2(np.linalg.det(Ky)/np.linalg.det(s2n*np.eye(2)))
    # marginal I(X_i;Y_i): Y_i = X_i + c X_j + Z
    vy = 1 + c*c + 2*c*rho + s2n; cxy = 1 + c*rho
    s = 0.5*np.log2(vy/(vy - cxy**2))
    return Ixy, 2*s
for c, rho in [(0, 0), (0.5, 0), (1, 0), (0, 0.8), (0.5, 0.8), (0.5, 1.0), (0.5, -0.5), (1, 1)]:
    a, b = mix(c, rho); print('14 c=%.1f rho=%.1f I=%.4f sumI=%.4f diff=%.4f' % (c, rho, a, b, a-b))
cs = np.linspace(0, 1.5, 100)
fig, ax = plt.subplots()
for r, ls_, col in [(0, '-', 'k'), (0.8, '--', 'r'), (1.0, '-.', 'b')]:
    ax.plot(cs, [mix(c, r)[0]-mix(c, r)[1] for c in cs], ls_, color=col, label=r'$\rho=%.1f$' % r)
ax.axhline(0, color='0.6', lw=0.6); ax.set_xlabel(r'mixing coefficient $c$'); ax.set_ylabel(r'$I(X_1,X_2;Y_1,Y_2)-\sum_i I(X_i;Y_i)$ (bit)'); ax.legend(title=r'input correlation')
fs.save(fig, 'ch04_wk_mixing', params=dict(noise_var=0.5))
# ---- item 15: TPM -> capacity
P3 = np.array([[0.9, 0.1, 0], [0.05, 0.9, 0.05], [0, 0.2, 0.8]])
w, v = np.linalg.eig(P3.T); pi = np.real(v[:, np.argmax(np.real(w))]); pi /= pi.sum()
def mi(q, W):
    py = q@W; m = (q[:, None]*W > 0); return np.sum(np.where(m, q[:, None]*W*np.log2(np.where(W > 0, W, 1)/py[None, :]), 0))
def ba(W, it=5000):
    q = np.ones(len(W))/len(W)
    for _ in range(it):
        py = q@W; d = np.array([np.sum(np.where(W[x] > 0, W[x]*np.log2(np.where(W[x] > 0, W[x], 1)/py), 0)) for x in range(len(W))])
        q = q*2**d; q /= q.sum()
    return mi(q, W), q
Cb, qb = ba(P3); print('15 pi', pi, 'I_stat', mi(pi, P3), 'C', Cb, 'q*', qb)
P2 = P3@P3; print('15 lag2 I_stat', mi(pi, P2), 'C', ba(P2)[0])
# ---- item 16: Gaussian spectral capacity of a flow 'channel'
f = np.linspace(0.005, 1.0, 400); df = f[1]-f[0]
G2 = 1/(1 + ((f-0.2)/0.08)**2)         # receptivity |G|^2, resonance near St=0.2
Sn = 0.02 + 1.0/(1 + ((f-0.2)/0.02)**2)  # wake noise with strong narrow shedding peak
fl = Sn/G2                               # effective noise floor referred to the input
def wfc(fl, Ptot):
    lo, hi = fl.min(), fl.max() + Ptot/df
    for _ in range(100):
        nu = 0.5*(lo+hi); 
        if np.maximum(nu-fl, 0).sum()*df > Ptot: hi = nu
        else: lo = nu
    p = np.maximum(nu-fl, 0); return np.sum(0.5*np.log2(1 + p/fl))*df, p, nu
for Pt in [0.01, 0.1, 1.0]:
    C16, p16, nu16 = wfc(fl, Pt); band = f[p16 > 0]
    Cflat = np.sum(0.5*np.log2(1 + (Pt/(f[-1]-f[0]))/fl))*df
    print('16 Ptot', Pt, 'C (bit per unit St-time)', C16, 'band', band.min(), band.max(), 'flat', Cflat)
C16, p16, nu16 = wfc(fl, 0.1)
fig, ax = plt.subplots(); ax.semilogy(f, fl, 'k-', label=r'$S_n/|G|^2$'); ax.plot(f, np.where(p16 > 0, nu16, np.nan), 'b-', lw=3, alpha=0.5, label='allocated band'); ax.axhline(nu16, color='r', ls='--', label='water level $\\nu$'); ax.set_xlabel(r'$St=fD/U$'); ax.set_ylabel('input-referred noise (arb.)'); ax.legend()
print('16 nu',nu16,'fl(0.2)',fl[np.argmin(abs(f-0.2))],'band excl peak',f[(p16==0)&(f<0.3)]);fs.save(fig, 'ch07_wk_flowcap', params=dict(Ptot=0.1))
# ---- item 17: signal-dependent noise lower bound
for b in [0, 0.1]:
    print('17 b', b, [round(0.5*np.log2(1 + Pp/(1 + b*Pp)), 3) for Pp in [1, 10, 100, 1000]], 'limit', 0.5*np.log2(1+1/b) if b else 'inf')
# ---- item 18: competing modes vs common driver
if os.environ.get('SKIP18'): sys.exit()
dt, T = 0.05, 4000
def sim(g, c, kick=None, seed=0):
    r = np.random.default_rng(seed); n = int(T/dt); z = np.zeros(n)
    for k in range(1, n): z[k] = z[k-1]*(1-dt/20) + np.sqrt(dt)*r.normal()*0.3
    A = np.zeros(n); B = np.zeros(n); A[0] = B[0] = 0.7
    for k in range(n-1):
        sa = 0.5 + c*z[k]; sb = 0.5 - c*z[k]
        A[k+1] = abs(A[k] + dt*A[k]*(sa - A[k]**2 - g*B[k]**2) + 0.05*np.sqrt(dt)*r.normal())
        B[k+1] = abs(B[k] + dt*B[k]*(sb - B[k]**2 - g*A[k]**2) + 0.05*np.sqrt(dt)*r.normal())
        if kick and k == kick[0]: A[k+1] += kick[1]
    return A, B, z
def te(x, y, z=None, lag=10):
    # Gaussian TE x->y (bits), one past value each at spacing lag (decimated), optional conditioning on z
    ys = y[lag:]; yp = y[:-lag]; xp = x[:-lag]
    cols0 = [yp] + ([z[:-lag]] if z is not None else []); cols1 = cols0 + [xp]
    def res(cols):
        M = np.column_stack(cols + [np.ones_like(ys)]); b = np.linalg.lstsq(M, ys, rcond=None)[0]; return np.var(ys - M@b)
    return 0.5*np.log2(res(cols0)/res(cols1))
for name, g, c in [('competition (g=0.5,c=0)', 0.5, 0.0), ('common driver (g=0,c=0.6)', 0.0, 0.6)]:
    A, B, z = sim(g, c); s = 10
    print('18', name, 'corr(A,B)=%.3f' % np.corrcoef(A, B)[0, 1], 'TE A->B %.4f B->A %.4f' % (te(A, B, lag=s), te(B, A, lag=s)),
          'cond z: A->B %.4f B->A %.4f' % (te(A, B, z, s), te(B, A, z, s)))
    # intervention: kick A at many random times, average B response
    resp = []
    for sd in range(40):
        k0 = 4000; A0, B0, _ = sim(g, c, seed=100+sd); A1, B1, _ = sim(g, c, kick=(k0, 0.5), seed=100+sd)
        resp.append(B1[k0:k0+200]-B0[k0:k0+200])
    resp = np.mean(resp, 0); print('   mean response of B to a kick of A: min %.4f at t=%.1f; at t=2: %.4f' % (resp.min(), resp.argmin()*dt, resp[int(2/dt)]))
