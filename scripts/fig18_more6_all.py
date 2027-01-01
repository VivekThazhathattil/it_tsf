"""ch18 round-6 figures: ETW gap, line-network reuse, full-duplex self-interference, Poisson network success, wired vs wireless cut, relay vs power vs antennas."""
import numpy as np, figstyle as fs
from scipy.optimize import linprog
from scipy.special import gamma
import itertools
plt = fs.plt
C = lambda x: np.log2(1+x)
# (A) ETW: symmetric HK with private power lam=min(1,1/I), LP over (rc,rp) for the MAC (u1,v1,u2) at each receiver
def hk_sum(S, I, lam):
    n = 1+I*lam; p = {'u1': S*(1-lam), 'v1': S*lam, 'u2': I*(1-lam)}
    names = ['u1','v1','u2']; A = []; b = []
    # variables x=(rc,rp): R_u1=rc,R_v1=rp,R_u2=rc
    coef = {'u1': (1,0), 'v1': (0,1), 'u2': (1,0)}
    for k in range(1,4):
        for T in itertools.combinations(names,k):
            A.append([sum(coef[t][0] for t in T), sum(coef[t][1] for t in T)]); b.append(C(sum(p[t] for t in T)/n))
    r = linprog([-2,-2], A_ub=A, b_ub=b, bounds=[(0,None)]*2)
    return -r.fun
def outer(S, I):
    return min(2*C(S), C(S+I)+C(S/(1+I)), 2*C(I+S/(1+I)))
def tin(S, I): return 2*C(S/(1+I))
Ss = np.array([10, 100, 1000, 10000.]); Is = np.logspace(-1, 4, 60)
fig, ax = plt.subplots(1, 2, figsize=(7.6, 3.3)); gmax = 0
print('--- A ETW: max over grid of (outer - HK)/2 per user')
for j, S in enumerate(Ss):
    g = np.array([(outer(S, I)-hk_sum(S, I, min(1, 1/I)))/2 for I in Is]); gmax = max(gmax, g.max())
    ax[0].semilogx(Is, g, color=fs.C['krbc'[j]], ls=fs.LS[j], label='$S=10^{%d}$' % int(np.log10(S)))
    print('S=%g gap max %.3f at I=%.3g' % (S, g.max(), Is[g.argmax()]))
S0, I0 = 100, 30.
for lam in [0, 1/I0, 0.2, 0.5, 1]: print('S=100 I=30 lam=%.3f HK sum %.3f' % (lam, hk_sum(S0, I0, lam)))
print('outer %.3f tin %.3f hk(ETW) %.3f' % (outer(S0, I0), tin(S0, I0), hk_sum(S0, I0, 1/I0)))
ax[0].set_xlabel('interference-to-noise ratio $I$'); ax[0].set_ylabel('gap per user (bit/use)'); ax[0].legend(); ax[0].axhline(1, color='gray', lw=.6)
Il = np.logspace(-1, 4, 60)
ax[1].semilogx(Il, [outer(100, I) for I in Il], 'k-', label='outer bound'); ax[1].semilogx(Il, [hk_sum(100, I, min(1, 1/I)) for I in Il], 'r--', label='simple HK')
ax[1].semilogx(Il, [tin(100, I) for I in Il], 'b-.', label='treat as noise'); ax[1].set_xlabel('interference-to-noise ratio $I$'); ax[1].set_ylabel('sum rate (bit/use), $S=100$'); ax[1].legend()
fig.tight_layout(); fs.save(fig, 'ch18_more6_etw', params=dict(S=list(Ss)))
print('overall max gap', gmax)
# (B) line network: SINR with spatial reuse every k-th hop, alpha=3, hop SNR 100 (noise only)
print('--- B line reuse'); al = 3; S1 = 100; ks = np.arange(1, 13); thr = []; sinr = []
for k in ks:
    pos = np.arange(-60, 61); tx = pos[pos % k == 0]; rx0 = 0.0; txd = 0.0  # transmitter at 0, receiver at +1
    I = sum((1/abs(1-t))**al for t in tx if t != 0 and abs(1-t) > 0) if k > 1 else 0
    if k == 1: I = 0; 
    # note k=1: neighbour transmitter at +1 is the receiver itself (half-duplex violation) -> rate 0
    s = S1/(1+S1*I) if k > 1 else 0.; sinr.append(s); thr.append(C(s)/k if k > 1 else 0.)
    print('k=%d SINR=%.2f (%.1f dB) rate/active=%.3f thr=%.3f' % (k, s, 10*np.log10(s) if s > 0 else -99, C(s), thr[-1]))
fig, ax = plt.subplots(figsize=(5.2, 3.2)); ax.plot(ks, thr, 'ko-', label='end-to-end rate (rate per active hop / $k$)'); ax.plot(ks, [C(x) for x in sinr], 'r--s', label='rate per active hop')
ax.axhline(0, color='gray', lw=.5); ax.set_xlabel('reuse distance $k$ (every $k$-th hop transmits)'); ax.set_ylabel('end-to-end rate (bit/use)'); ax.legend(); fig.tight_layout(); fs.save(fig, 'ch18_more6_reuse', params=dict(alpha=al, S1=S1))
# (C) full duplex vs half duplex relay with residual self-interference
print('--- C FD'); S_SR = 100.; S_RD = 100.; Pr_dB = 110.; c1, c2 = C(S_SR), C(S_RD); hd = c1*c2/(c1+c2)
can = np.linspace(0, 130, 261); fd = [min(C(S_SR/(1+10**((Pr_dB-c)/10))), c2) for c in can]
print('HD %.3f ideal FD %.3f' % (hd, min(c1, c2)))
need = lambda target: 10*np.log10(10**(Pr_dB/10)*1/((S_SR/(2**target-1)-1))) if False else None
def canc_for(target):  # smallest cancellation (dB) s.t. FD rate >= target
    sinr = 2**target-1; beta_Pr = S_SR/sinr-1; return Pr_dB-10*np.log10(beta_Pr)
print('cancellation for FD=HD: %.1f dB; for 90%% of ideal: %.1f dB; 99%%: %.1f dB' % (canc_for(hd), canc_for(.9*c2), canc_for(.99*c2)))
fig, ax = plt.subplots(figsize=(5.2, 3.2)); ax.plot(can, fd, 'k-', label='full duplex'); ax.axhline(hd, color='r', ls='--', label='half duplex'); ax.axhline(c2, color='b', ls='-.', label='ideal full duplex')
ax.set_xlabel('self-interference cancellation (dB)'); ax.set_ylabel('end-to-end rate (bit/use)'); ax.legend(loc='lower right'); fig.tight_layout(); fs.save(fig, 'ch18_more6_fd', params=dict(S=100, Pr_dB=Pr_dB))
# (D) PPP success probability alpha=4, Rayleigh, r=1, active density lam_a
print('--- D PPP'); rng = np.random.default_rng(1); al = 4; Rd = 60.; lam = 0.02; trials = 40000
theta = np.array([0.25, 0.5, 1, 2, 4, 8]); ok = np.zeros(len(theta))
for t in range(trials):
    n = rng.poisson(lam*np.pi*Rd**2); r = Rd*np.sqrt(rng.random(n)); h = rng.exponential(size=n); I = np.sum(h*r**(-al)); h0 = rng.exponential()
    ok += (h0/I > theta) if n > 0 else 1
mc = ok/trials; th = np.exp(-lam*np.pi*theta**(2/al)*gamma(1+2/al)*gamma(1-2/al)); th4 = np.exp(-lam*theta**.5*np.pi**2/2)
for i in range(len(theta)): print('theta=%.2f MC %.4f formula %.4f formula(pi^2/2) %.4f' % (theta[i], mc[i], th[i], th4[i]))
ths = np.logspace(-1.5, 1.2, 100); fig, ax = plt.subplots(figsize=(5.2, 3.2)); ax.semilogx(ths, np.exp(-lam*np.pi**2/2*ths**.5), 'k-', label='formula'); ax.semilogx(theta, mc, 'ro', label='Monte Carlo')
ax.set_xlabel('SIR threshold $\\theta$'); ax.set_ylabel('success probability'); ax.legend(); fig.tight_layout(); fs.save(fig, 'ch18_more6_ppp', params=dict(lam=lam, alpha=al, trials=trials))
# spatial throughput lam_a * Ps * log2(1+theta): maximise over theta for fixed lam_a r^2
print('spatial throughput'); T = lambda th_, l=lam: l*np.exp(-l*np.pi**2/2*th_**.5)*C(th_)
tt = np.logspace(-2, 3, 2000); v = T(tt); print('max over theta at theta=%.2f value %.5f' % (tt[v.argmax()], v.max()))
for l in [0.005, 0.02, 0.08]:
    v = T(tt, l); print('lam=%.3f best theta %.2f Ps %.3f throughput %.4f' % (l, tt[v.argmax()], np.exp(-l*np.pi**2/2*tt[v.argmax()]**.5), v.max()))
# (E) wired vs wireless cuts
print('--- E cuts'); S_SD, S_SR, S_RD = 10., 10., 10.
print('wired-style cut S: %.3f ; wireless broadcast cut S (SIMO): %.3f ; wireless cut D (MISO coherent): %.3f ; ' % (C(S_SR)+C(S_SD), C(S_SR+S_SD), C((np.sqrt(S_SD)+np.sqrt(S_RD))**2)), 'wired-style D cut %.3f' % (C(S_SD)+C(S_RD)))
# (F) relay vs power vs antennas, S(D)=1e4 (100/D)^3
print('--- F options'); Dm = np.linspace(200, 3000, 200); S = lambda d: 1e4*(100/d)**3
direct = C(S(Dm)); p3 = C(2*S(Dm)); ant = C(2*S(Dm)); mrc2 = C(2*S(Dm))
def hd_relay(d):
    s = S(d/2); c = C(s); return c/2  # symmetric hops: t=1/2
def fd_relay(d): return C(S(d/2))
fig, ax = plt.subplots(figsize=(5.2, 3.3))
ax.semilogy(Dm, direct, 'k-', label='direct'); ax.semilogy(Dm, C(2*S(Dm)), 'r--', label='direct, $+3$ dB power'); ax.semilogy(Dm, [hd_relay(d) for d in Dm], 'c:', label='half-duplex relay at midpoint'); ax.semilogy(Dm, [fd_relay(d) for d in Dm], 'm-', label='full-duplex relay at midpoint')
ax.set_xlabel('source--destination distance (m)'); ax.set_ylabel('rate (bit/use)'); ax.legend(fontsize=8); fig.tight_layout(); fs.save(fig, 'ch18_more6_options', params=dict(alpha=3))
for d in [500, 1000, 2000, 3000]: print('D=%d: S=%.2f dir %.3f +3dB %.3f HDrelay %.3f FDrelay %.3f' % (d, S(d), C(S(d)), C(2*S(d)), hd_relay(d), fd_relay(d)))
for d in [500, 1000, 2000, 3000]: print('D=%d  rx-antenna(MRC,2) %.3f' % (d, C(2*S(d))))

from scipy.optimize import brentq
print('HD relay beats direct beyond D=%.0f m; beats +3dB beyond %.0f m'%(brentq(lambda d:hd_relay(d)-C(S(d)),300,3000),brentq(lambda d:hd_relay(d)-C(2*S(d)),300,3000)))
