"""ch19 round-6 figures: ADC-quantised capacity, link budget, high-SNR MIMO offset, capacity distribution, MIMO vs LOS, CSIT array gain."""
import numpy as np, figstyle as fs
from scipy import stats
from scipy.special import digamma
from scipy.integrate import quad
plt = fs.plt; rng = np.random.default_rng(6)
def h2(p): p = np.clip(p, 1e-300, 1-1e-16); return -p*np.log2(p)-(1-p)*np.log2(1-p)
# (A) BPSK input +-sqrt(rho), unit-variance real noise; unquantised soft output vs b-bit uniform quantiser
def soft(rho):
    a = np.sqrt(rho); f = lambda y: stats.norm.pdf(y-a)*np.log2(2*stats.norm.pdf(y-a)/(stats.norm.pdf(y-a)+stats.norm.pdf(y+a)))
    return quad(f, -12+a*0, 12+a, limit=200)[0] if False else quad(f, a-12, a+12, limit=400)[0]
def quant(rho, b, step):
    a = np.sqrt(rho); M = 2**b; edges = (np.arange(1, M)-M/2)*step; cdf = lambda m: stats.norm.cdf(np.r_[-np.inf, edges, np.inf]-m)
    P1 = np.diff(cdf(a)); P0 = np.diff(cdf(-a)); Pm = (P1+P0)/2
    from scipy.special import xlogy
    return 0.5*np.sum(xlogy(P1, P1/np.where(Pm>0,Pm,1)))/np.log(2)+0.5*np.sum(xlogy(P0, P0/np.where(Pm>0,Pm,1)))/np.log(2)
def qbest(rho, b):
    if b == 1: return quant(rho, 1, 1.0)
    return max(quant(rho, b, s) for s in np.linspace(0.05, 2.5, 120)*max(1, np.sqrt(rho)/ (2**b/2)))
snr_dB = np.arange(-20, 21, 2.); rho = 10**(snr_dB/10)
S = np.array([soft(r) for r in rho]); Q1 = np.array([quant(r, 1, 1.) for r in rho]); Q2 = np.array([qbest(r, 2) for r in rho]); Q3 = np.array([qbest(r, 3) for r in rho])
G = 0.5*np.log2(1+rho)
print('--- A ADC'); 
for i in [0, 5, 10, 15, 20]: print('snr %5.1f dB: gauss %.4f bpsk-soft %.4f 3bit %.4f 2bit %.4f 1bit %.4f' % (snr_dB[i], G[i], S[i], Q3[i], Q2[i], Q1[i]))
for r in [1e-3, 1e-4]: print('low snr ratio 1bit/soft', quant(r, 1, 1.)/soft(r), '2/pi=', 2/np.pi)
fig, ax = plt.subplots(figsize=(5.2, 3.3)); 
for j, (y, l) in enumerate([(G, 'Gaussian input, no quantiser'), (S, 'BPSK, unquantised output'), (Q3, '3-bit ADC'), (Q2, '2-bit ADC'), (Q1, '1-bit ADC')]): ax.semilogy(snr_dB, y, color=fs.C['krbcm'[j]], ls=fs.LS[j], label=l)
ax.set_xlabel('SNR $\\rho$ (dB)'); ax.set_ylabel('capacity (bit per real use)'); ax.set_ylim(1e-3, 3); ax.legend(fontsize=8); fig.tight_layout(); fs.save(fig, 'ch19_more6_adc', params=dict(modulation='BPSK'))
# (B) link budget
print('--- B link budget'); f = 2.4e9; lam = 3e8/f; Pt = 10.; NF = 6.; W = 1e6; N = -174+10*np.log10(W)+NF
fspl = lambda d: 20*np.log10(4*np.pi*d/lam); print('lambda %.4f m, noise %.1f dBm, FSPL(100)=%.2f' % (lam, N, fspl(100)))
for d in [10, 100, 300, 1000]: print('d=%d: Prx=%.1f dBm SNR=%.1f dB Shannon %.2f Mbit/s' % (d, Pt-fspl(d), Pt-fspl(d)-N, W*np.log2(1+10**((Pt-fspl(d)-N)/10))/1e6))
Rbit = 5e6; snr_need = 2**(Rbit/W)-1; need_dB = 10*np.log10(snr_need); imp = 3.; margin = -10*np.log10(-np.log(1-0.01)) * -1
fm = 10*np.log10(1/(-np.log(1-0.01))); print('need Shannon %.2f dB, +impl %.0f -> %.2f dB, Rayleigh 1%% margin %.2f dB' % (need_dB, imp, need_dB+imp, fm))
Lmax = Pt-N-(need_dB+imp)-fm; print('max path loss %.2f dB' % Lmax)
d_fs = 10**((Lmax)/20)*lam/(4*np.pi); L1 = fspl(1.0); d_3 = 10**((Lmax-L1)/30); d_2 = 10**((Lmax-L1)/20)
print('range free space %.1f m ; exponent 3 beyond 1 m %.1f m ; check 2 %.1f' % (d_fs, d_3, d_2)); print('range without fading margin FS %.1f' % (10**((Pt-N-(need_dB+imp))/20)*lam/(4*np.pi)))
d = np.logspace(0, 3.3, 200); fig, ax = plt.subplots(figsize=(5.2, 3.3))
ax.semilogx(d, Pt-fspl(d)-N, 'k-', label='free space (exponent 2)'); ax.semilogx(d, Pt-L1-30*np.log10(d)-N, 'r--', label='exponent 3 beyond 1 m')
ax.axhline(need_dB+imp, color='b', ls='-.', label='needed SNR (5 bit/s/Hz, +3 dB)'); ax.axhline(need_dB+imp+fm, color='c', ls=':', label='+ fading margin (1% outage)')
ax.set_xlabel('distance (m)'); ax.set_ylabel('mean SNR (dB)'); ax.legend(fontsize=8); fig.tight_layout(); fs.save(fig, 'ch19_more6_budget', params=dict(f=f, Pt=Pt, NF=NF, W=W))
# (C) high-SNR offset
print('--- C offset'); 
def mc_C(n, rho, T=20000):
    H = (rng.standard_normal((T, n, n))+1j*rng.standard_normal((T, n, n)))/np.sqrt(2); M = np.eye(n)+rho/n*H@H.conj().transpose(0, 2, 1)
    return np.log2(np.linalg.det(M).real)
for n in [1, 2, 4]:
    off = np.sum(digamma(np.arange(1, n+1)))/np.log(2)
    for rdB in [10, 20, 30]:
        r = 10**(rdB/10); c = mc_C(n, r); print('n=%d snr=%d dB: MC %.3f approx %.3f' % (n, rdB, c.mean(), n*np.log2(r/n)+off))
    print('n=%d offset sum psi(k)/ln2 = %.4f' % (n, off))
sn = np.arange(0, 41, 2.); fig, ax = plt.subplots(figsize=(5.2, 3.3))
for j, n in enumerate([1, 2, 4]):
    off = np.sum(digamma(np.arange(1, n+1)))/np.log(2); ax.plot(sn, [mc_C(n, 10**(s/10), 6000).mean() for s in sn], color=fs.C['krb'[j]], ls=fs.LS[0], label='$n=%d$ simulation' % n)
    ax.plot(sn, [n*np.log2(10**(s/10)/n)+off for s in sn], color=fs.C['krb'[j]], ls=fs.LS[1], lw=1)
ax.set_ylim(0, 30); ax.set_xlabel('SNR (dB)'); ax.set_ylabel('ergodic capacity (bit/use)'); ax.legend(fontsize=8, loc='lower right'); fig.tight_layout(); fs.save(fig, 'ch19_more6_offset')
# (D) distribution of capacity
print('--- D distribution'); rho = 10.; fig, ax = plt.subplots(figsize=(5.2, 3.3))
for j, n in enumerate([1, 2, 4, 8]):
    c = mc_C(n, rho, 100000); q = np.quantile(c, [0.01, 0.1, 0.5]); print('n=%d mean %.3f std %.3f  1%%: %.3f 10%%: %.3f median %.3f ; mean-2.33std %.3f' % (n, c.mean(), c.std(), q[0], q[1], q[2], c.mean()-2.326*c.std()))
    xs = np.sort(c)[::50]; ax.plot(xs, np.arange(len(xs))/len(xs), color=fs.C['krbc'[j]], ls=fs.LS[j], label='$%d\\times%d$' % (n, n))
ax.set_xlabel('instantaneous capacity (bit/use)'); ax.set_ylabel('cumulative probability'); ax.legend(); fig.tight_layout(); fs.save(fig, 'ch19_more6_cdf', params=dict(snr_dB=10))
# (E) iid vs rank one
print('--- E LOS'); ns = np.arange(1, 9); fig, ax = plt.subplots(figsize=(5.2, 3.3)); Ci = [mc_C(n, 10., 20000).mean() for n in ns]; C1 = [np.log2(1+10.*n) for n in ns]
for n, a, b in zip(ns, Ci, C1): print('n=%d iid %.3f rank-one(equal power) %.3f beamformed %.3f' % (n, a, b, np.log2(1+10.*n*n)))
ax.plot(ns, Ci, 'ko-', label='rich scattering (i.i.d. Rayleigh)'); ax.plot(ns, C1, 'rs--', label='rank-one, equal power'); ax.plot(ns, [np.log2(1+10.*n*n) for n in ns], 'b^-.', label='rank-one, beamformed'); ax.set_xlabel('antennas $n$ at each end'); ax.set_ylabel('capacity at 10 dB (bit/use)'); ax.legend(); fig.tight_layout(); fs.save(fig, 'ch19_more6_rank')
# (F) CSIT array gain
print('--- F CSIT'); fig, ax = plt.subplots(figsize=(5.2, 3.3)); nts = np.arange(1, 9); T = 400000; a = []; b = []
for nt in nts:
    g = rng.gamma(nt, 1., T); a.append(np.mean(np.log2(1+10*g))); b.append(np.mean(np.log2(1+10*g/nt))); print('nt=%d CSIT %.3f noCSIT %.3f  outage(1%%): CSIT %.3f noCSIT %.3f' % (nt, a[-1], b[-1], np.quantile(np.log2(1+10*g), .01), np.quantile(np.log2(1+10*g/nt), .01)))
ax.plot(nts, a, 'ko-', label='transmitter knows $\\mathbf{h}$ (beamforming)'); ax.plot(nts, b, 'rs--', label='no transmitter knowledge'); ax.set_xlabel('transmit antennas $n_t$'); ax.set_ylabel('ergodic capacity at 10 dB (bit/use)'); ax.legend(); fig.tight_layout(); fs.save(fig, 'ch19_more6_csit')
