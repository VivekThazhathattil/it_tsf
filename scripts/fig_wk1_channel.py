"""wk1 information-theory demos: (a) MI along a chain of stations, (b) waterfilling for a resonant wake channel, (c) coloured vs white noise."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs, matplotlib.pyplot as plt
rng = np.random.default_rng(1)
def mi_hist(x, y, b=40):
    p, _, _ = np.histogram2d(x, y, bins=b); p /= p.sum(); px, py = p.sum(1, keepdims=True), p.sum(0, keepdims=True); m = p > 0
    return (p[m]*np.log2(p[m]/(px@py)[m])).sum()
# (a) chain of stations
n, J, a = 400000, 7, 0.8
X = [rng.standard_normal(n)]; Xn = [X[0].copy()]
for j in range(J):
    X.append(a*X[-1]+np.sqrt(1-a*a)*rng.standard_normal(n))            # linear Gaussian hop, unit variance kept
    Xn.append(np.tanh(2*Xn[-1])*0.9+0.35*rng.standard_normal(n))        # saturating hop
js = np.arange(1, J+1)
th = -0.5*np.log2(1-a**(2*js))
lin_h = [mi_hist(X[0], X[j]) for j in js]; lin_c = [-0.5*np.log2(1-np.corrcoef(X[0], X[j])[0, 1]**2) for j in js]
nl_h = [mi_hist(Xn[0], Xn[j]) for j in js]; nl_c = [-0.5*np.log2(1-np.corrcoef(Xn[0], Xn[j])[0, 1]**2) for j in js]
print('theory', np.round(th, 3)); print('lin hist', np.round(lin_h, 3)); print('lin corr', np.round(lin_c, 3))
print('nonlin hist', np.round(nl_h, 3)); print('nonlin corr', np.round(nl_c, 3))
fig, ax = plt.subplots()
ax.plot(js, th, 'k-', label='linear hops: exact'); ax.plot(js, lin_h, 'ro', mfc='none', label='linear hops: histogram')
ax.plot(js, nl_h, 'b--s', ms=4, label='saturating hops: histogram'); ax.plot(js, nl_c, 'c:^', ms=4, label='saturating hops: from correlation only')
ax.set_xlabel('number of stations $j$ between inlet and probe'); ax.set_ylabel(r'$I(X_0;X_j)$ (bit)'); ax.legend(); fig.tight_layout()
fs.save(fig, 'ch23_wk_chain', params=dict(n=n, a=a, bins=40))
# (b) waterfilling, resonant channel; frequency in units of the shedding frequency, capacity in bit per shedding period
f = np.linspace(1e-4, 2, 20001); df = f[1]-f[0]
H2 = 1+4/(1+((f-1)/0.1)**2); Sz = 0.05+20*0.02**2/((f-1)**2+0.02**2)
def wf(Neff, P):
    lo, hi = Neff.min(), Neff.max()+P/(f[-1]-f[0])*10+P
    for _ in range(100):
        nu = (lo+hi)/2; pw = np.clip(nu-Neff, 0, None)
        if pw.sum()*df > P: hi = nu
        else: lo = nu
    return pw
P = 1.0
N0 = np.full_like(f, 0.05); Neff_body = Sz/H2; Neff_noshed = 0.05/H2
C = {}
for name, Ne in [('no body (H=1, floor only)', N0), ('body: gain only (no shedding noise)', Neff_noshed), ('body: gain + shedding noise', Neff_body)]:
    pw = wf(Ne, P); C[name] = (pw, Ne, np.sum(np.log2(1+pw/Ne))*df); print(name, 'C=%.3f bit per shedding period' % C[name][2], 'band used %.3f' % (np.sum(pw > 0)*df))
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
ax[0].semilogy(f, Sz, 'r-', label=r'noise PSD $S_z$'); ax[0].semilogy(f, H2, 'b--', label=r'gain $|H|^2$'); ax[0].semilogy(f, Neff_body, 'k-.', label=r'$S_z/|H|^2$')
ax[0].set_xlabel(r'$f/f_s$'); ax[0].set_ylabel('PSD or gain (arb. units)'); ax[0].legend(loc='upper left')
pw = C['body: gain + shedding noise'][0]; ax[1].plot(f, pw, 'k-', label='water-filling power'); ax[1].plot(f, C['no body (H=1, floor only)'][0], 'r--', label='no body')
ax[1].set_xlabel(r'$f/f_s$'); ax[1].set_ylabel('input power density'); ax[1].legend(loc='lower left'); fig.tight_layout()
fs.save(fig, 'ch23_wk_waterfill', params=dict(P=P, floor=0.05, peak_gain=5, shed_peak=20))
# (c) coloured vs white noise of equal in-band power
sig2, tau = 1.0, 1.0
def cap_col(B, P):
    f = np.linspace(0, B, 40001); df = f[1]-f[0]; N = 4*sig2*tau/(1+(2*np.pi*f*tau)**2)
    lo, hi = N.min(), N.max()+2*P/B+1
    for _ in range(100):
        nu = (lo+hi)/2; pw = np.clip(nu-N, 0, None)
        if pw.sum()*df > P: hi = nu
        else: lo = nu
    Pn = N.sum()*df; Nw = Pn/B
    return np.sum(np.log2(1+pw/N))*df, B*np.log2(1+P/(Nw*B)), Pn
Bs = np.array([0.05, 0.1, 0.2, 0.5, 1, 2, 5]); P = 1.0
res = np.array([cap_col(B, P) for B in Bs]); print('B', Bs); print('Ccol', np.round(res[:, 0], 4)); print('Cwhite', np.round(res[:, 1], 4)); print('noise power', np.round(res[:, 2], 4))
fig, ax = plt.subplots(); ax.semilogx(Bs*2*np.pi*tau, res[:, 0]/res[:, 1], 'k-o', ms=4)
ax.axhline(1, color='0.5', lw=.8); ax.set_xlabel(r'$2\pi B\tau$ (band width / noise corner frequency)'); ax.set_ylabel(r'$C_{\rm coloured}/C_{\rm white}$'); fig.tight_layout()
fs.save(fig, 'ch07_wk_coloured', params=dict(sigma2=sig2, tau=tau, P=P))
# sampling-interval whiteness
for dt in [0.5, 1, 3, 5]: print('sample interval', dt, 'tau: lag-1 correlation', round(np.exp(-dt), 4))
