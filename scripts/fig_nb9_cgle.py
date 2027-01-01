"""nb9: linear complex Ginzburg-Landau model of convective/absolute and global instability (ch27)."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs, matplotlib.pyplot as plt
U, c = 1.0, 1.0; mua = U**2/(4*(1+c**2))
# ---- (1) wave packets: A_t + U A_x = mu A + (1+ic) A_xx, exact spectral evolution
L, N = 600., 4096; x = (np.arange(N)-N//2)*L/N; k = 2*np.pi*np.fft.fftfreq(N, L/N)
A0 = np.exp(-x**2/2.); Ah0 = np.fft.fft(A0)
def evolve(mu, t): return np.fft.ifft(Ah0*np.exp((-1j*U*k + mu - (1+1j*c)*k**2)*t))
ts = np.linspace(0, 120, 121); res = {}
for mu in (0.05, 0.25): res[mu] = np.array([np.abs(evolve(mu, t)) for t in ts])
fig = plt.figure(figsize=(11, 3.3)); gs = fig.add_gridspec(1, 5, width_ratios=[1, 1, 0.05, 0.45, 1.1], wspace=0.3)
ax = [fig.add_subplot(gs[0]), fig.add_subplot(gs[1]), None, fig.add_subplot(gs[4])]; cax = fig.add_subplot(gs[2])
sel = (x > -30) & (x < 150)
for a, mu, lab in zip([ax[0], ax[1]], (0.05, 0.25), ('(a)', '(b)')):
    z = np.log10(res[mu][:, sel]/res[mu][0].max()+1e-30)
    cs = a.contourf(x[sel], ts, z, levels=np.linspace(-8, 8, 33), cmap='gray_r', extend='both')
    a.axvline(0, color='r', ls='--', lw=1); a.set_xlabel('$x$'); a.set_ylabel('$t$'); a.text(0.03, 0.92, lab+' $\\mu=%.2f$'%mu, transform=a.transAxes, color='k', bbox=dict(fc='w', ec='none', pad=1))
cb = fig.colorbar(cs, cax=cax); cb.set_label('$\\log_{10}|A|$')
a = ax[3]; fit = {}
for mu, col, ls in ((0.05, 'k', '-'), (0.25, 'r', '--')):
    y = np.log(res[mu][:, N//2]); a.plot(ts, y, color=col, ls=ls, label='$\\mu=%.2f$'%mu)
    m = (ts > 80); p = np.polyfit(ts[m], y[m] + 0.5*np.log(ts[m]), 1); fit[mu] = p[0]
    a.plot(ts[1:], p[0]*ts[1:] + p[1] - 0.5*np.log(ts[1:]), color=col, ls=':', lw=1)
a.set_xlabel('$t$'); a.set_ylabel('$\\ln|A(x=0,t)|$'); a.legend(loc='lower left'); a.text(0.03, 0.92, '(c)', transform=a.transAxes)
a.set_ylim(-14, 6)
fs.save(fig, 'ch27_note_glpacket', params=dict(U=U, c=c, mu=[0.05, 0.25], L=L, N=N))
print('mu_a=', mua, 'measured slopes', {m: round(v, 4) for m, v in fit.items()}, 'theory', {m: round(m-mua, 4) for m in fit})
# ---- (2) global mode with mu(x)=mu0-mu2 x^2: numerical eigenvalues vs analytic formula
mu2 = 0.002; q = np.sqrt(1+1j*c); sq = np.sqrt(mu2)*q  # sqrt(mu2*(1+ic)) (principal branch, Re>0)
Lx, M = 120., 600; xx = np.linspace(-Lx, Lx, M); h = xx[1]-xx[0]
D2 = (np.diag(np.ones(M-1), 1)+np.diag(np.ones(M-1), -1)-2*np.eye(M))/h**2
def glob(mu0, n=0):
    # A = exp(kappa x) B with kappa=-U/(2(1+ic)) removes advection: B_t=(1+ic)B_xx+[mu(x)-U^2/(4(1+ic))]B
    Mx = (1+1j*c)*D2 + np.diag(mu0 - mu2*xx**2 - U**2/(4*(1+1j*c)))
    ev = np.linalg.eigvals(Mx); return ev[np.argmax(ev.real)]
mu0s = np.linspace(0.10, 0.26, 9); num = np.array([glob(m) for m in mu0s])
ana = mu0s - U**2/(4*(1+1j*c)) - sq
thr = mua + np.sqrt(mu2)*q.real
fig, ax = plt.subplots(1, 2, figsize=(8.4, 3.2))
for m0, col, ls in ((0.10, 'b', '-.'), (0.17, 'k', '-'), (0.25, 'r', '--')):
    ax[0].plot(xx, m0 - mu2*xx**2 - mua, color=col, ls=ls, label='$\\mu_0=%.2f$' % m0)
ax[0].axhline(0, color='0.5', lw=0.8); ax[0].set_xlim(-30, 30); ax[0].set_ylim(-0.5, 0.3)
ax[0].set_xlabel('$x$'); ax[0].set_ylabel('$\\omega_{0,i}(x)$'); ax[0].legend(loc='lower center'); ax[0].text(0.03, 0.92, '(a)', transform=ax[0].transAxes)
ax[1].plot(mu0s, mu0s-mua, 'b--', label='$\\max_x\\omega_{0,i}=\\mu_0-\\mu_a$')
ax[1].plot(mu0s, ana.real, 'k-', label='global mode, analytic')
ax[1].plot(mu0s, num.real, 'ro', mfc='none', label='global mode, matrix eigenvalue')
ax[1].axhline(0, color='0.5', lw=0.8); ax[1].axvline(mua, color='b', ls=':', lw=1); ax[1].axvline(thr, color='k', ls=':', lw=1)
ax[1].set_xlabel('$\\mu_0$'); ax[1].set_ylabel('growth rate'); ax[1].legend(loc='upper left'); ax[1].text(0.9, 0.06, '(b)', transform=ax[1].transAxes)
fig.tight_layout(); fs.save(fig, 'ch27_note_glglobal', params=dict(U=U, c=c, mu2=mu2, M=M, Lx=Lx))
print('mu_a', mua, 'global thr analytic', thr, 'max |num-ana| real', np.abs(num-ana).max())
print('global freq at mu0=0.25: num', num[-1].imag, 'ana', ana[-1].imag, '; sampled sigma at 0.25', num[-1].real)
