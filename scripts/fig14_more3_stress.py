"""SGS stress tau=bar(u^2)-bar(u)^2 is not a Reynolds stress: variance split, filter non-idempotence (ch14 more3)."""
from figstyle import *
rng = np.random.default_rng(3); N = 2**16; Lbox = 2*np.pi*8
k = 2*np.pi*np.fft.rfftfreq(N, Lbox/N); amp = np.zeros_like(k); m = k > 0
amp[m] = np.sqrt(k[m]**(-5/3)*(1/(1+(k[m]*0.5)**-2))**0)*(k[m] > 0.5)*np.exp(-(k[m]*0.02)**2)
uh = amp*np.exp(2j*np.pi*rng.random(len(k))); u = np.fft.irfft(uh, n=N); u /= u.std()
G = lambda D: np.exp(-D**2*k**2/24); fl = lambda f, D: np.fft.irfft(np.fft.rfft(f)*G(D), n=N)
x = np.arange(N)*Lbox/N
if __name__ == '__main__':
    print('var u', u.var())
    rows = []
    for D in (4.0, 1.0, 0.25):
        ub = fl(u, D); tau = fl(u*u, D)-ub**2; up = u-ub; ubb = fl(ub, D)
        print('D', D, 'resolved var %.3f' % ub.var(), '<tau> %.3f' % tau.mean(), 'sum %.4f' % (ub.var()+tau.mean()), 'min tau %.2e' % tau.min(), 'std tau/<tau> %.2f' % (tau.std()/tau.mean()), 'rms(bar bar u - bar u)/rms(bar u) %.3f' % (np.std(ubb-ub)/ub.std()), 'rms(bar u\')/rms(u\') %.3f' % (np.std(fl(up, D))/up.std()), 'corr(tau, up^2) %.2f' % np.corrcoef(tau, up**2)[0, 1])
    D = 1.0; ub = fl(u, D); tau = fl(u*u, D)-ub**2
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.4)); s = (x > 20) & (x < 32)
    ax[0].plot(x[s], u[s], 'k-', lw=0.7, label='$u$'); ax[0].plot(x[s], ub[s], 'r--', label=r'$\overline{u}$ ($\Delta=1$)'); ax[0].plot(x[s], np.sqrt(tau[s]), 'b-.', label=r'$\sqrt{\tau}$'); ax[0].set_xlabel('$x$'); ax[0].set_ylabel('velocity (units of $u_{\\rm rms}$)'); ax[0].legend(loc='upper right', ncol=3, fontsize=7); ax[0].set_ylim(-3.5, 4.5)
    h, e = np.histogram(tau/tau.mean(), bins=60, range=(0, 4), density=True); ax[1].plot(0.5*(e[1:]+e[:-1]), h, 'k-', label=r'pdf of $\tau/\langle\tau\rangle$'); ax[1].axvline(1, color='r', ls='--', label=r'$\langle\tau\rangle$')
    ax[1].set_xlabel(r'$\tau/\langle\tau\rangle$'); ax[1].set_ylabel('probability density'); ax[1].legend(loc='upper right', fontsize=7)
    save(fig, 'ch14_more3_stress', params=dict(N=N, Delta=1.0, spectrum='k^-5/3 random phase'))
