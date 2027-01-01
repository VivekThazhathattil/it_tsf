"""ch31 more: (6) Taylor-Goldstein stability of a stratified tanh shear layer U=tanh z, N^2=J sech^2 z (Ri(z)=J cosh^2 z)."""
from figstyle import *
import scipy.linalg as sl
Lz, n = 14.0, 401; z = np.linspace(-Lz, Lz, n); dz = z[1]-z[0]
D2 = (np.diag(np.ones(n-1), 1)-2*np.eye(n)+np.diag(np.ones(n-1), -1))/dz**2
def sigma(alpha, J):
    U = np.tanh(z); Upp = -2*np.tanh(z)/np.cosh(z)**2; N2 = J/np.cosh(z)**2
    L = D2-alpha**2*np.eye(n); L[0, :] = 0; L[-1, :] = 0; L[0, 0] = 1; L[-1, -1] = 1   # phi=0 at ends
    Li = np.linalg.inv(L); Z = np.zeros((n, n)); I = np.eye(n)
    A = np.block([[Z, I], [-Li@(np.diag(U**2)@L+np.diag(N2-U*Upp)), -Li@(-2*np.diag(U)@L+np.diag(Upp))]])
    ev = np.linalg.eigvals(A); ev = ev[abs(ev.real) < 1e-3]; return alpha*max(ev.imag.max() if ev.size else 0.0, 0)   # symmetric profile: unstable modes have c_r=0; discards spurious continuum modes
print('check J=0 alpha=0.4446:', sigma(0.4446, 0.0), '(literature value about 0.19)')
al = np.linspace(0.02, 1.0, 40)
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0))
zz = np.linspace(-3, 3, 200)
for J, c, ls in [(0.05, 'k', '-'), (0.15, 'r', '--'), (0.25, 'b', '-.'), (0.4, 'm', ':')]: ax[0].semilogy(zz, J*np.cosh(zz)**2, c+ls, label=r'$J=%.2f$' % J)
ax[0].axhline(0.25, color='gray', lw=0.8); ax[0].text(-2.9, 0.28, r'$\mathrm{Ri}=1/4$', fontsize=8); ax[0].set_ylim(0.02, 20); ax[0].set_xlabel(r'$z/h$'); ax[0].set_ylabel(r'$\mathrm{Ri}(z)=J\cosh^2(z/h)$'); ax[0].legend(fontsize=8, loc='upper center')
for J, c, ls in [(0.0, 'k', '-'), (0.05, 'r', '--'), (0.1, 'b', '-.'), (0.15, 'c', ':'), (0.2, 'm', (0, (5, 1, 1, 1, 1, 1)))]:
    s = np.array([sigma(a, J) for a in al]); s[s < 3e-3] = 0; ax[1].plot(al, s, color=c, ls=ls, label=r'$J=%.2f$' % J)
    ia = np.argmax(s); nz = np.nonzero(s > 3e-3)[0]; print('J', J, 'max growth', s.max(), 'at alpha', al[ia], 'last unstable alpha', al[nz[-1]] if nz.size else None, 'sqrt(1-4J)', np.sqrt(max(1-4*J, 0)))
s = np.array([sigma(a, 0.3) for a in al]); print('J=0.3 max', s.max())
ax[1].set_xlabel(r'wavenumber $\alpha h$'); ax[1].set_ylabel(r'growth rate $\sigma h/U_0$'); ax[1].legend(fontsize=8)
fig.tight_layout(); save(fig, 'ch31_more_miles', params=dict(n=n, Lz=Lz, J=[0, 0.05, 0.1, 0.15, 0.2]))
