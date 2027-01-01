from figstyle import *
# ---- plane mixing layer: tanh profile, vorticity, thicknesses
y = np.linspace(-1.5, 1.5, 600)  # y/delta_omega
U = 0.5*np.tanh(2*y); Om = 1/np.cosh(2*y)**2
fig, (a1, a2) = plt.subplots(1, 2, figsize=(6.8, 3.2))
a1.plot(U+0.5, y, 'r-'); a1.set_xlabel(r'$(U-U_1)/\Delta U$'); a1.set_ylabel(r'$y/\delta_\omega$'); a1.set_xlim(0, 1); a1.set_ylim(-1.5, 1.5)
d = np.arctanh(0.8)/2*1; yy = np.arctanh(0.8)/2
for s in (-1, 1): a1.plot([0, 1], [s*yy]*2, 'k:', lw=0.8)
a1.annotate('', xy=(0.93, -yy), xytext=(0.93, yy), arrowprops=dict(arrowstyle='<->')); a1.text(0.89, 0.0, r'$\delta_{0.1\text{-}0.9}$', ha='right', fontsize=9)
a1.plot([0.5, 1.0], [-0.0, 0.0], alpha=0)
a2.plot(Om, y, 'r-'); a2.set_xlabel(r'$\Omega/\Omega_{max}=\mathrm{d}U/\mathrm{d}y\,/(\Delta U/\delta_\omega)$'); a2.set_xlim(0, 1); a2.set_ylim(-1.5, 1.5)
h = np.arccosh(np.sqrt(2))/2; a2.plot([0, 0.5, 0.5], [h, h, -h], 'k:', lw=0.8); a2.plot([0, 0.5], [-h, -h], 'k:', lw=0.8)
a2.text(0.52, -1.25, r'half maximum at $|y|=0.44\,\delta_\omega$', fontsize=8)
print('delta_10-90/delta_omega =', 2*yy, ' half-max |y|/delta_omega =', h)
fig.tight_layout(); save(fig, 'ch10_mixlayer', params=dict(profile='U=U_m+(dU/2)tanh(2y/delta_omega)'))
# ---- plane wake: raw vs collapsed profiles
A = 1.63; B = 1/(A*np.sqrt(np.pi/np.log(2))); f = lambda e: np.exp(-np.log(2)*e**2)
fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.0, 3.2)); yy = np.linspace(-200, 200, 40001)
for xt, ls, c in [(100, '-', 'k'), (400, '--', 'r'), (1600, '-.', 'b'), (6400, ':', 'm')]:
    Us = A*xt**-0.5; dl = B*xt**0.5
    a1.plot(1-Us*f(yy/dl), yy, ls=ls, color=c, label=r'$x/\theta=%d$' % xt)
    a2.plot(f(yy/dl/1)*1, yy/dl, ls=ls, color=c)
    print(xt, 'Us/U0=%.3f delta/theta=%.2f  momentum defect/theta=%.3f' % (Us, dl, np.trapezoid(Us*f(yy/dl)*(1-Us*f(yy/dl)), yy)))
a1.set_xlabel(r'$U/U_0$'); a1.set_ylabel(r'$y/\theta$'); a1.legend(fontsize=8, loc='lower right'); a1.set_xlim(0.8, 1.0)
a2.set_xlabel(r'$(U_0-U)/U_s(x)$'); a2.set_ylabel(r'$\eta=y/\delta(x)$'); a2.set_xlim(0, 1); a2.set_ylim(-3, 3)
a1.set_ylim(-30, 30)
fig.tight_layout(); save(fig, 'ch10_wake', params=dict(A=A, B=B, note='model Gaussian wake, A typical experimental value, B fixed by momentum integral'))
# ---- exponents
x = np.logspace(0, 2, 50)
fl = {'plane wake': (-1/2, 1/2, 'k', '-'), 'round wake': (-2/3, 1/3, 'r', '--'), 'mixing layer': (0, 1, 'b', '-.'), 'plane jet': (-1/2, 1, 'c', ':'), 'round jet': (-1, 1, 'm', (0, (5, 1, 1, 1, 1, 1)))}
fig, (a1, a2, a3) = plt.subplots(1, 3, figsize=(7.4, 2.9))
for k, (n, m, c, ls) in fl.items():
    a1.loglog(x, x**n, ls=ls, color=c, label=k); a2.loglog(x, x**m, ls=ls, color=c); a3.loglog(x, x**(n+m), ls=ls, color=c)
for a, t in zip((a1, a2, a3), (r'$U_s/U_s(x_1)$', r'$\delta/\delta(x_1)$', r'$\Re_\delta/\Re_\delta(x_1)$')): a.set_xlabel(r'$x/x_1$'); a.set_ylabel(t)
a1.legend(fontsize=6.5, loc='lower left'); fig.tight_layout(); save(fig, 'ch10_exponents', params=fl)
