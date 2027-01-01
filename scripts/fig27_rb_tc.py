"""Ch27: Rayleigh-Benard marginal curves (rigid/free) and Taylor-Couette critical Reynolds number vs rotation ratio."""
from figstyle import *
from fig27_lib import *
from scipy.optimize import minimize_scalar
N = 36; D0, x = cheb(N); n = N+1; I = np.eye(n)
def rb(a, bcs):
    D = 2*D0; L = D@D-a**2*I; L2 = L@L   # depth 1: z=x/2, D_z=2D_x
    A = np.block([[L2, 0*I], [I, L]]).astype(complex); B = np.block([[0*I, a**2*I], [0*I, 0*I]]).astype(complex)
    def rep(r, row, col0): A[r, :] = 0; A[r, col0*n:(col0+1)*n] = row; B[r] = 0
    sb = {'rigid': D[0], 'free': (D@D)[0]}; se = {'rigid': D[-1], 'free': (D@D)[-1]}
    rep(0, I[0], 0); rep(1, sb[bcs[0]], 0); rep(n-2, se[bcs[1]], 0); rep(n-1, I[-1], 0)
    # note: row 1 and n-2 hold derivative conditions on the bottom(z=-1/2 is x=-1 -> index n-1) - symmetric so labelling is immaterial
    rep(n, I[0], 1); rep(2*n-1, I[-1], 1)
    w, V = sl.eig(A, B); ok = np.isfinite(w)&(abs(w.imag) < 1e-6*abs(w.real)+1e-9)&(w.real > 0); return w.real[ok].min()
a = np.linspace(0.8, 9.0, 60); fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0))
Ras = {}
for bc, ls, c in [(('rigid', 'rigid'), '-', 'k'), (('rigid', 'free'), '--', 'r'), (('free', 'free'), '-.', 'b')]:
    f = lambda q: rb(q, bc); r = minimize_scalar(f, bounds=(1.5, 4.0), method='bounded'); Ras[bc] = (r.x, r.fun); print(bc, r.x, r.fun)
    aa = np.linspace(1.0, 8.0, 50); ax[0].semilogy(aa, [f(q) for q in aa], ls, color=c, label=f'{bc[0]}/{bc[1]}: $Ra_c={r.fun:.0f}$'); ax[0].plot(r.x, r.fun, 'o', color=c, ms=3)
ax[0].set_ylim(500, 1e4); ax[0].set_xlabel(r'$a=kd$'); ax[0].set_ylabel(r'$Ra$'); ax[0].legend(fontsize=7); ax[0].text(5.5, 1000, 'stable below, unstable above\neach curve', fontsize=6.5)
# Taylor-Couette
def tc(a, eta, mu):
    R1 = eta/(1-eta); R2 = 1/(1-eta);     r = R1+(R2-R1)*(x+1)/2   # x=-1 -> R1, x=+1 -> R2
    D = D0*2/(R2-R1); Lr = D@D+np.diag(1/r)@D-np.diag(1/r**2)-a**2*I
    A_ = (mu-eta**2)/(1-eta**2); B_ = R1**2*(1-mu)/(1-eta**2); Om = A_+B_/r**2
    Z = 0*I; Am = np.block([[Lr@Lr, Z], [Z, Lr]]).astype(complex); Bm = np.block([[Z, 2*a**2*np.diag(Om)], [2*A_*I, Z]]).astype(complex)
    def rep(rr, row, col0): Am[rr, :] = 0; Am[rr, col0*n:(col0+1)*n] = row; Bm[rr] = 0
    rep(0, I[-1], 0); rep(1, D[-1], 0); rep(n-2, D[0], 0); rep(n-1, I[0], 0); rep(n, I[-1], 1); rep(2*n-1, I[0], 1)
    w, V = sl.eig(Am, Bm); ok = np.isfinite(w)&(abs(w.imag) < 1e-6*abs(w.real)+1e-9)&(w.real > 0)
    return (w.real[ok].min()*R1) if ok.any() else np.inf
def tcrit(eta, mu):
    aa = np.linspace(2.0, 9.0, 29); v = [tc(q, eta, mu) for q in aa]; i = int(np.argmin(v)); lo, hi = aa[max(i-1, 0)], aa[min(i+1, len(aa)-1)]
    r = minimize_scalar(lambda q: tc(q, eta, mu), bounds=(lo, hi), method='bounded', options=dict(xatol=1e-4)); return r.fun, r.x
print('eta=0.5 mu=0:', tcrit(0.5, 0.0)); r0, a0 = tcrit(0.99, 0.0); print('eta=0.99 mu=0: Re_i, Re_i*sqrt(d/R1)', r0, r0*np.sqrt(0.01/0.99/1*1), a0)
eta = 0.5; mus = np.array([-1.0, -0.8, -0.6, -0.3, 0.0, 0.1, 0.2, 0.24])
res = [tcrit(eta, m) for m in mus]; print(res)
Rei = np.array([r[0] for r in res]); Reo = mus*Rei/eta
ax[1].plot(Reo, Rei, 'ko-', ms=3, label='numerics (axisymmetric)')
# Rayleigh line: Om2 R2^2 = Om1 R1^2 -> mu=eta^2 -> Re_o = mu Re_i/eta = eta Re_i
ri = np.linspace(0, 500, 3); ax[1].plot(eta*ri, ri, 'r--', label='Rayleigh line $\\mu=\\eta^2$')
ax[1].set_xlabel(r'$Re_o=\Omega_2R_2d/\nu$'); ax[1].set_ylabel(r'$Re_i=\Omega_1R_1d/\nu$'); ax[1].set_xlim(-200, 100); ax[1].set_ylim(0, 300); ax[1].legend(fontsize=7)
ax[1].text(-190, 270, 'Taylor vortices above the curve', fontsize=7)
save(fig, 'ch27_rb_tc', params=dict(N=N, eta=eta))
