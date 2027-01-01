"""Ch27: Blasius boundary layer: temporal neutral curve (Re_c), spatial amplification rates and e^N envelope."""
from figstyle import *
from fig27_lib import *
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, minimize_scalar
# Blasius f''' + f f''/2 = 0, f(0)=f'(0)=0, f'(inf)=1
fpp0 = 0.33205733621519630
s = solve_ivp(lambda t, z: [z[1], z[2], -0.5*z[0]*z[2]], (0, 40), [0, 0, fpp0], dense_output=True, rtol=1e-12, atol=1e-13)
ds = s.sol(40)[0]-40*s.sol(40)[1]+0   # f(eta)-eta -> -delta* const
dstar = 40-s.sol(40)[0]; print('delta*', dstar)   # displacement thickness in eta units (1.7208)
N = 90; Ly = 25.0; D0, xx = cheb(N); y = Ly*(1+xx)/2*1.0   # y/delta*: x=-1 -> y=0 ; here node ordering x=1 -> y=Ly
y = Ly*(1-xx)/2; D = -2/Ly*D0; D2 = D@D; D4 = D2@D2   # wall at index N (y=0)
eta = y*dstar; z = s.sol(eta); U = z[1]; Up = z[2]*dstar; Upp = -0.5*z[0]*z[2]*dstar**2
# temporal OS: wall at last index; BC rows: at wall (index N) and far (index 0)
def temporal(Re, al):
    n = N+1; I = np.eye(n); L = D2-al**2*I
    A = np.diag(U)@L-np.diag(Upp)-(D4-2*al**2*D2+al**4*I)/(1j*al*Re); B = L.astype(complex)
    for r, row in [(0, I[0]), (1, D[0]), (n-2, D[-1]), (n-1, I[-1])]: A[r] = row; B[r] = 0
    w, V = sl.eig(A, B); ok = np.isfinite(w)&(abs(w) < 5); return w[ok]
gr = lambda Re, al: (temporal(Re, al).imag*al).max()
als = np.linspace(0.05, 0.45, 41); Res = np.linspace(300, 3000, 55)
Z = np.array([[gr(R, a) for a in als] for R in Res])
Rc = brentq(lambda R: max(gr(R, a) for a in np.linspace(0.22, 0.38, 17)), 400, 700, xtol=0.5); print('Re_delta*,c (grid in alpha) ~', Rc)
rr = minimize_scalar(lambda a: -gr(Rc+3, a), bounds=(0.2, 0.4), method='bounded'); print('alpha at crit', rr.x)
# spatial: polynomial eigenproblem in alpha for fixed omega
def spatial(Re, om):
    n = N+1; I = np.eye(n); Z0 = 0*I
    A0 = D4+1j*Re*om*D2; A1 = -1j*Re*(np.diag(U)@D2-np.diag(Upp)); A2 = -2*D2-1j*Re*om*I; A3 = 1j*Re*np.diag(U); A4 = I.copy().astype(complex)
    for r, row in [(0, I[0]), (1, D[0]), (n-2, D[-1]), (n-1, I[-1])]:
        A0[r] = row
        for M_ in (A1, A2, A3, A4): M_[r] = 0
    L0 = np.block([[Z0, I, Z0, Z0], [Z0, Z0, I, Z0], [Z0, Z0, Z0, I], [-A0, -A1, -A2, -A3]]).astype(complex)
    L1 = np.block([[I, Z0, Z0, Z0], [Z0, I, Z0, Z0], [Z0, Z0, I, Z0], [Z0, Z0, Z0, A4]]).astype(complex)
    w = sl.eig(L0, L1, right=False); w = w[np.isfinite(w)&(abs(w) < 3)]
    cand = w[(w.real > 0.02)&(w.real < 1.0)&(abs(w.imag) < 0.2)]
    return cand[np.argmin(cand.imag)] if len(cand) else None   # most unstable (most negative alpha_i)
Fs = np.array([20, 30, 40, 60, 90])*1e-6; Rgrid = np.linspace(350, 2600, 46); Nf = {}
fig, ax = plt.subplots(1, 3, figsize=(7.8, 2.8))
cs = ax[0].contour(als, Res, Z, levels=[0], colors='k'); ax[0].plot(rr.x, Rc, 'ro', ms=3); ax[0].set_xlabel(r'$\alpha\delta^*$'); ax[0].set_ylabel(r'$Re_{\delta^*}$'); ax[0].text(0.05, 0.9, r'$Re_{\delta^*,c}\approx%.0f$' % Rc, transform=ax[0].transAxes, color='r'); ax[0].set_ylim(300, 3000)
for F, ls, c in zip(Fs, ['-', '--', '-.', ':', (0, (5, 1, 1, 1, 1, 1))], ['k', 'r', 'b', 'c', 'm']):
    ai = []; 
    for R in Rgrid:
        a = spatial(R, F*R); ai.append(-a.imag/1.0 if a is not None else np.nan)
    ai = np.array(ai); ax[1].plot(Rgrid, ai*1e3, ls=ls, color=c, label=f'$F={F*1e6:.0f}\\times10^{{-6}}$')
    # N factor: N = int (-alpha_i) (2/1.7208^2) dRe (alpha_i in 1/delta*)
    pos = np.nan_to_num(ai, nan=0.0); pos = np.maximum(pos, 0); Nn = np.concatenate([[0], np.cumsum(0.5*(pos[1:]+pos[:-1])*np.diff(Rgrid))])*2/dstar**2; Nf[F] = Nn; ax[2].plot(Rgrid, Nn, ls=ls, color=c)
env = np.max([Nf[F] for F in Fs], axis=0); ax[2].plot(Rgrid, env, 'g-', lw=2.2, alpha=0.5, label='envelope'); ax[2].axhline(9, color='gray', lw=0.7)
for R_, e_ in zip(Rgrid, env):
    pass
Rt = np.interp(9, env, Rgrid); print('N=9 at Re_delta*', Rt, 'Re_x', (Rt/dstar)**2); print('N max', env.max(), 'F set', Fs)
ax[1].set_xlabel(r'$Re_{\delta^*}$'); ax[1].set_ylabel(r'$-\alpha_i\delta^*\times10^3$'); ax[1].legend(fontsize=6); ax[1].set_ylim(0, 12)
ax[2].set_xlabel(r'$Re_{\delta^*}$'); ax[2].set_ylabel(r'$N=\ln(A/A_0)$'); ax[2].legend(fontsize=7); ax[2].set_ylim(0, 14)
save(fig, 'ch27_en', params=dict(N=N, Ly=Ly, Rc=Rc, F=list(Fs)))
