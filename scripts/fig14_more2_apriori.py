"""A priori test of SGS models on the Taylor-Green DNS field at t=9 (Re=1600), and SGS-energy equilibrium check (ch14 more2)."""
from figstyle import *
import scipy.fft as sf, sys
N = 64; nu = 0.006
Uall = np.load('cache/hit_N64.npz')['u'].astype(float)
k1 = np.fft.fftfreq(N, 1/N); kz1 = np.fft.rfftfreq(N, 1/N); K = np.array(np.meshgrid(k1, k1, kz1, indexing='ij')); k2 = (K**2).sum(0)
M = 3*N//2
def pad(Uh):
    P = np.zeros((M, M, M//2+1), complex); h = N//2
    idx = np.r_[0:h, M-h:M]; src = np.r_[0:h, N-h:N]
    P[np.ix_(idx, idx, np.arange(h))] = Uh[np.ix_(src, src, np.arange(h))]; return P
def prod_hat(a, b):    # dealiased product, returns N-grid spectral
    pa = sf.irfftn(pad(a), s=(M, M, M))*(M/N)**3; pb = sf.irfftn(pad(b), s=(M, M, M))*(M/N)**3
    P = sf.rfftn(pa*pb)/(M/N)**3; h = N//2; out = np.zeros_like(a)
    idx = np.r_[0:h, M-h:M]; dst = np.r_[0:h, N-h:N]
    out[np.ix_(dst, dst, np.arange(h))] = P[np.ix_(idx, idx, np.arange(h))]; return out
def run(Delta, u):
    U = np.array([sf.rfftn(c) for c in u])
    G = np.exp(-Delta**2*k2/24); inv = lambda a: sf.irfftn(a, s=(N, N, N))
    Ub = U*G; ub = np.array([inv(c) for c in Ub])
    g = np.array([[inv(1j*K[j]*Ub[i]) for j in range(3)] for i in range(3)])     # g[i][j] = d_j ub_i
    S = 0.5*(g+g.transpose(1, 0, 2, 3, 4)); Smag = np.sqrt(2*np.einsum('ij...,ij...->...', S, S))
    tau = np.zeros((3, 3, N, N, N)); 
    for i in range(3):
        for j in range(i, 3):
            tau[i, j] = inv(prod_hat(U[i], U[j])*G)-ub[i]*ub[j]; tau[j, i] = tau[i, j]
    tr = np.trace(tau); ksgs = 0.5*tr; taud = tau-np.eye(3)[:, :, None, None, None]*tr/3
    Cs = 0.17; sm = -2*(Cs*Delta)**2*Smag*S
    gm = (Delta**2/12)*np.einsum('ik...,jk...->ij...', g, g); gm = gm-np.eye(3)[:, :, None, None, None]*np.trace(gm)/3
    P = lambda t: -np.einsum('ij...,ij...->...', t, S)
    corr = lambda a, b: np.sum(a*b)/np.sqrt(np.sum(a*a)*np.sum(b*b))
    r = dict(Delta=Delta, h=2*np.pi/N)
    r['corr_smag'] = corr(taud, sm); r['corr_grad'] = corr(taud, gm); r['corr_smag12'] = corr(taud[0, 1], sm[0, 1]); r['corr_grad12'] = corr(taud[0, 1], gm[0, 1])
    r['Pi_true'] = P(taud).mean(); r['Pi_smag'] = P(sm).mean(); r['Pi_grad'] = P(gm).mean(); r['back_true'] = (P(taud) < 0).mean(); r['back_grad'] = (P(gm) < 0).mean(); r['back_smag'] = (P(sm) < 0).mean()
    r['Cs_opt'] = np.sqrt(r['Pi_true']/(Delta**2*np.mean(Smag**3))); r['corr_Pi_smag'] = corr(P(taud)-P(taud).mean(), P(sm)-P(sm).mean()); r['corr_Pi_grad'] = corr(P(taud)-P(taud).mean(), P(gm)-P(gm).mean())
    ck, ce = 0.094, 1.048; kmod = (ck/ce)*Delta**2*Smag**2; r['k_ratio_mean'] = ksgs.mean()/kmod.mean(); r['corr_k'] = corr(ksgs-ksgs.mean(), kmod-kmod.mean()); r['ksgs_mean'] = ksgs.mean()
    r['eps_total'] = None
    return r, (taud, sm, gm, P(taud), P(sm), P(gm), ksgs, kmod)
res = {}; fields = {}; ns = len(Uall)
for Delta in (0.4, 0.6):
    rs = []
    for i in range(0, ns, 2):
        r, f = run(Delta, Uall[i]); rs.append(r)
    res[Delta] = {k: float(np.mean([q[k] for q in rs])) for k in rs[0] if rs[0][k] is not None}; res[Delta].update({k+'_sd': float(np.std([q[k] for q in rs])) for k in ('corr_smag', 'corr_grad', 'Pi_true', 'Cs_opt')}); fields[Delta] = f
    print({k: round(v, 4) for k, v in res[Delta].items()}, 'nsnap', len(rs))
Delta = 0.6; taud, sm, gm, Pt, Ps, Pg, ksgs, kmod = fields[Delta]
rng = np.random.default_rng(3); idx = rng.integers(0, N**3, 4000)
fig, ax = plt.subplots(1, 3, figsize=(10.8, 3.1))
ax[0].plot(taud[0, 1].ravel()[idx], gm[0, 1].ravel()[idx], 'b.', ms=2, label='gradient model'); ax[0].plot(taud[0, 1].ravel()[idx], sm[0, 1].ravel()[idx], 'r.', ms=2, label='Smagorinsky')
lim = np.abs(taud[0, 1]).max()*0.6; ax[0].plot([-lim, lim], [-lim, lim], 'k-', lw=0.6); ax[0].set_xlim(-lim, lim); ax[0].set_ylim(-lim, lim)
ax[0].set_xlabel(r'exact $\tau^d_{12}$'); ax[0].set_ylabel(r'model $\tau^d_{12}$'); ax[0].legend(fontsize=8, loc='upper left', markerscale=4)
bins = np.linspace(-3, 6, 80); nm = Pt.mean()
for P_, c, ls, lab in [(Pt, 'k', '-', 'exact'), (Pg, 'b', '-.', 'gradient'), (Ps, 'r', '--', 'Smagorinsky')]:
    h_, e_ = np.histogram(P_.ravel()/nm, bins=bins, density=True); ax[1].semilogy(0.5*(e_[1:]+e_[:-1]), h_+1e-6, c, ls=ls, label=lab)
ax[1].set_xlabel(r'$\Pi/\langle\Pi\rangle$'); ax[1].set_ylabel('PDF'); ax[1].legend(fontsize=8); ax[1].set_ylim(1e-4, 10)
ax[2].plot(kmod.ravel()[idx], ksgs.ravel()[idx], 'g.', ms=2); mx = np.percentile(kmod, 99.5); ax[2].plot([0, mx], [0, mx*res[Delta]['k_ratio_mean']], 'k-', lw=0.8); ax[2].set_xlim(0, mx); ax[2].set_ylim(0, mx*2)
ax[2].set_xlabel(r'$(C_k/C_\epsilon)\Delta^2|\overline{S}|^2$'); ax[2].set_ylabel(r'exact $k_{\rm sgs}=\frac{1}{2}\tau_{kk}$')
fig.tight_layout(); save(fig, 'ch14_more2_apriori', source_data=['scripts/cache/hit_N64.npz'], params=dict(N=N, Delta=Delta, nu=nu))
