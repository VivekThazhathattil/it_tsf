"""ch14 more4: eddy-viscosity vs tensor-basis (gradient) model in simple shear, plane strain, axisymmetric straining."""
from figstyle import *
Cs, D = 0.17, 0.01
def dev(A): return A-np.trace(A)/3*np.eye(3)
def models(g):
    S = (g+g.T)/2; W = (g-g.T)/2; nS = np.sqrt(2*np.sum(S*S)); nuT = (Cs*D)**2*nS
    sm = -2*nuT*S; gr = D**2/12*(g@g.T); gr_d = dev(gr); basis = D**2/12*(dev(S@S)-dev(W@W)-(S@W-W@S))
    assert np.allclose(gr_d, basis)
    return S, sm, gr_d, -np.sum(sm*S), -np.sum(gr_d*S)
flows = {'simple shear': np.array([[0, 1., 0], [0, 0, 0], [0, 0, 0]]), 'plane strain': np.diag([1., -1, 0]), 'axisym. extension': np.diag([2., -1, -1]), 'axisym. contraction': -np.diag([2., -1, -1])}
res = {}
for n, g in flows.items():
    S, sm, gr, Ps, Pg = models(g); res[n] = (sm, gr, Ps, Pg)
    print(n, '| Smag dev diag', np.round(np.diag(sm)/D**2, 5), 'tau12', round(sm[0, 1]/D**2, 5), '| grad dev diag', np.round(np.diag(gr)/D**2, 5), 'tau12', round(gr[0, 1]/D**2, 5), '| Pi_S/D^2 %.5f  Pi_G/D^2 %.5f' % (Ps/D**2, Pg/D**2))
fig, ax = plt.subplots(1, 2, figsize=(9.5, 3.4)); lab = [r'$\tau^d_{11}$', r'$\tau^d_{22}$', r'$\tau^d_{33}$', r'$\tau_{12}$']; w = 0.38; xx = np.arange(4)
sm, gr, *_ = res['simple shear']; vs = [sm[0, 0], sm[1, 1], sm[2, 2], sm[0, 1]]; vg = [gr[0, 0], gr[1, 1], gr[2, 2], gr[0, 1]]
ax[0].bar(xx-w/2, np.array(vs)/D**2, w, color='w', edgecolor='k', hatch='//', label='Smagorinsky'); ax[0].bar(xx+w/2, np.array(vg)/D**2, w, color='w', edgecolor='r', hatch='..', label='gradient model')
ax[0].set_xticks(xx); ax[0].set_xticklabels(lab); ax[0].set_ylabel(r'stress / $(\Delta\gamma)^2$'); ax[0].axhline(0, color='k', lw=0.6); ax[0].legend(loc='upper right')
names = list(flows); xx = np.arange(4)
ax[1].bar(xx-w/2, [res[n][2]/D**2 for n in names], w, color='w', edgecolor='k', hatch='//', label='Smagorinsky'); ax[1].bar(xx+w/2, [res[n][3]/D**2 for n in names], w, color='w', edgecolor='r', hatch='..', label='gradient model')
ax[1].set_xticks(xx); ax[1].set_xticklabels(['shear', 'plane\nstrain', 'axisym.\nextension', 'axisym.\ncontraction'], fontsize=8); ax[1].set_ylabel(r'$\Pi=-\tau_{ij}\overline{S}_{ij}$ / $(\Delta^2s^3)$'); ax[1].axhline(0, color='k', lw=0.6); ax[1].legend(loc='upper left')
fig.tight_layout(); save(fig, 'ch14_more4_tensor', params=dict(Cs=Cs))
