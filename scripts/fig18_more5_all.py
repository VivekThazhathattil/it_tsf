import numpy as np, sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs
import matplotlib.pyplot as plt
from scipy.optimize import fsolve
rng = np.random.default_rng(3); t0 = time.time()
# ---- A: random linear network coding on the butterfly
qs = [2, 3, 5, 7, 11, 13, 31, 61, 127, 251]; T = 200000
def mc(q, full):
    r = lambda: rng.integers(0, q, T) if True else None
    one = lambda: np.ones(T, dtype=np.int64)
    s11, s12, s21, s22 = (r(), r(), r(), r()) if True else None
    if not full[0]: s11, s12, s21, s22 = one(), 0*one(), 0*one(), one()
    ga, gb, g1, g2, h1, h2 = [r() if full[1] else one() for _ in range(6)]
    al, be = r(), r()
    d1 = (g1*h1*be*gb*(s11*s22-s12*s21)) % q; d2 = (g2*h2*al*ga*(s11*s22-s12*s21)) % q
    return np.mean((d1 != 0) & (d2 != 0))
res = {k: [mc(q, k) for q in qs] for k in ((False, False), (True, False), (True, True))}
qa = np.array(qs, float); f1 = (1-1/qa)**2; f2 = (1-1/qa)**3*(1-1/qa**2); f3 = (1-1/qa)**9*(1-1/qa**2)
for k, f in zip(res, (f1, f2, f3)): print('A', k, 'max |MC - formula|', np.max(np.abs(np.array(res[k])-f)))
print('A formulas q=2', f1[0], f2[0], f3[0], ' q=251', f1[-1], f2[-1], f3[-1], ' q=16 (3 variants)', (1-1/16)**2, (1-1/16)**3*(1-1/256), (1-1/16)**9*(1-1/256))
fig, ax = plt.subplots()
for (k, v), f, c, ls, lab in zip(res.items(), (f1, f2, f3), 'krb', ['-', '--', '-.'], ['random only at the coding node', 'random at source and coding node', 'random on every edge']):
    ax.semilogx(qa, f, color=c, ls=ls, label=lab); ax.semilogx(qa, v, 'o', color=c, ms=3)
ax.set_xlabel('field size $q$'); ax.set_ylabel('probability that both sinks decode'); ax.legend(fontsize=8, loc='lower right'); ax.set_ylim(0, 1.05)
fs.save(fig, 'ch18_more5_rlnc', params=dict(trials=T))
# ---- B: pipe network, passive flow vs max flow
E = [('s', 'a', 3), ('s', 'b', 2), ('a', 'b', 1), ('a', 't', 2), ('b', 't', 3)]
nodes = {'s': 0, 'a': 1, 'b': 2, 't': 3}; cap = np.array([e[2] for e in E], float)
def netflow(law):
    def f(ph, dP=1.0):
        phi = np.array([dP, ph[0], ph[1], 0.])
        fl = np.array([law(c, phi[nodes[u]]-phi[nodes[v]]) for u, v, c in E])
        res = []
        for nd in (1, 2):
            res.append(sum(fl[i] for i, (u, v, c) in enumerate(E) if nodes[v] == nd) - sum(fl[i] for i, (u, v, c) in enumerate(E) if nodes[u] == nd))
        return res
    ph = fsolve(f, [0.6, 0.4]); phi = np.array([1., ph[0], ph[1], 0.])
    return np.array([law(c, phi[nodes[u]]-phi[nodes[v]]) for u, v, c in E])
lam = netflow(lambda c, d: c*d); turb = netflow(lambda c, d: c*np.sign(d)*np.sqrt(abs(d)))
lam_s = lam/np.max(lam/cap); turb_s = turb/np.max(turb/cap)
mf = np.array([3, 2, 1, 2, 3.])
print('B laminar unit', lam, 'total', lam[0]+lam[1], 'scaled', lam_s, 'total', lam_s[0]+lam_s[1])
print('B turbulent unit', turb, 'scaled', turb_s, 'total', turb_s[0]+turb_s[1], ' maxflow total 5, edge flows', mf)
fig, ax = plt.subplots(); k = np.arange(5); wd = 0.2
ax.bar(k-1.5*wd, cap, wd, color='w', edgecolor='k', label='capacity'); ax.bar(k-0.5*wd, mf, wd, color='w', edgecolor='g', hatch='xx', label='maximum flow (total 5)')
ax.bar(k+0.5*wd, lam_s, wd, color='w', edgecolor='r', hatch='//', label='laminar passive flow (total %.2f)' % (lam_s[0]+lam_s[1])); ax.bar(k+1.5*wd, turb_s, wd, color='w', edgecolor='b', hatch='\\\\', label='turbulent passive flow (total %.2f)' % (turb_s[0]+turb_s[1]))
ax.set_xticks(k); ax.set_xticklabels(['s-a', 's-b', 'a-b', 'a-t', 'b-t']); ax.set_xlabel('pipe'); ax.set_ylabel('flow (units of the capacity)'); ax.set_ylim(0, 4.8); ax.legend(fontsize=7.5, loc='upper center', ncol=2)
fs.save(fig, 'ch18_more5_pipes', params=dict(edges=str(E)))
# ---- C: power control
G = np.array([[1, .3, .2], [.2, 1, .3], [.1, .4, 1.]]); sig2 = 0.1
def F_u(gam):
    gam = np.asarray(gam, float); F = gam[:, None]*G/np.diag(G)[:, None]; np.fill_diagonal(F, 0); return F, gam*sig2/np.diag(G)
base = np.array([0.8, 1.0, 1.2]); rho_of = lambda g: max(abs(np.linalg.eigvals(F_u(g*base)[0])))
rho1 = rho_of(1.0); gmax = 1/rho1; print('C rho(F) per unit scale', rho1, 'scale_max', gmax, 'targets at max', gmax*base)
gs = np.linspace(0.1, 1.6*gmax, 200); res_c = {}
for g in (0.8*gmax, 1.2*gmax):
    F, u = F_u(g*base); P = np.zeros(3); hist = [P.copy()]
    for _ in range(30): P = F@P+u; hist.append(P.copy())
    res_c[g] = np.array(hist)
    if g < gmax: print('C feasible scale', g, 'gamma', g*base, 'P*', np.linalg.solve(np.eye(3)-F, u), 'iter30', P)
    else: print('C infeasible scale', g, 'P after 30', P)
fig, axs = plt.subplots(1, 2, figsize=(7.4, 3.2))
axs[0].plot(gs, [rho_of(g) for g in gs], 'k-'); axs[0].axhline(1, color='r', ls='--'); axs[0].set_xlabel(r'scale $s$ of the SINR targets $\gamma=s(0.8,1,1.2)$'); axs[0].set_ylabel(r'spectral radius $\rho(F)$')
axs[0].plot(gmax, 1, 'ro')
for (g, h), ls in zip(res_c.items(), ['-', '--']):
    for i, c in zip(range(3), 'rbk'): axs[1].semilogy(np.arange(1, 31), h[1:, i], color=c, ls=ls)
axs[1].plot([], [], 'k-', label=r'feasible, $s=%.2f$' % (0.8*gmax)); axs[1].plot([], [], 'k--', label=r'infeasible, $s=%.2f$' % (1.2*gmax))
axs[1].set_xlabel('iteration $t$'); axs[1].set_ylabel(r'transmit power $P_i(t)$'); axs[1].legend(fontsize=8, loc='lower right')
plt.tight_layout(); fs.save(fig, 'ch18_more5_power', params=dict(G=G.tolist(), sig2=sig2))
# ---- D: DoF vs capacity
snr_db = np.linspace(0, 50, 101); s = 10**(snr_db/10)
def mimo(sn, n=2, T=4000):
    H = (rng.standard_normal((T, n, n))+1j*rng.standard_normal((T, n, n)))/np.sqrt(2)
    return np.mean(np.log2(np.abs(np.linalg.det(np.eye(n)+sn/n*H@np.conj(np.transpose(H, (0, 2, 1)))))))
Cs = {'point-to-point': np.log2(1+s), '2-user MAC sum': np.log2(1+2*s), '2x2 MIMO (ergodic)': np.array([mimo(x) for x in s]), 'IC, INR=$\\sqrt{\\mathrm{SNR}}$, treat as noise': 2*np.log2(1+s/(1+np.sqrt(s)))}
fig, ax = plt.subplots()
for (k, v), c, ls in zip(Cs.items(), 'krbm', ['-', '--', '-.', ':']): ax.plot(snr_db, v, color=c, ls=ls, label=k)
ax.set_xlabel('SNR (dB)'); ax.set_ylabel('sum rate (bit per use)'); ax.legend(fontsize=8, loc='upper left')
fs.save(fig, 'ch18_more5_dof', params=dict(mimo_trials=4000))
i1, i2 = list(snr_db).index(30), list(snr_db).index(40)
for k, v in Cs.items():
    d = (v[i2]-v[i1])/(np.log2(s[i2])-np.log2(s[i1])); L = 40-3.0103*v[i2]/d
    print('D', k, 'C(20,30,40)', [round(float(v[list(snr_db).index(x)]), 2) for x in (20, 30, 40)], 'dof est', round(float(d), 3), 'offset dB at 40', round(float(L), 2), 'rate at 40', round(float(v[i2]), 2), 'dof*log2snr', round(float(d*np.log2(s[i2])), 2))
print('time', time.time()-t0)
