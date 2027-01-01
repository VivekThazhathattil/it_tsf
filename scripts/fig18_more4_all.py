"""Round 4 figures for ch18: combination-network coding gain, genie bound, W-shaped sum rate, scheme map."""
import sys, os, itertools; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs
from figstyle import plt
from scipy.optimize import linprog
# 1 routing rate of combination network B(m,k) by LP, vs formula
def routing_lp(m, k):
    trees = list(itertools.combinations(range(m), m-k+1)); sinks = list(itertools.combinations(range(m), k))
    var = {}; 
    for ti, T in enumerate(trees): var[('x', ti)] = len(var)
    for ti, T in enumerate(trees):
        for si, S in enumerate(sinks):
            for i in set(T) & set(S): var[('y', ti, si, i)] = len(var)
    nv = len(var); c = np.zeros(nv)
    for ti in range(len(trees)): c[var[('x', ti)]] = -1
    Aub, bub, Aeq, beq = [], [], [], []
    for i in range(m):
        r = np.zeros(nv)
        for ti, T in enumerate(trees):
            if i in T: r[var[('x', ti)]] = 1
        Aub.append(r); bub.append(1)
    for si, S in enumerate(sinks):
        for i in S:
            r = np.zeros(nv)
            for ti, T in enumerate(trees):
                if i in T: r[var[('y', ti, si, i)]] = 1
            Aub.append(r); bub.append(1)
    for ti, T in enumerate(trees):
        for si, S in enumerate(sinks):
            r = np.zeros(nv); r[var[('x', ti)]] = -1
            for i in set(T) & set(S): r[var[('y', ti, si, i)]] = 1
            Aeq.append(r); beq.append(0)
    res = linprog(c, A_ub=np.array(Aub), b_ub=bub, A_eq=np.array(Aeq), b_eq=beq, bounds=(0, None), method='highs')
    return -res.fun
for m, k in ((3, 2), (4, 2), (5, 3), (6, 3), (6, 2)):
    print('B(%d,%d)' % (m, k), 'LP routing', routing_lp(m, k), 'formula m/(m-k+1)', m/(m-k+1), 'coding', k, 'ratio', k*(m-k+1)/m)
fig, ax = plt.subplots()
ms = np.arange(2, 21)
for kk, col, ls, lab in ((lambda m: m//2, 'k', '-', '$k=\\lfloor m/2\\rfloor$'), (lambda m: 2*m//3, 'r', '--', '$k=\\lfloor 2m/3\\rfloor$')):
    kv = np.array([max(1, kk(m)) for m in ms]); ax.plot(ms, kv*(ms-kv+1)/ms, col+ls, marker='o', ms=3, label='coding / routing, '+lab)
ax.axhline(1, color='b', ls=':'); ax.set_xlabel('number of middle nodes $m$'); ax.set_ylabel('coding rate / routing rate')
ax.legend(loc='upper left', fontsize=8); ax.set_xlim(2, 20); fig.tight_layout(); fs.save(fig, 'ch18_more4_gain')
# 2 genie bound
C = lambda x: 0.5*np.log2(1+x)
S = 100.; I = np.logspace(-1, 2, 300)
genie = 2*C(I+S/(1+I)); tin = 2*C(S/(1+I)); tdma = C(S)+0*I
for i in (1, 10, 100): print('I', i, 'genie', 2*C(i+S/(1+i)), 'TIN', 2*C(S/(1+i)), 'TDMA', C(S), 'gap TIN', np.log2(1+i*(1+i)/(1+i+S)))
fig, ax = plt.subplots()
ax.semilogx(I, genie, 'k-', label='genie upper bound $2\\mathcal{C}(I+S/(1+I))$'); ax.semilogx(I, tin, 'r--', label='treat interference as noise')
ax.semilogx(I, tdma, 'b-.', label='time division'); ax.semilogx(I, np.minimum(np.minimum(2*C(S), 2*C(I)), C(S+I)), 'c:', label='decode both messages')
ax.set_ylim(0, 7.5); ax.set_xlabel('interference-to-noise ratio $I$'); ax.set_ylabel('sum rate (bit/use)'); ax.legend(loc='upper center', fontsize=8, ncol=1, bbox_to_anchor=(0.5, -0.18))
fig.tight_layout(); fs.save(fig, 'ch18_more4_genie', params=dict(S=S))
# 3 W-shape S=10
S = 10.; I = np.logspace(-1, 3, 600)
tin = 2*C(S/(1+I)); tdma = C(S)+0*I; dec = np.minimum(np.minimum(2*C(S), 2*C(I)), C(S+I)); best = np.maximum(np.maximum(tin, tdma), dec)
imin = np.argmin(best); print('S=10 min of best', I[imin], best[imin], 'TIN=TDMA at', I[np.argmin(abs(tin-tdma))], 'strong threshold S(S+1)', S*(S+1), 'indep sum', 2*C(S), 'at I=S', best[np.argmin(abs(I-S))])
fig, ax = plt.subplots()
ax.semilogx(I, tin, 'r--', label='treat as noise'); ax.semilogx(I, tdma, 'b-.', label='time division'); ax.semilogx(I, dec, 'c:', label='decode both')
ax.semilogx(I, best, 'k-', lw=2, label='best of the three')
ax.axvline(S, color='g', ls=(0, (5, 1, 1, 1, 1, 1))); ax.axhline(2*C(S), color='m', ls=(0, (1, 1)), label='no interference, $2\\mathcal{C}(S)$')
ax.set_ylim(0, 4); ax.set_xlabel('interference-to-noise ratio $I$'); ax.set_ylabel('sum rate (bit/use)'); ax.legend(loc='upper center', fontsize=8, bbox_to_anchor=(0.5, -0.18))
fig.tight_layout(); fs.save(fig, 'ch18_more4_wshape', params=dict(S=S))
# 4 scheme map
sd = np.linspace(0, 40, 401); idb = np.linspace(-10, 50, 601); SS, II = np.meshgrid(10**(sd/10), 10**(idb/10), indexing='ij')
tin = 2*C(SS/(1+II)); tdma = C(SS); dec = np.minimum(2*C(SS), C(SS+II))
sel = np.argmax(np.stack([tin, tdma, dec]), axis=0)
for s_db, i_db in ((20, 5), (20, 15), (20, 30), (10, 10)):
    s_, i_ = 10**(s_db/10), 10**(i_db/10); print('S dB', s_db, 'I dB', i_db, 'TIN', 2*C(s_/(1+i_)), 'TDMA', C(s_), 'dec', min(2*C(s_), 2*C(i_), C(s_+i_)))
print('grid points where time division is strictly best:', int((sel == 1).sum()), 'of', sel.size)
bd = [idb[np.argmax(sel[j] == 2)] for j in range(len(sd))]
print('TIN=decode-both boundary I_dB at S_dB 0,10,20,30,40:', [round(bd[j], 2) for j in (0, 100, 200, 300, 400)])
fig, ax = plt.subplots()
ax.contourf(sd, idb, (sel == 2).T.astype(int), levels=[-0.5, 0.5, 1.5], colors=['1.0', '0.8'])
ax.plot(sd, bd, 'k-'); ax.plot([0, 40], [0, 40], 'r--'); ax.plot(sd, sd/2, 'b-.'); ax.plot(sd, 10*np.log10(10**(sd/10)*(10**(sd/10)+1)), 'c:')
ax.text(2, -7, 'treat interference as noise', fontsize=9); ax.text(2, 38, 'decode both messages', fontsize=9)
ax.text(25.5, 31.5, '$I=S$', fontsize=9, color='r'); ax.text(32, 14, '$I=\\sqrt{S}$', fontsize=9, color='b'); ax.text(14.2, 46, '$I=S(S+1)$', fontsize=9, color='c')
ax.set_xlim(0, 40); ax.set_ylim(-10, 50); ax.set_xlabel('direct SNR $S$ (dB)'); ax.set_ylabel('interference-to-noise ratio $I$ (dB)')
fig.tight_layout(); fs.save(fig, 'ch18_more4_map')
