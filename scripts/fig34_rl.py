"""ch34 section 5: MDP (swimmer in a cross-current), value iteration, Q-learning, policy gradient."""
import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
LS = fs.LS; R_, C_ = 5, 6; gamma = 0.95; slip = 0.2
goal = (0, 5); haz = {(2, 2), (2, 3)}; start = (4, 0); acts = [(-1, 0), (1, 0), (0, -1), (0, 1)]; aname = ['up', 'down', 'left', 'right']
S = [(i, j) for i in range(R_) for j in range(C_)]; sid = {s: k for k, s in enumerate(S)}; nS = len(S)
clip = lambda i, j: (min(max(i, 0), R_-1), min(max(j, 0), C_-1))
def outcomes(s, a):  # list of (prob, s', reward, done); step cost -1, goal +10, hazard -10; with prob slip the current pushes one cell 'down' after the action
    res = []
    for p, push in ((1-slip, 0), (slip, 1)):
        i, j = clip(s[0]+acts[a][0], s[1]+acts[a][1]); i, j = clip(i+push, j)
        r = -1.0; d = False
        if (i, j) == goal: r, d = 20.0, True
        elif (i, j) in haz: r, d = -10.0, True
        res.append((p, (i, j), r, d))
    return res
term = lambda s: s == goal or s in haz
P = {}
for s in S:
    for a in range(4): P[(s, a)] = [] if term(s) else outcomes(s, a)
def qfrom(V): return np.array([[sum(p*(r+(0 if d else gamma*V[sid[s2]])) for p, s2, r, d in P[(s, a)]) if P[(s, a)] else 0.0 for a in range(4)] for s in S])
V = np.zeros(nS); Vs = [V.copy()]
for k in range(400): V = qfrom(V).max(1); Vs.append(V.copy())
Vstar = V; err = [np.abs(v-Vstar).max() for v in Vs]; Qstar = qfrom(Vstar); pol = Qstar.argmax(1)
print('V*(start)', Vstar[sid[start]], 'err0', err[0], 'ratios err[k+1]/err[k] at k=5,10,20', [err[k+1]/err[k] for k in (5, 10, 20)], 'iters to 1e-6', next(k for k, e in enumerate(err) if e < 1e-6))
Vg = Vstar.reshape(R_, C_)
fig, ax = plt.subplots(1, 2, figsize=(8.4, 3.2)); im = ax[0].imshow(Vg, cmap='viridis', origin='upper'); plt.colorbar(im, ax=ax[0], label='$V^*(s)$')
for s in S:
    if term(s): ax[0].text(s[1], s[0], 'G' if s == goal else 'H', ha='center', va='center', color='w', fontsize=9)
    else:
        d = acts[pol[sid[s]]]; ax[0].arrow(s[1]-0.25*d[1], s[0]-0.25*d[0], 0.5*d[1], 0.5*d[0], head_width=0.12, color='w', length_includes_head=True)
ax[0].text(start[1], start[0]+0.38, 'start', color='w', fontsize=7, ha='center'); ax[0].set_xlabel('column $j$'); ax[0].set_ylabel('row $i$ (current pushes down)')
ks = np.arange(len(err)); ax[1].semilogy(ks[:150], np.array(err[:150])+1e-16, 'k-', label='$\\|V_k-V^*\\|_\\infty$'); ax[1].semilogy(ks[:150], err[0]*gamma**ks[:150], 'r--', label='$\\gamma^k\\|V_0-V^*\\|_\\infty$'); ax[1].set_xlabel('iteration $k$'); ax[1].set_ylabel('error'); ax[1].legend(fontsize=7); ax[1].set_ylim(1e-12, 30)
fig.tight_layout(); fs.save(fig, 'ch34_mdp')
# optimal-policy return from start by simulation
def step(rng, s, a):
    u = rng.random(); p, s2, r, d = P[(s, a)][0] if u < 1-slip else P[(s, a)][1]; return s2, r, d
def evaluate(policy_fn, rng, n=2000):
    G = []
    for _ in range(n):
        s = start; g = 0; disc = 1
        for t in range(100):
            s, r, d = step(rng, s, policy_fn(s)); g += disc*r; disc *= gamma
            if d: break
        G.append(g)
    return np.mean(G)
print('MC return of greedy-optimal policy from start', evaluate(lambda s: pol[sid[s]], np.random.default_rng(0)), 'vs V*', Vstar[sid[start]])
def Vpi(probs):  # exact value of a stochastic policy probs[nS,4] via linear solve
    A = np.eye(nS); b = np.zeros(nS)
    for s in S:
        if term(s): continue
        for a in range(4):
            for p, s2, r, d in P[(s, a)]:
                b[sid[s]] += probs[sid[s], a]*p*r
                if not d: A[sid[s], sid[s2]] -= gamma*probs[sid[s], a]*p
    return np.linalg.solve(A, b)
greedy = lambda Q: np.eye(4)[Q.argmax(1)]
print('check Vpi(opt policy)=V*', np.abs(Vpi(greedy(Qstar))-Vstar).max())
# ---- Q-learning
def qlearn(seed, n_ep=4000, alpha=0.1, eps=0.1):
    rng = np.random.default_rng(seed); Q = np.zeros((nS, 4)); rets = []; qerr = []; nonterm = [s for s in S if not term(s)]
    for ep in range(n_ep):
        s = nonterm[rng.integers(len(nonterm))]
        for t in range(100):
            a = rng.integers(4) if rng.random() < eps else int(Q[sid[s]].argmax()); s2, r, d = step(rng, s, a)
            tgt = r+(0 if d else gamma*Q[sid[s2]].max()); Q[sid[s], a] += alpha*(tgt-Q[sid[s], a]); s = s2
            if d: break
        if ep % 20 == 0: rets.append(Vpi(greedy(Q))[sid[start]]); qerr.append(np.abs(Q.max(1)-Vstar).max())
    return np.array(rets), np.array(qerr), Q
runs = [qlearn(k) for k in range(5)]; rets = np.array([r[0] for r in runs]); qerr = np.array([r[1] for r in runs]); ep = np.arange(rets.shape[1])*20
nt = [sid[s] for s in S if not term(s)]
print('Q-learning: greedy-policy value at start, ep0', rets[:, 0].mean(), 'ep 400', rets[:, 20].mean(), 'final', rets[:, -1].mean(), rets[:, -1].min(), 'V*(start)', Vstar[sid[start]], 'final max|V_Q-V*|', qerr[:, -1].mean(), 'policy agreement', np.mean([(r[2].argmax(1) == pol)[nt].mean() for r in runs]))
fig, ax = plt.subplots(1, 2, figsize=(8.0, 3.1))
for k in range(5): ax[0].plot(ep, rets[k], color='0.6', lw=0.7)
ax[0].plot(ep, rets.mean(0), 'k-', label='mean of 5 runs'); ax[0].axhline(Vstar[sid[start]], color='r', ls='--', label='$V^*(\\mathrm{start})$'); ax[0].set_xlim(0, 2000); ax[0].set_xlabel('training episode'); ax[0].set_ylabel('greedy-policy value at start'); ax[0].legend(fontsize=7, loc='lower right')
ax[1].semilogy(ep, qerr.mean(0), 'k-'); ax[1].set_xlabel('training episode'); ax[1].set_ylabel('$\\max_s|\\max_aQ(s,a)-V^*(s)|$'); fig.tight_layout(); fs.save(fig, 'ch34_qlearn')
# ---- policy gradient: bandit variance vs baseline, REINFORCE on the grid
rng = np.random.default_rng(5); mu_ = np.array([1.0, 2.0, 3.0]); sd_ = 1.0; pi = np.ones(3)/3
def gsample(b, n):
    a = rng.integers(3, size=n); r = mu_[a]+sd_*rng.normal(size=n); onehot = np.eye(3)[a]; glp = onehot-pi; return glp*(r-b)[..., None] if False else glp*(r-b)[:, None], a, r, glp
bs = np.linspace(-2, 8, 41); var = []
for b in bs: g = gsample(b, 200000)[0]; var.append(g.var(0).sum())
var = np.array(var); _, a_, r_, glp = gsample(0, 400000); bstar = (r_*(glp**2).sum(1)).mean()/(glp**2).sum(1).mean(); print('bandit: true grad', (pi*mu_).sum()*0+np.array([(pi[k]*(mu_[k]-(pi*mu_).sum())) for k in range(3)]), 'var at b=0', var[np.argmin(abs(bs))], 'at b=mean reward 2', var[np.argmin(abs(bs-2))], 'min', var.min(), 'b* est', bstar, 'argmin', bs[var.argmin()])
def reinforce(seed, baseline, n_ep=4000, lr=0.1):
    rng = np.random.default_rng(seed); th = np.zeros((nS, 4)); bv = np.zeros(nS); cnt = np.zeros(nS); rets = []
    for ep in range(n_ep):
        s = [q for q in S if not term(q)][rng.integers(len(S)-3)]; traj = []
        for t in range(60):
            lg = th[sid[s]]; pr = np.exp(lg-lg.max()); pr /= pr.sum(); a = rng.choice(4, p=pr); s2, r, d = step(rng, s, a); traj.append((sid[s], a, r, pr)); s = s2
            if d: break
        G = 0; g_all = []; 
        for (si, a, r, pr) in reversed(traj):
            G = r+gamma*G; g_all.append((si, a, G, pr))
        for (si, a, G, pr) in g_all:
            adv = G-(bv[si] if baseline else 0.0); gl = -pr.copy(); gl[a] += 1; th[si] += lr*adv*gl
            cnt[si] += 1; bv[si] += (G-bv[si])/cnt[si]
        if ep % 20 == 0:
            e = np.exp(th-th.max(1, keepdims=True)); rets.append(Vpi(e/e.sum(1, keepdims=True))[sid[start]])
    return np.array(rets)
rb = np.array([reinforce(k, True) for k in range(5)]); rn = np.array([reinforce(k, False) for k in range(5)]); epg = np.arange(rb.shape[1])*20
print('REINFORCE exact value at start: baseline ep0, 500, final', rb.mean(0)[[0, 25, -1]], 'no baseline', rn.mean(0)[[0, 25, -1]], 'V*', Vstar[sid[start]])
fig, ax = plt.subplots(1, 2, figsize=(8.0, 3.1)); ax[0].plot(bs, var, 'k-'); ax[0].axvline(2, color='0.6', ls=':'); ax[0].axvline(bstar, color='r', ls='--'); ax[0].set_xlabel('baseline $b$'); ax[0].set_ylabel('gradient-estimate variance'); ax[0].text(2.1, var.max()*0.9, '$b=\\mathbb{E}r$', fontsize=8)
ax[1].plot(epg, rb.mean(0), 'k-', label='with state baseline'); ax[1].plot(epg, rn.mean(0), 'r--', label='no baseline'); ax[1].axhline(Vstar[sid[start]], color='0.5', ls=':'); ax[1].set_xlabel('training episode'); ax[1].set_ylabel('policy value at start'); ax[1].legend(fontsize=7, loc='lower right'); fig.tight_layout(); fs.save(fig, 'ch34_pg')
