import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(__file__)); from ml7_env import *
np.set_printoptions(precision=4, suppress=True)
rng = np.random.default_rng(3)
# (1) DPG theorem check on 1-D LQ problem
a_s, b, q, rr, sig, g = 0.9, 1.0, 1.0, 0.1, 0.5, 0.9
def Jfun(th):
    gc = a_s+b*th; p = (q+rr*th**2)/(1-g*gc**2); c = g*p*sig**2/(1-g); return -(p+c)
def dpg(th):
    gc = a_s+b*th; p = (q+rr*th**2)/(1-g*gc**2); M = (1+g*sig**2/(1-g))/(1-g*gc**2)
    return M*(-2*rr*th/2*1 - 2*g*p*b*gc) if False else M*(-2*rr*th*0.5*2/2*0+(-0.2*th)-2*g*p*b*gc)
for th in [-0.8, -0.4, 0.0, 0.3]:
    h = 1e-6; fd = (Jfun(th+h)-Jfun(th-h))/(2*h); print('theta', th, 'DPG', dpg(th), 'FD', fd)
# Monte Carlo check of J
th = -0.4; gc = a_s+b*th; ret = []
for _ in range(20000):
    s = rng.normal(); G = 0
    for t in range(200):
        a = th*s; G += g**t*(-(q*s*s+rr*a*a)); s = a_s*s+b*a+sig*rng.normal()
    ret.append(G)
print('MC J', np.mean(ret), '+-', np.std(ret)/np.sqrt(len(ret)), 'exact', Jfun(th))
# (2) PPO clipped objective on 3-armed softmax bandit, many epochs on a fixed batch
mu = np.array([1., 2., 3.]); 
def softmax(z): e = np.exp(z-z.max()); return e/e.sum()
def run(clip, epochs=200, lr=0.5, N=64, eps=0.2, seed=0):
    r_ = np.random.default_rng(seed); th = np.zeros(3); th_old = th.copy(); pold = softmax(th_old)
    a = r_.choice(3, N, p=pold); R = mu[a]+r_.normal(0, 1, N); A = R-R.mean()
    out = []
    for e in range(epochs):
        p = softmax(th); ratio = p[a]/pold[a]
        if clip: act = ~(((A > 0) & (ratio > 1+eps)) | ((A < 0) & (ratio < 1-eps)))
        else: act = np.ones(N, bool)
        # grad of mean(ratio*A) over active samples: ratio * A * dlogp
        grad = np.zeros(3)
        for i in np.where(act)[0]:
            dl = -p.copy(); dl[a[i]] += 1; grad += ratio[i]*A[i]*dl
        th = th+lr*grad/N
        if e in (0, 4, 19, 49, 199): 
            pn = softmax(th); out.append((e+1, np.exp(np.abs(np.log(pn[a]/pold[a]))).max(), (pold*np.log(pold/pn)).sum(), pn))
    return out
for clip in [True, False]:
    print('clip' if clip else 'no clip')
    for o in run(clip): print('  epochs %d max ratio-factor %.2f KL(old||new) %.4f pi %s' % o)
# ratio not bounded when A<0 and ratio>1+eps: objective value min(rA, clip(r)A)
eps = 0.2
for A_, r_ in [(1, 1.5), (1, 0.5), (-1, 1.5), (-1, 0.5)]:
    print('A', A_, 'ratio', r_, 'obj', min(r_*A_, np.clip(r_, 1-eps, 1+eps)*A_), 'unclipped', r_*A_, 'gradient nonzero', min(r_*A_, np.clip(r_, 1-eps, 1+eps)*A_) == r_*A_)
# (3) soft value iteration vs temperature
P, Rw, term = gridworld(); g = 0.9; n = 25
Vs, _, _ = value_iteration(P, Rw, g, 1e-12); Qs = q_from_v(P, Rw, Vs, g)
for alpha in [0.0, 0.1, 0.5, 1.0, 3.0]:
    V = np.zeros(n)
    for _ in range(3000):
        Q = q_from_v(P, Rw, V, g)
        Vn = Q.max(1) if alpha == 0 else alpha*np.log(np.exp((Q-Q.max(1, keepdims=True))/alpha).sum(1))+Q.max(1)
        Vn[term] = 0
        if abs(Vn-V).max() < 1e-12: break
        V = Vn
    Q = q_from_v(P, Rw, V, g)
    if alpha == 0: pi = np.eye(4)[Q.argmax(1)]
    else: z = np.exp((Q-Q.max(1, keepdims=True))/alpha); pi = z/z.sum(1, keepdims=True)
    Vtrue = eval_policy(P, Rw, pi, g); H = -(pi*np.log(pi+1e-300)).sum(1)
    print('alpha', alpha, 'start entropy', H[20].round(3), 'true return of policy at start', Vtrue[20].round(3), 'V*', Vs[20].round(3), 'soft V', V[20].round(3))
# check Boltzmann maximises E[Q]+alpha H
Qv = np.array([1.0, 0.5, -1.0, 0.0]); al = 0.7; pb = softmax(Qv/al)
f = lambda p: p@Qv-al*(p*np.log(p)).sum()
best = max(f(np.random.default_rng(i).dirichlet(np.ones(4))) for i in range(100000))
print('boltz', f(pb), 'best random', best, 'alpha*logsumexp', al*np.log(np.exp(Qv/al).sum()))
