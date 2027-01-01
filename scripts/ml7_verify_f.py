import numpy as np
np.set_printoptions(precision=4, suppress=True)
rng = np.random.default_rng(9)
# Baird-type divergence: 7 states, 'dashed' action -> uniform random of states 1..6, 'solid' -> state 7; behaviour 6/7 dashed, target: always solid
gam = 0.99; nS = 7
X = np.zeros((nS, 8))
for i in range(6): X[i, i] = 2; X[i, 7] = 1
X[6, 6] = 1; X[6, 7] = 2
w0 = np.array([1, 1, 1, 1, 1, 1, 10, 1.0])
def run(mode, sweeps=1000, alpha=0.01, K=1):
    w = w0.copy(); wt = w.copy(); hist = []
    for it in range(sweeps):
        if mode == 'semi_sync':        # expected update, uniform state distribution (DP-style), target pi = solid => s' = 7
            d = np.ones(nS)/nS
            delta = gam*X[6]@(wt if mode == 'x' else w)-X@w   # reward 0
            w = w+alpha*(X.T@(d*delta))*nS     # sum over states (not average) as in Baird
        elif mode == 'onpolicy':      # on-policy distribution: all mass on state 7 (target policy always goes to state 7)
            delta = gam*X[6]@w-X[6]@w; w = w+alpha*delta*X[6]
        elif mode == 'frozen':
            delta = gam*X[6]@wt-X@w; w = w+alpha*(X.T@delta)
            if (it+1) % K == 0: wt = w.copy()
        hist.append(np.linalg.norm(w))
    return np.array(hist)
for mode in ['semi_sync', 'frozen']:
    for K in ([1] if mode == 'semi_sync' else [1, 10, 100]):
        h = run(mode, K=K); print(mode, 'K', K, '||w|| at sweeps 0,10,100,1000:', h[0].round(2), h[9].round(2), h[99].round(2), h[999].round(2))
# true value is 0 everywhere (rewards 0); eigenvalues of E matrix
d = np.ones(nS)/nS; Pm = np.zeros((nS, nS)); Pm[:, 6] = 1   # target policy transitions
M = X.T@np.diag(d)@(np.eye(nS)-gam*Pm)@X
print('real parts of eigs of X^T D (I - gamma P) X:', np.sort(np.linalg.eigvals(M).real))
# least-squares (TD fixed point) exists? w=0 is the exact solution; with expected update dw = -alpha*M w, diverges if some Re eig <0
# fitted value iteration (target frozen, inner regression solved exactly)
Xp = np.linalg.pinv(X); Tm = gam*Xp@np.outer(np.ones(nS), X[6])   # w_new = pinv(X) (gam * X6.w * 1)
print('spectral radius of projected Bellman map (uniform weights)', max(abs(np.linalg.eigvals(Tm))))
w = w0.copy()
for k in range(1, 201):
    w = Tm@w
    if k in (1, 10, 100, 200): print('FVI iter', k, np.linalg.norm(w))
# long runs frozen target
for K in [10, 100]:
    h = run('frozen', sweeps=20000, K=K); print('frozen K', K, 'norm at 1000, 5000, 20000', h[999].round(2), h[4999].round(2), h[19999].round(2))
# on-policy version
h = run('onpolicy', sweeps=2000); print('on-policy norm 0, 2000', h[0].round(3), h[-1].round(3))
