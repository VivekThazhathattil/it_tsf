"""Tiny numpy RL environments and dynamic-programming helpers for batch ml7."""
import numpy as np
A_MOVES = [(-1, 0), (0, 1), (1, 0), (0, -1)]  # N E S W
def gridworld(R=5, C=5, goal=(0, 4), trap=(1, 4), slip=0.1, step=-1.0, rg=10.0, rt=-10.0):
    """Slippery grid: intended move w.p. 1-2*slip, each perpendicular w.p. slip. Reward on entering a cell. Returns P[s,a,s'], r[s,a,s'], terminal mask."""
    n = R*C; P = np.zeros((n, 4, n)); Rw = np.zeros((n, 4, n)); term = np.zeros(n, bool)
    idx = lambda i, j: i*C+j
    term[idx(*goal)] = True; term[idx(*trap)] = True
    for i in range(R):
        for j in range(C):
            s = idx(i, j)
            if term[s]: P[s, :, s] = 1; continue
            for a in range(4):
                for b, pr in ((a, 1-2*slip), ((a+1) % 4, slip), ((a-1) % 4, slip)):
                    di, dj = A_MOVES[b]; i2, j2 = i+di, j+dj
                    if not (0 <= i2 < R and 0 <= j2 < C): i2, j2 = i, j
                    s2 = idx(i2, j2); P[s, a, s2] += pr
                    Rw[s, a, s2] = rg if (i2, j2) == goal else rt if (i2, j2) == trap else step
    return P, Rw, term
def eval_policy(P, Rw, pi, gamma):
    """pi[s,a]; exact V = (I-gamma P_pi)^-1 r_pi."""
    Ppi = np.einsum('sa,sat->st', pi, P); rpi = np.einsum('sa,sat,sat->s', pi, P, Rw)
    return np.linalg.solve(np.eye(len(rpi))-gamma*Ppi, rpi)
def q_from_v(P, Rw, V, gamma): return np.einsum('sat,sat->sa', P, Rw)+gamma*np.einsum('sat,t->sa', P, V)
def value_iteration(P, Rw, gamma, tol=1e-10, V0=None, maxit=100000):
    V = np.zeros(P.shape[0]) if V0 is None else V0.copy(); hist = []
    for k in range(maxit):
        Vn = q_from_v(P, Rw, V, gamma).max(1); d = np.abs(Vn-V).max(); V = Vn; hist.append(V.copy())
        if d < tol: break
    return V, k+1, hist
def policy_iteration(P, Rw, gamma, pi0=None):
    n = P.shape[0]; pi = np.eye(4)[np.zeros(n, int)] if pi0 is None else pi0; it = 0; hist = []
    while True:
        V = eval_policy(P, Rw, pi, gamma); hist.append(V.copy()); Q = q_from_v(P, Rw, V, gamma)
        new = np.eye(4)[Q.argmax(1)]; it += 1
        if (new.argmax(1) == pi.argmax(1)).all() or it > 200: return V, pi, it, hist
        pi = new
