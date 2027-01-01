import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(__file__)); from ml7_env import *
np.set_printoptions(precision=4, suppress=True)
P, Rw, term = gridworld(); g = 0.9
Vs, k, hist = value_iteration(P, Rw, g, 1e-12)
Vp, pi, it, ph = policy_iteration(P, Rw, g)
print('VI iters', k, 'PI iters', it, 'max diff', abs(Vs-Vp).max(), 'V*(start 4,0)', Vs[20], 'V* goal-adj (0,3)', Vs[3])
# VI error bound and contraction
Vstar = Vs; V0 = np.zeros(25); V1 = q_from_v(P, Rw, V0, g).max(1)
b0 = abs(V1-V0).max()
for kk in [1, 5, 10, 20, 40]:
    Vk = hist[kk-1] if kk>0 else V0
    print('k', kk, 'err', abs(Vk-Vstar).max(), 'bound g^k/(1-g)*|V1-V0|', g**kk/(1-g)*b0)
# stopping rule: greedy policy suboptimality
for eps in [1.0, 0.1, 0.01]:
    V = V0.copy()
    while True:
        Vn = q_from_v(P, Rw, V, g).max(1); d = abs(Vn-V).max(); V = Vn
        if d < eps*(1-g)/(2*g): break
    pg = np.eye(4)[q_from_v(P, Rw, V, g).argmax(1)]; Vg = eval_policy(P, Rw, pg, g)
    print('eps', eps, 'greedy subopt', abs(Vg-Vstar).max(), 'bound', eps)
# gamma sweep: iterations for VI vs PI
for gg in [0.5, 0.9, 0.99, 0.999]:
    _, kv, _ = value_iteration(P, Rw, gg, 1e-8); _, _, ip, _ = policy_iteration(P, Rw, gg); print('gamma', gg, 'VI', kv, 'PI', ip)
# policy improvement monotone
print('PI value monotone', all((ph[i+1] >= ph[i]-1e-9).all() for i in range(len(ph)-1)), [round(h[20], 3) for h in ph])
# closed form 3-state chain
Pc = np.array([[0.5, 0.5, 0], [0.2, 0.3, 0.5], [0, 0, 1.0]]); rc = np.array([1.0, 2.0, 0.0]); gg = 0.9
print('closed form', np.linalg.solve(np.eye(3)-gg*Pc, rc))
V = np.zeros(3)
for _ in range(500): V = rc+gg*Pc@V
print('iter', V)
# Tiger POMDP belief
p = 0.85; b = 0.5
for obs in ['L', 'L', 'R', 'L']:
    lik_L = p if obs == 'L' else 1-p; lik_R = 1-lik_L
    b = b*lik_L/(b*lik_L+(1-b)*lik_R); print('obs', obs, 'P(tiger left)', b)
# aliasing: threshold of listening before opening: with rewards +10 / -100 open right if tiger-left, need belief>
# expected reward open: open the right door gives +10 if tiger left, -100 if tiger right: E = 10 b - 100 (1-b)
print('belief threshold open', 100/110)
# n listens all agreeing
for n in range(1, 6):
    k0 = n; bb = p**n/(p**n+(1-p)**n); print(n, 'consistent obs ->', bb, 'E[open]=', 10*bb-100*(1-bb))
