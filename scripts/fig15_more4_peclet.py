"""ch15 more4: steady 1-D advection-diffusion c u_x = nu u_xx, u(0)=0,u(1)=1, central vs upwind differences, cell Peclet number."""
from figstyle import *
def solve(Pe, M, scheme):
    h = 1/M; Ph = Pe*h; A = np.zeros((M-1, M-1)); b = np.zeros(M-1)
    for j in range(M-1):
        if scheme == 'central': lo, di, up = -(1/h**2)-Pe/(2*h), 2/h**2, -(1/h**2)+Pe/(2*h)
        else: lo, di, up = -(1/h**2)-Pe/h, 2/h**2+Pe/h, -1/h**2
        di_ = di; A[j, j] = di_
        if j > 0: A[j, j-1] = lo
        if j < M-2: A[j, j+1] = up
    # boundary u(1)=1 contributes -up*1 to last equation
    up_last = (-(1/h**2)+Pe/(2*h)) if scheme == 'central' else -1/h**2; b[-1] = -up_last
    u = np.linalg.solve(A, b); return np.linspace(0, 1, M+1), np.concatenate([[0], u, [1]])
Pe = 50.; xe = np.linspace(0, 1, 2000); ue = np.expm1(Pe*xe)/np.expm1(Pe)
for M in (10, 20, 40, 80):
    xc, uc = solve(Pe, M, 'central'); xu, uu = solve(Pe, M, 'upwind'); Ph = Pe/M
    print('M=%d Pe_h=%.2f: central min %.4f max %.4f ; upwind min %.4f max %.4f ; ratio r=%.3f' % (M, Ph, uc.min(), uc.max(), uu.min(), uu.max(), (1+Ph/2)/(1-Ph/2)))
fig, ax = plt.subplots(1, 2, figsize=(9.5, 3.3))
ax[0].plot(xe, ue, 'k-', label='exact'); xc, uc = solve(Pe, 10, 'central'); ax[0].plot(xc, uc, 'ro--', ms=4, label=r'central, $M=10$ ($Pe_h=5$)'); xu, uu = solve(Pe, 10, 'upwind'); ax[0].plot(xu, uu, 'bs-.', ms=4, label=r'upwind, $M=10$')
xc, uc = solve(Pe, 40, 'central'); ax[0].plot(xc, uc, 'g:', label=r'central, $M=40$ ($Pe_h=1.25$)'); ax[0].set_xlabel('$x/L$'); ax[0].set_ylabel('$u$'); ax[0].legend(loc='upper left', fontsize=8)
Ph = np.linspace(0.01, 8, 400); r = (1+Ph/2)/(1-Ph/2); ax[1].plot(Ph[Ph < 2], r[Ph < 2], 'k-', label='central'); ax[1].plot(Ph[Ph > 2], r[Ph > 2], 'k-'); ax[1].plot(Ph, 1+Ph, 'b--', label='upwind'); ax[1].axhline(0, color='0.5', lw=0.7); ax[1].axvline(2, color='r', ls=':')
ax[1].set_ylim(-8, 9); ax[1].set_xlabel('cell Péclet number $Pe_h=ch/\\nu$'); ax[1].set_ylabel(r'ratio $r=(u_{j+1}-u_j)/(u_j-u_{j-1})$'); ax[1].legend(loc='upper right')
fig.tight_layout(); save(fig, 'ch15_more4_peclet', params=dict(Pe=Pe))
