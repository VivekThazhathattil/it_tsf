import numpy as np, figstyle as fs
plt = fs.plt
P1, P2, N = 10., 2., 1.
lg = lambda x: 0.5*np.log2(1+x)
Csum = lg((P1+P2)/N); a = np.linspace(1e-4, 1-1e-4, 2000)
R1 = a*lg(P1/(a*N)); R2 = (1-a)*lg(P2/((1-a)*N)); astar = P1/(P1+P2)
print('Csum', Csum, 'equal split', 0.5*lg(2*P1/N)+0.5*lg(2*P2/N), 'at astar', astar*lg(P1/(astar*N))+(1-astar)*lg(P2/((1-astar)*N)))
print('corner single', lg(P1/N), lg(P2/N), 'after SIC: user2 given user1 decoded', lg(P2/N), 'user1 treating 2 as noise', lg(P1/(P2+N)))
print('rates at astar', astar*lg(P1/(astar*N)), (1-astar)*lg(P2/((1-astar)*N)), 'equal', 0.5*lg(2*P1/N), 0.5*lg(2*P2/N))
fig, ax = plt.subplots()
c1, c2 = lg(P1/N), lg(P2/N)
ax.plot([0, c1, c1, Csum-c2, 0, 0], [0, 0, Csum-c1, c2, c2, 0], 'k-', label='MAC capacity region (pentagon)')
ax.plot(R1, R2, 'r--', label='FDMA, bandwidth share $\\alpha$ to user 1')
ax.plot([astar*lg(P1/(astar*N))], [(1-astar)*lg(P2/((1-astar)*N))], 'bo', label=r'$\alpha=P_1/(P_1+P_2)$')
ax.plot([0.5*lg(2*P1/N)], [0.5*lg(2*P2/N)], 'gs', label=r'equal split $\alpha=\frac{1}{2}$')
ax.set_xlabel('rate of user 1 (bit per use)'); ax.set_ylabel('rate of user 2 (bit per use)'); ax.legend(loc='lower left', fontsize=8)
fs.save(fig, 'ch07_more4_fdma', params=dict(P1=P1, P2=P2))
