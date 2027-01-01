from figstyle import *
from matplotlib.patches import Circle
# Schematic: output space of typical strings (large disc, ~2^{nH(Y)}) with disjoint noise clouds (small discs, ~2^{nH(Y|X)}) around codewords
R=1.0; r=0.17
pts=[]; rng=np.random.default_rng(3)
while len(pts)<22 and len(pts)<400:                       # random sequential packing of non-overlapping clouds inside the big disc
    for _ in range(4000):
        p=rng.uniform(-1,1,2)
        if np.hypot(*p)<=R-r and all(np.hypot(*(p-q))>=2*r*1.04 for q in pts): pts.append(p);break
    else: break
fig,ax=plt.subplots(figsize=(4.4,4.4))
ax.add_patch(Circle((0,0),R,fc='none',ec='k',lw=1.4))
for i,p in enumerate(pts):
    ax.add_patch(Circle(p,r,fc='0.88',ec='r' if i else 'b',ls='--' if i else '-',lw=1.0 if i else 1.6))
    ax.plot(*p,'k.',ms=4)
p0=pts[0]; ax.annotate(r'cloud of one codeword $x^n$:'+'\n'+r'$\approx2^{nH(Y|X)}$ strings',xy=p0+np.array([r*0.7,r*0.7]),xytext=(0.15,1.25),ha='left',fontsize=9,arrowprops=dict(arrowstyle='->',lw=0.8))
ax.text(0,-1.18,r'all typical outputs: $\approx2^{nH(Y)}$ strings',ha='center',fontsize=9)
ax.text(0,-1.34,r'number of clouds that fit: $M\lesssim2^{nH(Y)}/2^{nH(Y|X)}=2^{n\,I(X;Y)}$',ha='center',fontsize=9)
ax.set_xlim(-1.1,1.1);ax.set_ylim(-1.4,1.5);ax.set_aspect('equal');ax.axis('off')
save(fig,'ch04_audit_clouds',params=dict(kind='schematic, random sequential packing',seed=3,clouds=len(pts)))
