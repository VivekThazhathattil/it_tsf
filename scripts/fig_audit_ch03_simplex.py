from figstyle import *
P0=np.array([.5,.3,.2]); P1=np.array([.2,.3,.5])
V=np.array([[0,0],[1,0],[.5,np.sqrt(3)/2]])  # corners = letters 1,2,3
xy=lambda p: np.asarray(p)@V
fig,ax=plt.subplots(figsize=(4.6,4.2))
tri=np.vstack([V,V[0]]); ax.plot(tri[:,0],tri[:,1],'k-')
lam=np.linspace(0,1,200); Pl=np.array([P0**(1-l)*P1**l for l in lam]); Pl/=Pl.sum(1,keepdims=True)
c=xy(Pl); ax.plot(c[:,0],c[:,1],'r--',label='Chernoff family $P_\\lambda\\propto P_0^{1-\\lambda}P_1^{\\lambda}$ (curved)')
# boundary E_P[g]=0 with g=ln(P1/P0): P1-letter weight
g=np.log(P1/P0); t=np.linspace(0,1,2)
# points on the triangle edges where sum P g=0: solve on edges
pts=[]
for i,j in [(0,1),(1,2),(0,2)]:
    a,b=g[i],g[j]
    if a*b<0 or a==0 or b==0:
        if a==b: continue
        s=-b/(a-b); p=np.zeros(3); p[i]=s; p[j]=1-s
        if 0<=s<=1: pts.append(p)
# unique
U=[];[U.append(p) for p in pts if not any(np.allclose(p,u) for u in U)]
b=xy(np.array(U)); ax.plot(b[:,0],b[:,1],'b-.',label='boundary $E_P[\\ln(P_1/P_0)]=0$ (straight)')
from scipy.optimize import brentq
f=lambda l:(lambda p:(p/p.sum())@g)(P0**(1-l)*P1**l); ls=brentq(f,0,1); Ps=P0**(1-ls)*P1**ls; Ps/=Ps.sum()
for p,lab,off in [(P0,'$P_0$',(-0.07,-0.04)),(P1,'$P_1$',(0.02,0.02)),(Ps,'$P_{\\lambda^*}$',(-0.02,-0.075))]:
    q=xy(p); ax.plot(*q,'ko' if lab!='$P_{\\lambda^*}$' else 'gs',ms=5); ax.text(q[0]+off[0],q[1]+off[1],lab)
for k,lab in enumerate(['letter 1','letter 2','letter 3']): ax.text(V[k,0]+[-0.06,0.02,0.0][k],V[k,1]+[-0.06,-0.06,0.04][k],lab,ha='center')
ax.set_aspect('equal'); ax.axis('off'); ax.legend(loc='upper center',bbox_to_anchor=(0.5,-0.02),fontsize=8)
save(fig,'ch03_simplex',params=dict(P0=P0.tolist(),P1=P1.tolist(),lambda_star=ls))
print(ls,Ps)
