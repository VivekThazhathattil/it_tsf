from figstyle import *
from scipy.integrate import solve_ivp
# homogeneous shear, LRR-IP (Rotta C1, isotropisation-of-production C2) + eps equation, S=dU/dy
C1,C2,Ce1,Ce2=1.8,0.6,1.44,1.92; S=1.0
def rhs(t,s):
    uu,vv,ww,uv,e=s; k=.5*(uu+vv+ww); P11=-2*uv*S; P12=-vv*S; P=-uv*S
    d=[]
    for i,(Pij,rij,dij) in enumerate([(P11,uu,1),(0,vv,1),(0,ww,1)]): pass
    def R(Pij,rij,delta): return -C1*e/k*(rij-2/3*k*delta)-C2*(Pij-2/3*P*delta)
    return [P11+R(P11,uu,1)-2/3*e, 0+R(0,vv,1)-2/3*e, 0+R(0,ww,1)-2/3*e, P12+R(P12,uv,0), e/k*(Ce1*P-Ce2*e)]
s0=[1,1,1,0,1.0]; s0=[1/1.5*1.0]*3+[0,0.3]; sol=solve_ivp(rhs,[0,12],s0,rtol=1e-9,atol=1e-12,dense_output=True)
t=np.linspace(0,12,400); y=sol.sol(t); k=.5*(y[0]+y[1]+y[2]); P=-y[3]*S
fig,ax=plt.subplots(1,2,figsize=(8.4,3.1))
b11=y[0]/(2*k)-1/3; b22=y[1]/(2*k)-1/3; b33=y[2]/(2*k)-1/3; b12=y[3]/(2*k)
for q,l,c,ls in [(b11,r'$b_{11}$','r','-'),(b22,r'$b_{22}$','b','--'),(b33,r'$b_{33}$','k','-.'),(b12,r'$b_{12}$','m',':')]: ax[0].plot(t*S,q,c=c,ls=ls,label=l)
ax[0].set_xlabel(r'$St$'); ax[0].set_ylabel(r'$b_{ij}=\overline{u_iu_j}/2k-\delta_{ij}/3$'); ax[0].legend(fontsize=8,ncol=2); ax[0].axhline(0,c='gray',lw=.4)
ax[1].plot(t*S,P/y[4],'r-',label=r'$\mathcal{P}/\varepsilon$'); ax[1].axhline((Ce2-1)/(Ce1-1),c='k',ls=':',lw=.8); ax[1].plot(t*S,-y[3]/k,'b--',label=r'$-\overline{uv}/k$')
ax[1].set_xlabel(r'$St$'); ax[1].legend(fontsize=8); ax[1].set_ylim(0,2.4)
print('final b',b11[-1],b22[-1],b33[-1],b12[-1],'P/eps',(P/y[4])[-1],'-uv/k',(-y[3]/k)[-1],'uu:vv:ww',y[0][-1]/y[0][-1],y[1][-1]/y[0][-1],y[2][-1]/y[0][-1])
fig.tight_layout(); save(fig,'ch12_rst_shear',params=dict(C1=C1,C2=C2,Ce1=Ce1,Ce2=Ce2,model='LRR-IP homogeneous shear'))
