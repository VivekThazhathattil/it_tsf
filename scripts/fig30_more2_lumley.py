"""ch30 more2: Lumley triangle and anisotropy states."""
from figstyle import *
def inv(u2,v2,w2,uv=0.):
    k2=u2+v2+w2; b=np.diag([u2,v2,w2])/k2-np.eye(3)/3; b[0,1]=b[1,0]=-uv/k2
    return np.cbrt(np.trace(b@b@b)/6),np.sqrt(np.trace(b@b)/6),np.linalg.eigvalsh(b)
xi=np.linspace(-1/6,1/3,300)
fig,ax=plt.subplots(figsize=(4.6,3.6))
ax.plot(xi,np.abs(xi),'k-')
x2=np.linspace(-1/6,1/3,300);ax.plot(x2,np.sqrt(1/27+2*x2**3),'k-')
ax.plot([0],[0],'ko');ax.annotate('isotropic',(0,0),(0.03,0.01),fontsize=8)
ax.plot([1/3],[1/3],'ks');ax.annotate('1-component',(1/3,1/3),(0.1,0.355),fontsize=8)
ax.plot([-1/6],[1/6],'ks');ax.annotate('2-comp. axisym.',(-1/6,1/6),(-0.17,0.2),fontsize=8)
ax.annotate('2-component limit',(-0.1,0.25),fontsize=8);ax.annotate('axisym. expansion',(0.17,0.03),fontsize=7)
pts=[('log layer, full tensor',4.0,0.8,1.4,'r','o',1.0),('log layer, normal stresses only',4.0,0.8,1.4,'k','o',0.0),('eddy-viscosity model',3.1*2/3,3.1*2/3,3.1*2/3,'g','x',1.0),('$y^+\\approx15$ (normal)',7.3,0.3,0.8,'b','^',0.),('$y^+\\approx5$ (normal)',3.6,0.01,0.4,'m','v',0.)]
for n,u,v,w,c,mk,uv in pts:
    x,e,ev=inv(u,v,w,uv);ax.plot(x,e,c+mk,label=n);print(n,round(x,3),round(e,3),np.round(ev,3))
ax.set_xlim(-0.2,0.38);ax.set_ylim(0,0.4);ax.set_xlabel(r'$\xi$');ax.set_ylabel(r'$\eta$');ax.legend(fontsize=6.5,loc='upper left',bbox_to_anchor=(0.0,0.97))
fig.tight_layout();save(fig,'ch30_more2_lumley',params=dict(note='illustrative stress ratios'))
