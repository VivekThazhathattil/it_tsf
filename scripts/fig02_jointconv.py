from figstyle import *
d=lambda a,b:a*np.log2(a/b)+(1-a)*np.log2((1-a)/(1-b))
P1,Q1,P2,Q2=0.1,0.3,0.8,0.5; lam=np.linspace(0,1,201)
g=d(lam*P1+(1-lam)*P2,lam*Q1+(1-lam)*Q2); ch=lam*d(P1,Q1)+(1-lam)*d(P2,Q2)
fig,ax=plt.subplots(figsize=(4.8,3.1))
ax.plot(lam,g,'k-',label='$D$ of the mixtures'); ax.plot(lam,ch,'r--',label='mixture of the $D$s (chord)')
l0=0.5; ax.plot([l0],[d(l0*P1+(1-l0)*P2,l0*Q1+(1-l0)*Q2)],'bo'); ax.plot([l0],[l0*d(P1,Q1)+(1-l0)*d(P2,Q2)],'bs')
ax.set_xlabel('$\\lambda$'); ax.set_ylabel('bit'); ax.legend()
save(fig,'ch02_jointconv',params=dict(P1=P1,Q1=Q1,P2=P2,Q2=Q2)); print(d(P1,Q1),d(P2,Q2),g[100],ch[100])
