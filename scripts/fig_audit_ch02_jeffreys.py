from figstyle import *
d=lambda a,b:a*np.log2(a/b)+(1-a)*np.log2((1-a)/(1-b))
p=np.linspace(0.005,0.995,400); q=0.5
fig,ax=plt.subplots(figsize=(4.8,3.1))
ax.plot(p,d(p,q),'k-',label='$D(P\\|Q)$'); ax.plot(p,d(q,p),'r--',label='$D(Q\\|P)$'); ax.plot(p,d(p,q)+d(q,p),'b-.',label='$J(P\\|Q)$')
ax.plot([0.9],[d(0.9,0.5)+d(0.5,0.9)],'bo')
ax.set_xlabel('$p=P(1)$ with $P=\\mathrm{Bern}(p)$, $Q=\\mathrm{Bern}(\\frac{1}{2})$'); ax.set_ylabel('divergence [bit]'); ax.set_xticks([0,0.5,1]); ax.set_ylim(0,3); ax.legend()
save(fig,'ch02_audit_jeffreys',params=dict(q=q)); print(d(.9,.5),d(.5,.9))
