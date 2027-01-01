from figstyle import *
hb=lambda p:-(p*np.log2(p)+(1-p)*np.log2(1-p))
p=np.linspace(1e-4,1-1e-4,400); py=np.array([0.6,0.4]); q=np.array([0.1,0.5]); pz=py@q
HZ=hb(pz); HZY=py@hb(q)
fig,ax=plt.subplots(figsize=(4.8,3.2))
ax.plot(p,hb(p),'k-',label='$h_b(p)$, entropy of $\\mathrm{Bern}(p)$')
ax.plot(q,hb(q),'r--',label='chord between $q_0,q_1$')
ax.plot(q,hb(q),'ro'); ax.plot([pz],[HZ],'bs'); ax.plot([pz],[HZY],'b^')
ax.annotate('$H(Z)=%.3f$'%HZ,(pz,HZ),(0.55,0.97),arrowprops=dict(arrowstyle='-',lw=0.6),color='b')
ax.annotate('$H(Z|Y)=%.3f$'%HZY,(pz,HZY),(0.5,0.45),arrowprops=dict(arrowstyle='-',lw=0.6),color='b')
ax.set_xlabel('$P(Z=1)$'); ax.set_ylabel('entropy [bit]'); ax.set_xticks([0,0.1,0.26,0.5,1]); ax.set_xticklabels(['0','$q_0$','$P_Z$','$q_1$','1']); ax.set_yticks([0,0.5,1])
ax.legend(loc='lower center',fontsize=8)
save(fig,'ch02_audit_condred',params=dict(PY1=0.4,q0=0.1,q1=0.5))
print(HZ,HZY)
