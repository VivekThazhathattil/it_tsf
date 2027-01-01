import numpy as np
import figstyle as fs, matplotlib.pyplot as plt
h=lambda p:0 if p in(0,1) else -(p*np.log2(p)+(1-p)*np.log2(1-p))
H=lambda p:-(p[p>0]*np.log2(p[p>0])).sum()
def MI(pS,Ch):  # Ch[s,d]
    J=pS[:,None]*Ch;pd=J.sum(0);return H(pS)+H(pd)-H(J.ravel())
pS=np.array([.9,.1]);al,be=.05,.2;C1=np.array([[1-al,al],[be,1-be]])
print('H(S)',H(pS),'I1',MI(pS,C1),'P(D=1)',pS@C1)
P1=pS@C1;print('H(D)',H(P1),'H(D|S)',.9*h(al)+.1*h(be))
flip=.1;F=np.array([[1-flip,flip],[flip,1-flip]]);C2=C1@F;print('cascade channel',C2,'I2',MI(pS,C2))
# two independent looks (conditionally independent given S), joint channel on (d1,d2)
C12=np.einsum('si,sj->sij',C1,C1).reshape(2,4);print('I(S;D1,D2) indep. second detector',MI(pS,C12))
# AND rule
andC=np.array([[1-(al*al),al*al],[1-(1-be)**2,(1-be)**2]]);orC=np.array([[(1-al)**2,1-(1-al)**2],[be*be,1-be*be]])
print('AND',MI(pS,andC),andC,'OR',MI(pS,orC),orC)
vals=[H(pS),MI(pS,C12),MI(pS,C1),MI(pS,C2)]
fig,ax=plt.subplots(figsize=(5.4,3.0));ax.bar(range(4),vals,color='0.8',edgecolor='k')
ax.set_xticks(range(4));ax.set_xticklabels(['$H(S)$','$I(S;D_1,D_2)$','$I(S;D_1)$','$I(S;D_3)$'])
for i,v in enumerate(vals):ax.text(i,v+.01,'%.3f'%v,ha='center')
ax.set_ylabel('bits per sample');ax.set_ylim(0,.62)
fig.tight_layout();fs.save(fig,'ch03_more3_detector',params=dict(alpha=al,beta=be,flip=flip))
