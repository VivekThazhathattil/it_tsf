import numpy as np
import figstyle as fs, matplotlib.pyplot as plt
H=lambda p:-(p[p>0]*np.log2(p[p>0])).sum()
A=np.array([.9,.1]);B=np.array([.4,.6]);A=np.array([.95,.05,0,0]);B=np.array([.05,.1,.45,.4])
A=np.array([.9,.1]);B=np.array([.1,.9])
for A,B in ((np.array([.9,.1]),np.array([.1,.9])),(np.array([.9,.1]),np.array([.5,.5]))):
    l=np.linspace(0,1,201);Hm=np.array([H(x*A+(1-x)*B) for x in l]);av=l*H(A)+(1-l)*H(B)
    hb=np.array([H(np.array([x,1-x])) for x in l]);gap=Hm-av
    print(A,B,'at lam=.5: Hmix',Hm[100],'avg',av[100],'gap',gap[100],'h(lam)',hb[100],'max gap',gap.max(),'at',l[gap.argmax()])
    if A[0]==.9 and B[0]==.1:
        fig,ax=plt.subplots(1,2,figsize=(7.4,3.1))
A=np.array([.9,.1]);B=np.array([.1,.9]);l=np.linspace(0,1,201)
Hm=np.array([H(x*A+(1-x)*B) for x in l]);av=l*H(A)+(1-l)*H(B);hb=np.array([H(np.array([x,1-x])) for x in l])
ax[0].plot(l,Hm,'k-',label='pooled data $H(\\lambda P_A+(1-\\lambda)P_B)$');ax[0].plot(l,av,'r--',label='average of the two entropies');ax[0].plot(l,hb,'b-.',label='label entropy $h_b(\\lambda)$')
ax[0].set_xlabel('fraction $\\lambda$ of samples from regime A');ax[0].set_ylabel('entropy (bit per sample)');ax[0].legend(loc='lower center',fontsize=7.5);ax[0].set_ylim(0,1.15)
B2=np.array([.5,.5]);Hm2=np.array([H(x*A+(1-x)*B2) for x in l]);av2=l*H(A)+(1-l)*H(B2)
for Bq,c,ls,lab in ((B,'k','-','$P_B=(0.1,0.9)$'),(B2,'r','--','$P_B=(0.5,0.5)$'),(np.array([.9,.1]),'b','-.','$P_B=P_A$')):
    g=np.array([H(x*A+(1-x)*Bq)-x*H(A)-(1-x)*H(Bq) for x in l]);ax[1].plot(l,g,color=c,ls=ls,label=lab)
ax[1].plot(l,hb,'g:',label='upper bound $h_b(\\lambda)$')
ax[1].set_xlabel('fraction $\\lambda$ of samples from regime A');ax[1].set_ylabel('gap $=I$(regime; value) (bit)');ax[1].legend(loc='upper center',fontsize=7.5);ax[1].set_ylim(0,1.6)
fig.tight_layout();fs.save(fig,'ch01_more4_mixture')
