"""nb4: Bak-Tang-Wiesenfeld sandpile avalanche statistics."""
import numpy as np, figstyle as fs, matplotlib.pyplot as plt
rng=np.random.default_rng(7)
def sandpile(L,ngrains,burn):
    z=np.zeros((L+2,L+2),int);sizes=[]
    for g in range(ngrains):
        i,j=rng.integers(1,L+1,2);z[i,j]+=1;s=0
        while True:
            t=np.argwhere(z[1:-1,1:-1]>=4)
            if len(t)==0:break
            ii=t[:,0]+1;jj=t[:,1]+1;s+=len(t)
            np.add.at(z,(ii,jj),-4);np.add.at(z,(ii+1,jj),1);np.add.at(z,(ii-1,jj),1);np.add.at(z,(ii,jj+1),1);np.add.at(z,(ii,jj-1),1)
            z[0,:]=0;z[-1,:]=0;z[:,0]=0;z[:,-1]=0
        if g>=burn:sizes.append(s)
    return np.array(sizes),z[1:-1,1:-1]
fig,ax=plt.subplots(1,2,figsize=(7.2,3))
for L,c,ls in [(16,'r','--'),(32,'k','-')]:
    s,z=sandpile(L,60000 if L==16 else 80000,10000);s=s[s>0];print(L,len(s),'mean height',z.mean(),'max size',s.max(),flush=True)
    b=np.unique(np.round(np.logspace(0,np.log10(s.max()),22)).astype(int));h,e=np.histogram(s,bins=b,density=True);cen=np.sqrt(e[1:]*e[:-1])
    m=h>0;ax[1].loglog(cen[m],h[m],c+ls+'o',ms=3,label=f'$L={L}$')
    if L==32:
        sel=(cen>3)&(cen<150)&m;p=np.polyfit(np.log(cen[sel]),np.log(h[sel]),1);print('slope',p[0]);xx=np.array([3,150]);ax[1].loglog(xx,np.exp(p[1])*xx**p[0],'b:',label='slope %.2f'%p[0])
ax[1].set_xlabel('avalanche size $s$ (topplings)');ax[1].set_ylabel('probability density $P(s)$');ax[1].legend()
im=ax[0].imshow(z,cmap='gray_r',origin='lower');ax[0].set_xlabel('$i$');ax[0].set_ylabel('$j$');plt.colorbar(im,ax=ax[0],label='grains per site')
fig.tight_layout();fs.save(fig,'ch23_note_soc',source_data=['simulation fig_nb4_soc.py'],params=dict(rule='BTW threshold 4'))
