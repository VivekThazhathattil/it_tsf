"""Figure for ch10 (batch c2b): Lorenz realisations vs statistics. Prints numbers quoted in notes/onenote/c2b.tex."""
import sys,os;sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np,figstyle as fs,matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
sg,bb=10.,8/3
lor=lambda t,s,r=28.:[sg*(s[1]-s[0]),s[0]*(r-s[2])-s[1],s[0]*s[1]-bb*s[2]]
# ---------- ch10 Lorenz statistics vs parameter (analogy for boundary conditions)
def run(r,s,T=4000):
    sol=solve_ivp(lambda t,y:lor(t,y,r),(0,T),s,t_eval=np.arange(200,T,0.02),rtol=1e-9,atol=1e-11);return sol.y
y1=run(28.,[1,1,1.]);y2=run(28.,[1+1e-8,1,1.]);y3=run(28.28,[1,1,1.])
print('Lorenz mean z: r=28',y1[2].mean(),' r=28,IC+1e-8',y2[2].mean(),' r=28.28',y3[2].mean(),'; rms z',y1[2].std(),y2[2].std(),y3[2].std())
n=min(len(y1[0]),len(y2[0]));print('instantaneous difference at end of record',abs(y1[2][n-1]-y2[2][n-1]),'  corr time check max|dz| over last 1000:',np.abs(y1[2][n-1000:n]-y2[2][n-1000:n]).max())
fig,(a,b)=plt.subplots(1,2,figsize=(7.6,3.2))
m=(1000,2500);a.plot(np.arange(m[0],m[1])*0.02,y1[2][m[0]:m[1]],'k',label='$r=28$');a.plot(np.arange(m[0],m[1])*0.02,y2[2][m[0]:m[1]],'r--',label='$r=28$, initial state $+10^{-8}$')
a.set_xlabel('time (Lorenz units, after transient)');a.set_ylabel('$z$');a.set_ylim(0,62);a.legend(fontsize=7,loc='upper left',ncol=2)
bins=np.linspace(0,50,60)
for y,ls,col,l in ((y1,'-','k','$r=28$'),(y2,'--','r','$r=28$, initial state $+10^{-8}$'),(y3,'-.','b','$r=28.28$ (+1 \\%)')):
    h,e=np.histogram(y[2],bins,density=True);b.plot(0.5*(e[1:]+e[:-1]),h,color=col,ls=ls,label=l)
b.set_xlabel('$z$');b.set_ylabel('probability density');b.legend(fontsize=7,loc='lower center')
fig.tight_layout();fs.save(fig,'ch10_c2b_lorenzpdf',params=dict(r=[28,28.28],T=4000))
