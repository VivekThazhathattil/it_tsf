"""Round-3 figures for chapter 17: SW table exam, wall-pressure array, PIV field, SW pitfall, scalar quantiser + SW vs Wyner-Ziv."""
import numpy as np, itertools, figstyle as fs
from figstyle import plt, LS
from scipy.stats import norm
H=lambda p:-(p[p>0]*np.log2(p[p>0])).sum()
# A: SW table
P=np.array([[.30,.05,.00],[.05,.25,.05],[.00,.05,.25]])
px,py=P.sum(1),P.sum(0); HXY=H(P.ravel()); HX,HY=H(px),H(py)
print('A: px',px,'py',py,'HX',HX,'HY',HY,'HXY',HXY,'HX|Y',HXY-HY,'HY|X',HXY-HX,'I',HX+HY-HXY)
fig,ax=plt.subplots(figsize=(4.8,3.8))
c1,c2=HXY-HY,HXY-HX
ax.fill([HX,HX,HXY-c2*0-c2,c1,HXY-0,HX+0][:0] or [c1,HX,HX,HXY-HX,c2+0][:0] or [0],[0]) if False else None
poly=[(HXY-HX+0,HX)] 
# region corners: (H(X|Y),H(Y)) , (H(X), H(Y|X)); region extends to infinity
Rmax=2.0
poly=[(c1,Rmax),(c1,HY),(HX,c2),(Rmax,c2),(Rmax,Rmax)]
ax.fill(*zip(*poly),color='0.9'); ax.plot(*zip(*poly[:4]),'k-')
ax.plot([0,HXY],[HXY,0],'r--',lw=1)
ax.plot(c1,HY,'ko'); ax.plot(HX,c2,'ko'); ax.plot(HX,HY,'bs'); ax.plot(1.2,1.3,'g^'); ax.plot(1.0,1.0,'rx',ms=7)
ax.set_xlim(0,Rmax); ax.set_ylim(0,Rmax); ax.set_xlabel('$R_1$ (bit per sample)'); ax.set_ylabel('$R_2$ (bit per sample)')
fs.save(fig,'ch17_more3_swexam',params={})
# B: Gaussian chain of sensors
two=lambda x:0.5*np.log2(2*np.pi*np.e)
q=0.25; h0=two(1)-np.log2(q)
print('B: independent bits',h0)
for r in [0.25,0.5,1,2]:
    rho=np.exp(-r); print(' D/L',r,'rho',rho,'bits per later sensor',h0+0.5*np.log2(1-rho**2),'saving frac',-0.5*np.log2(1-rho**2)/h0)
M=16; 
def tot(r):
    rho=np.exp(-r); return h0+(M-1)*max(h0+0.5*np.log2(1-rho**2),0)
for r in [0.25,0.5,1,2]: print(' total M=16',r,tot(r),'indep',M*h0,'ratio',tot(r)/(M*h0))
# exact two sensor check (discretised bivariate normal)
def exact_cond(rho,q):
    g=np.arange(-6,6+q/2,q); X,Y=np.meshgrid(g,g,indexing='ij')
    pdf=np.exp(-(X**2-2*rho*X*Y+Y**2)/(2*(1-rho**2)))/(2*np.pi*np.sqrt(1-rho**2)); p=pdf*q*q; p/=p.sum()
    return H(p.ravel())-H(p.sum(0))
rs=np.linspace(0.05,3,60); hi=[];ex=[]
for r in rs:
    rho=np.exp(-r); hi.append(h0+0.5*np.log2(1-rho**2)); ex.append(exact_cond(rho,q))
print(' exact check r=0.5',exact_cond(np.exp(-.5),q),'formula',h0+0.5*np.log2(1-np.exp(-1)))
# subset feasibility, M=8 sensors equal rate: Gaussian high-res
Mx=8; r=0.5; idx=np.arange(Mx); Sg=np.exp(-r*np.abs(idx[:,None]-idx[None,:]))
def Hcond(S):
    S=list(S); Sc=[i for i in range(Mx) if i not in S]
    if not Sc: return Mx*0+0.5*np.log2((2*np.pi*np.e)**len(S)*np.linalg.det(Sg[np.ix_(S,S)]))-len(S)*np.log2(q)
    A=Sg[np.ix_(S,S)]-Sg[np.ix_(S,Sc)]@np.linalg.solve(Sg[np.ix_(Sc,Sc)],Sg[np.ix_(Sc,S)])
    return 0.5*np.log2((2*np.pi*np.e)**len(S)*np.linalg.det(A))-len(S)*np.log2(q)
Hall=Hcond(range(Mx)); Req=Hall/Mx; worst=1e9
for k in range(1,Mx):
    for S in itertools.combinations(range(Mx),k): worst=min(worst,k*Req-Hcond(S))
print(' M=8 Hall',Hall,'equal rate',Req,'min slack',worst,'single-sensor constraint (mid)',Hcond([3]),'(end)',Hcond([0]))
fig,ax=plt.subplots(figsize=(4.8,3.6))
ax.plot(rs,hi,'k-',label='high-resolution formula'); ax.plot(rs[::3],np.array(ex)[::3],'ro',ms=4,label='exact, discretised pair')
ax.axhline(h0,color='b',ls='--',label='independent coding'); ax.axhline(0,color='0.5',lw=.6)
ax.set_xlabel('sensor spacing / correlation length $\\Delta/L$'); ax.set_ylabel('bits per sensor sample'); ax.legend(frameon=False,fontsize=8,loc='lower right')
ax.set_ylim(0,4.4)
fs.save(fig,'ch17_more3_array',params=dict(q=q))
# C: PIV field conditional variance
sn=0.05; ss=0.95; q2=0.2; hh=two(1)-np.log2(q2)
def condvar(Lh):
    pts=[(0,0),(-1,0),(-1,-1),(0,-1),(1,-1)]  # target, W, NW, N, NE
    P_=np.array(pts,float); D=np.sqrt(((P_[:,None]-P_[None])**2).sum(-1)); Cv=ss*np.exp(-D/Lh)+sn*np.eye(5)
    return Cv[0,0]-Cv[0,1:]@np.linalg.solve(Cv[1:,1:],Cv[1:,0])
print('C: indep bits',hh)
Ls=np.array([0.5,1,2,4,8]); res=[]
for Lh in Ls:
    cv=condvar(Lh); b=0.5*np.log2(2*np.pi*np.e*cv)-np.log2(q2); res.append(b); print(' L/h',Lh,'condvar',cv,'sd',np.sqrt(cv),'bits',b,'saving',1-b/hh)
Lf=np.linspace(0.3,10,50); bf=[0.5*np.log2(2*np.pi*np.e*condvar(l))-np.log2(q2) for l in Lf]
fig,ax=plt.subplots(figsize=(4.8,3.6)); ax.plot(Lf,bf,'k-',label='4 causal neighbours'); ax.axhline(hh,color='b',ls='--',label='independent coding')
ax.axhline(0.5*np.log2(2*np.pi*np.e*sn)-np.log2(q2),color='r',ls=':',label='noise floor')
ax.set_xlabel('correlation length / vector spacing $L/h$'); ax.set_ylabel('bits per vector component'); ax.legend(frameon=False,fontsize=8); ax.set_ylim(0,hh+0.6)
fs.save(fig,'ch17_more3_piv',params=dict(noise=sn,q=q2))
# D: pitfall: both at conditional entropy
p=0.11; hb=-(p*np.log2(p)+(1-p)*np.log2(1-p)); print('D: h(0.11)',hb,'HXY',1+hb)
fig,ax=plt.subplots(figsize=(4.4,3.6)); Rm=1.5
poly=[(hb,Rm),(hb,1),(1,hb),(Rm,hb),(Rm,Rm)]; ax.fill(*zip(*poly),color='0.9'); ax.plot(*zip(*poly[:4]),'k-')
ax.plot([hb,1],[1,hb],'k-'); ax.plot([0,1+hb],[1+hb,0],'r--',lw=1); ax.plot(hb,hb,'bs'); ax.plot(hb,1,'ko'); ax.plot(1,hb,'ko')
ax.annotate('',xy=(hb,hb),xytext=(0.72,0.72),arrowprops=dict(arrowstyle='<-',color='b',lw=.8))
ax.set_xlim(0,Rm); ax.set_ylim(0,Rm); ax.set_xlabel('$R_1$ (bit per sample)'); ax.set_ylabel('$R_2$ (bit per sample)')
fs.save(fig,'ch17_more3_pitfall',params=dict(p=p))
# E: scalar quantiser + ideal SW vs WZ limit
rho=0.9; sc2=1-rho**2; sc=np.sqrt(sc2)
yg,wg=np.polynomial.hermite_e.hermegauss(80); wg=wg/wg.sum()
def rd(delta):
    k=np.arange(-int(8/delta)-2,int(8/delta)+3); lo=(k-.5)*delta; hi_=(k+.5)*delta
    Rt=0;Dt=0
    for y,w in zip(yg,wg):
        m=rho*y; a=(lo-m)/sc; b=(hi_-m)/sc
        pk=norm.cdf(b)-norm.cdf(a); ok=pk>1e-14; a,b,pk=a[ok],b[ok],pk[ok]
        ph=lambda z:norm.pdf(z)
        mean=(ph(a)-ph(b))/pk  # E[z| a<z<b]
        var=1+(np.where(np.isfinite(a),a*ph(a),0)-np.where(np.isfinite(b),b*ph(b),0))/pk-mean**2
        Rt+=w*(-(pk*np.log2(pk)).sum()); Dt+=w*(pk*var*sc2).sum()
    return Rt,Dt
ds=np.logspace(-1.7,0.9,40); out=np.array([rd(d) for d in ds]); Rr,Dd=out[:,0],out[:,1]
Rwz=np.maximum(0.5*np.log2(sc2/Dd),0)
gap=Rr-Rwz
print('E: gap at smallest delta',gap[0],'(theory',0.5*np.log2(np.pi*np.e/6),')')
for i in [0,10,20,25,30,35,39]: print(' delta',ds[i],'D',Dd[i],'R_SW',Rr[i],'R_WZ',Rwz[i],'gap',gap[i])
fig,axs=plt.subplots(1,2,figsize=(7.4,3.4))
axs[0].plot(Rr,10*np.log10(1/Dd),'r--',label='scalar quantiser + ideal SW'); axs[0].plot(Rwz,10*np.log10(1/Dd),'k-',label='Wyner–Ziv limit')
axs[0].set_xlabel('rate (bit per sample)'); axs[0].set_ylabel('$10\\log_{10}(\\sigma_X^2/D)$ (dB)'); axs[0].legend(frameon=False,fontsize=8); axs[0].set_xlim(0,5)
axs[0].set_ylim(0,40)
axs[1].plot(Rwz,gap,'b-.'); axs[1].axhline(0.5*np.log2(np.pi*np.e/6),color='k',ls=':'); axs[1].set_xlabel('Wyner–Ziv rate (bit)'); axs[1].set_ylabel('excess rate (bit)'); axs[1].set_xlim(0,5); axs[1].set_ylim(0,0.3)
fig.tight_layout(); fs.save(fig,'ch17_more3_wzscalar',params=dict(rho=rho))
