"""Orr-Sommerfeld, plane Poiseuille Re=1e4, alpha=1: Chebyshev collocation vs 2nd-order finite differences (sparse shift-invert)."""
import numpy as np, scipy.linalg as sl, scipy.sparse as sp, scipy.sparse.linalg as sla, time, matplotlib.pyplot as plt, figstyle as fs
al,Re=1.0,1e4
def cheb(N):
    x=np.cos(np.pi*np.arange(N+1)/N); c=np.hstack([2,np.ones(N-1),2])*(-1)**np.arange(N+1)
    X=np.tile(x,(N+1,1)).T; dX=X-X.T; D=np.outer(c,1/c)/(dX+np.eye(N+1)); D-=np.diag(D.sum(1)); return D,x
def c_cheb(N):
    D,y=cheb(N); D2=D@D; D4=D2@D2; I=np.eye(N+1); U=1-y**2
    L=D2-al**2*I; A=(np.diag(U)@L-np.diag(-2*np.ones(N+1))-(D4-2*al**2*D2+al**4*I)/(1j*al*Re)).astype(complex); B=L.astype(complex)
    for r,row in ((0,I[0]),(N,I[N]),(1,D[0]),(N-1,D[N])): A[r]=row; B[r]=0
    w,v=sl.eig(A,B); w=w[np.isfinite(w)&(abs(w)<3)]; return w[np.argmax(w.imag)]
def c_fd(M):  # M interior points, h=2/(M+1); phi'=0 imposed by ghost value phi_{-1}=phi_1; dense QZ
    h=2/(M+1); y=-1+h*np.arange(1,M+1); e=np.ones(M)
    D2=(np.diag(-2*e)+np.diag(e[:-1],1)+np.diag(e[:-1],-1))/h**2
    D4=(np.diag(6*e)+np.diag(-4*e[:-1],1)+np.diag(-4*e[:-1],-1)+np.diag(e[:-2],2)+np.diag(e[:-2],-2)); D4[0,0]=7; D4[-1,-1]=7; D4/=h**4
    I=np.eye(M); L=D2-al**2*I; A=np.diag(1-y**2)@L+2*I-(D4-2*al**2*D2+al**4*I)/(1j*al*Re)
    w=sl.eig(A,L,right=False); w=w[np.isfinite(w)&(abs(w)<3)]; return w[np.argmax(w.imag)]
if __name__=='__main__':
    ref=c_cheb(140); print('ref',ref,'check 100',c_cheb(100))
    Ns=[24,32,48,64,96]; ec=[];tc=[]
    for N in Ns:
        t0=time.time(); c=c_cheb(N); tc.append(time.time()-t0); ec.append(abs(c-ref)); print('cheb',N,c,abs(c-ref),tc[-1])
    Ms=[50,100,200,400,800,1200]; ef=[];tf=[]
    for M in Ms:
        t0=time.time(); c=c_fd(M); tf.append(time.time()-t0); ef.append(abs(c-ref)); print('fd',M,c,abs(c-ref),tf[-1])
    p=np.polyfit(np.log(Ms[:4]),np.log(ef[:4]),1)[0]; print('FD slope',p)
    fig,ax=plt.subplots(figsize=(5.2,3.4))
    ax.loglog(Ns,ec,'ko-',label='Chebyshev collocation'); ax.loglog(Ms,ef,'rs--',label='second-order finite differences')
    ax.loglog([100,800],[ef[1]/3,ef[1]/3/64],color='grey',lw=.8,ls=':'); ax.text(400,1.2e-5,r'$\propto N^{-2}$',color='0.4')
    ax.set_xlabel(r'number of grid points $N$'); ax.set_ylabel(r'$|c-c_{\rm ref}|$ (error in the eigenvalue)'); ax.legend(loc='lower left')
    fig.tight_layout(); fs.save(fig,'ch27_more4_methods',params=dict(alpha=al,Re=Re,ref=str(ref)))
