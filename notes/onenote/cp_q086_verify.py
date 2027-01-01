import numpy as np, sympy as sp
# Q1757 identity 2 s_ij s_ij - d_j u_i d_j u_i = d_i d_j (u_i u_j) for div-free u
x,y=sp.symbols('x y'); psi=sp.sin(x)*sp.cos(2*y)+x*y**2*sp.exp(-x)
u=[sp.diff(psi,y),-sp.diff(psi,x)]; X=[x,y]
g=lambda i,j: sp.diff(u[i],X[j])
lhs=sum((g(i,j)+g(j,i))**2/2 for i in range(2) for j in range(2))-sum(g(i,j)**2 for i in range(2) for j in range(2))
rhs=sum(sp.diff(u[i]*u[j],X[i],X[j]) for i in range(2) for j in range(2))
print('identity residual',sp.simplify(lhs-rhs))
nu=1.5e-5; dudx=50; eps=15*nu*dudx**2; print('eps',eps,'dT/dt',eps/1005)
# Q1760 production peak in channel: P+=g(1-g) max
g=np.linspace(0,1,10001); print('P+max',(g*(1-g)).max(),'at g',g[(g*(1-g)).argmax()]); print('log P+ at y+=100',1/(0.41*100))
n=1.3; print('L exponent',1-n/2,'eps t/k',n)
# Q1747
print('nut/nu at y+=100',0.41*100)
# Q1762
print('LO',(1e-8/0.01**3)**0.5)
# Q1752 Boussinesq simple shear, Sk/eps=3, Cmu=.09
print('b12',-0.09*3/2, 'measured -uv/k=0.3 -> b12',-0.15)
# Q1749 toy POD/DMD
nx,nt,dt=128,400,0.05; xx=np.linspace(0,2*np.pi,nx,endpoint=False); t=np.arange(nt)*dt
sig,om,k=-0.1,2.0,3
Ub=1+0.5*np.sin(xx)
F=np.exp(sig*t)[None,:]*np.cos(k*xx[:,None]-om*t[None,:])
U=Ub[:,None]+F; mean=U.mean(1,keepdims=True); Fl=U-mean
s=np.linalg.svd(Fl,compute_uv=False); print('sv',s[:4]/s[0])
X1,X2=U[:,:-1],U[:,1:]
Uu,S,Vh=np.linalg.svd(X1,full_matrices=False); r=4
A=Uu[:,:r].conj().T@X2@Vh[:r].conj().T/S[:r]
lam=np.linalg.eigvals(A); w=np.log(lam)/dt; print('DMD',np.sort_complex(np.round(w,4)))
