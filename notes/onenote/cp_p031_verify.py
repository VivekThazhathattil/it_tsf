import numpy as np
from scipy.integrate import solve_bvp, quad
from scipy.special import erf
np.set_printoptions(precision=5,suppress=True)
# P685
print('--P685')
g=lambda x:x**-2+np.cos(np.log(x))
I=lambda x:quad(lambda s:np.cos(s)/g(s),1,x)[0]
print('I(pi/2),I(2)',I(np.pi/2),I(2))
for eps in [0.05,0.02,0.01]:
    x=np.linspace(1,2,2001)
    fun=lambda x,Y:np.vstack([Y[1],-(np.cos(x)*Y[1]+np.sin(x)*Y[0])/(eps*g(x))])
    bc=lambda a,b:np.array([a[0],b[0]-np.cos(2)])
    s=solve_bvp(fun,bc,x,np.vstack([np.cos(x)-np.cos(1)*(x<1.5),-np.sin(x)]),tol=1e-9,max_nodes=500000)
    xx=np.linspace(1,2,2001)
    comp=np.cos(xx)-np.cos(1)*np.exp(-np.array([I(t) for t in xx[::1]])/eps) if eps==0.01 else np.cos(xx)-np.cos(1)*np.exp(-np.cos(1)*(xx-1)/(2*eps))
    print(eps,s.status,'maxerr',np.abs(s.sol(xx)[0]-comp).max(),'err outside layer',np.abs(s.sol(xx)[0]-comp)[xx>1.3].max())
# P686/687 : f'''+f f''/2=0
print('--P686')
for e in [0.1,0.2]:
    for f0 in [0.0,0.3,-0.3]:
        L=14
        eta=np.linspace(-L,L,2001)
        fun=lambda t,Y:np.vstack([Y[1],Y[2],-0.5*Y[0]*Y[2]])
        bc=lambda a,b:np.array([a[1]-(1-e),b[1]-(1+e),(a[0]+b[0])*0+ (0)]) 
        # impose f(0)=f0 through a 4th unknown: use two-domain
        eta_p=np.linspace(0,L,1001);eta_m=np.linspace(-L,0,1001)
        # variables: on [0,L]: f,f',f'' ; on [-L,0] mapped s=-t
        def F(t,Y):
            # Y: [f+,f'+,f''+, f-,f'-,f''-] with t in[0,L], minus branch uses s=-eta: d/dt of f(-t)
            fp=Y[0];fm=Y[3]
            return np.vstack([Y[1],Y[2],-0.5*fp*Y[2],-Y[4],Y[5],0.5*fm*Y[5]*(-1)*(-1)*(-1)*(-1)])
        # simpler: use single domain with f(0)=f0 by shooting in f''(0)
        from scipy.optimize import fsolve
        from scipy.integrate import solve_ivp
        def sh(p):
            fpp0,fp0=p
            r=lambda t,y:[y[1],y[2],-0.5*y[0]*y[2]]
            a=solve_ivp(r,[0,L],[f0,fp0,fpp0],rtol=1e-10,atol=1e-12)
            b=solve_ivp(r,[0,-L],[f0,fp0,fpp0],rtol=1e-10,atol=1e-12)
            return [a.y[1,-1]-(1+e),b.y[1,-1]-(1-e)]
        sol=fsolve(sh,[e/np.sqrt(np.pi),1.0])
        print('eps',e,'f(0)=',f0,'f\'(0),f\'\'(0)',sol[1],sol[0],'resid',sh(sol),'lin pred f\'\'(0)',e/np.sqrt(np.pi))
