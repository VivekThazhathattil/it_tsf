import numpy as np, sympy as sp
from scipy.special import erfinv
from scipy.optimize import brentq
# P71 table: axes angle of Reynolds stress for correlation rho, ratio r=v'/u'
print('P71')
for rho in (0.3,0.4,0.5):
    rc=brentq(lambda r:2*rho*r/(1-r*r)-np.sqrt(3),0.01,0.99); print(' rho',rho,'critical r',round(rc,3))
for rho,r in ((0.45,0.75),(0.45,0.8),(0.4,0.8)):
    print(' ',rho,r,np.degrees(0.5*np.arctan(2*rho*r/(1-r*r))))
# P75
S=0.094; print('P75',S,'u2_0/U0^2 for -0.014:',0.014/(2*S),'uv term',S+0.014)
# P88
a=np.sqrt(2)-1; eta=np.linspace(0,3,300001); fp=4*a*eta/(1+a*eta**2)**3
print('P88',fp.max(),25/54*np.sqrt(np.sqrt(50)-5),eta[fp.argmax()],(np.sqrt(50)-5)**-.5)
# P85 / P80 random checks
rng=np.random.default_rng(1)
for _ in range(2000):
    A=rng.normal(size=(3,3));R=rng.normal(size=(3,3));R=R@R.T;k=R.trace()/2
    Sm=(A+A.T)/2;Om=(A-A.T)/2;P=-(R*A.T).sum()  # R_ij dU_i/dx_j with A_ij=dU_i/dx_j
    Sl=np.abs(np.linalg.eigvalsh(Sm)).max();assert abs(P)<=2*k*Sl+1e-12
    assert np.isclose(2*(Sm*Sm).sum(),(A*A).sum()+(A*A.T).sum());assert np.isclose(2*(Om*Om).sum(),(A*A).sum()-(A*A.T).sum())
    assert abs(R[0,1])<=k
print('P85,P80,P77 ok')
# P86
g=1.4
print('P86',(g-1)/8,(g-1)/4,300*(g-1)/8)
# P92
al,be,ga=sp.symbols('al be ga');sol=sp.solve([3*al+be+ga,al+be+3*ga],[al,ga]);print('P92',sol)
d=lambda i,j:1 if i==j else 0
T=lambda i,j,k,l:-be/4*d(i,j)*d(k,l)+be*d(i,k)*d(j,l)-be/4*d(i,l)*d(j,k)
print(' 11:',T(0,0,0,0),' 21:',T(0,1,0,1),' 12 21:',T(0,0,1,1),T(0,1,1,0),' eps/nu:',sp.simplify(sum(T(i,j,i,j) for i in range(3) for j in range(3))))
print(' contraction i=j:',[sp.simplify(sum(T(i,i,k,l) for i in range(3))) for k,l in ((0,0),(0,1))],' j=k:',[sp.simplify(sum(T(i,j,j,l) for j in range(3))) for i,l in ((0,0),(0,1))])
# P96
for I0,lab in ((0.24,'quoted'),(0.3902/np.sqrt(2*np.pi),'erf sigma')):
    d_=0.09/1.5; print('P96',lab,I0,np.degrees(0.5*d_*I0))
# P97/P98/P101
sg=1/(2*np.sqrt(2)*erfinv(0.8));print('P97 sigma',sg,sg/np.sqrt(2*np.pi),'P101 alpha',np.log(2))
from scipy.integrate import quad
from scipy.special import erf
f=lambda x:0.5*erf(x/(sg*np.sqrt(2)));print(' check I0',quad(lambda x:0.5-f(x),0,np.inf)[0],' f(0.5)',f(.5))
# P76: g = S f F/xi satisfies (xi g)' = S(xi f^2+F f') for Gaussian f
x,Sx=sp.symbols('x S',positive=True);ff=sp.exp(-sp.log(2)*x**2);F=sp.integrate(x*ff,(x,0,x))
print('P76',sp.simplify(sp.diff(Sx*ff*F,x)-Sx*(x*ff**2+F*sp.diff(ff,x))))
# P103: f=exp(-xi^2 ln2), g=-S f xi, g=nu f' -> S=2 ln2 nu
nu=sp.symbols('nu',positive=True);fe=sp.exp(-sp.log(2)*x**2);print('P103',sp.simplify(sp.diff(fe,x)*nu/(-Sx*fe*x)))
# P79/P81 identity check: random polynomial incompressible field via curl of vector potential
X=sp.symbols('x1:4');c=lambda: sum(int(rng.integers(-2,3))*m for m in (X[0]*X[1],X[1]*X[2]**2,X[0]**2*X[2],X[0]*X[1]*X[2],X[2],X[0]**3))
Ap=[c(),c(),c()];U=[sp.diff(Ap[2],X[1])-sp.diff(Ap[1],X[2]),sp.diff(Ap[0],X[2])-sp.diff(Ap[2],X[0]),sp.diff(Ap[1],X[0])-sp.diff(Ap[0],X[1])]
E=sum(u*u for u in U)/2;lap=lambda q:sum(sp.diff(q,xx,2) for xx in X)
lhs=sum(U[i]*lap(U[i]) for i in range(3));rhs=lap(E)-sum(sp.diff(U[i],X[j])**2 for i in range(3) for j in range(3))
print('P79 identity',sp.expand(lhs-rhs));
Sm=lambda i,j:(sp.diff(U[i],X[j])+sp.diff(U[j],X[i]))/2
T1=sum(sp.diff(2*sum(U[j]*Sm(i,j) for j in range(3)),X[i]) for i in range(3))  # div(2U_jS_ij)
T2=lap(E)+sum(sp.diff(U[i],X[j])*sp.diff(U[j],X[i]) for i in range(3) for j in range(3))
print('P81 identity',sp.expand(T1-T2))
