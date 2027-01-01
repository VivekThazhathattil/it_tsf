import numpy as np
a,b=7.,0.1; f=lambda X:np.sin(X[:,0])+a*np.sin(X[:,1])**2+b*X[:,2]**4*np.sin(X[:,0])
V=a**2/8+b*np.pi**4/5+b**2*np.pi**8/18+0.5; D1=b*np.pi**4/5+b**2*np.pi**8/50+0.5; D2=a**2/8; D13=8*b**2*np.pi**8/225
S1=np.array([D1,D2,0])/V; ST=np.array([D1+D13,D2,D13])/V; print('exact: V=%.4f  S1=%s  ST=%s'%(V,np.round(S1,4),np.round(ST,4)))
def sobol(N,rng):
    A=rng.uniform(-np.pi,np.pi,(N,3)); B=rng.uniform(-np.pi,np.pi,(N,3)); fA,fB=f(A),f(B); v=np.var(np.r_[fA,fB]); s1=[];st=[]
    for i in range(3):
        AB=A.copy(); AB[:,i]=B[:,i]; fAB=f(AB); s1.append(np.mean(fB*(fAB-fA))/v); st.append(0.5*np.mean((fA-fAB)**2)/v)
    return np.array(s1),np.array(st)
rng=np.random.default_rng(0)
for N in (100,1000,10000,100000):
    R=[sobol(N,rng) for _ in range(30)]; s1=np.array([r[0] for r in R]); st=np.array([r[1] for r in R])
    print(' N=%6d (cost N(d+2)=%d runs): S1 %s +- %s  ST %s +- %s'%(N,N*5,np.round(s1.mean(0),3),np.round(s1.std(0),3),np.round(st.mean(0),3),np.round(st.std(0),3)))
# Morris elementary effects, r=20 trajectories, 4 levels
def morris(r,rng,p=4):
    delta=p/(2*(p-1)); mu=np.zeros(3); mus=np.zeros(3); sd=np.zeros(3); EE=[[] for _ in range(3)]
    for _ in range(r):
        x=rng.integers(0,p//2,3)/(p-1); perm=rng.permutation(3); X=(x*2*np.pi-np.pi); fx=f(X[None])[0]
        for i in perm:
            x2=x.copy(); x2[i]+=delta if x[i]+delta<=1 else -delta; X2=x2*2*np.pi-np.pi; f2=f(X2[None])[0]; EE[i].append((f2-fx)/((x2[i]-x[i])*2*np.pi)); x=x2; fx=f2
    return [np.mean(np.abs(e)) for e in EE],[np.std(e) for e in EE]
m,s=morris(20,np.random.default_rng(1)); print('Morris (20 trajectories, 80 runs): mu* =',np.round(m,2),' sigma =',np.round(s,2))
# local derivative at the centre (0,0,0) and its uselessness
g=lambda X,i,e=1e-6: (f(X+e*np.eye(3)[i])-f(X-e*np.eye(3)[i]))/(2*e); X0=np.zeros((1,3)); print('local derivatives at the centre of the box:',[round(float(g(X0,i)[0]),3) for i in range(3)])
