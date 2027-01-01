import numpy as np
rng=np.random.default_rng(1)
# Q645 vector Gaussian
S=np.array([[2,.5,.3],[.5,1,.4],[.3,.4,1.5]]);SX=S[:2,:2];SY=S[2:,2:]
I=.5*np.log(np.linalg.det(SX)*np.linalg.det(SY)/np.linalg.det(S));print('I nats',I)
SXY=S[:2,2:];c=SX-SXY@np.linalg.inv(SY)@SXY.T;print('cond form',.5*np.log(np.linalg.det(SX)/np.linalg.det(c)))
A=np.array([[3,1],[0,2.]]);B=np.array([[5.]]);T=np.block([[A,np.zeros((2,1))],[np.zeros((1,2)),B]]);S2=T@S@T.T
print('after',.5*np.log(np.linalg.det(S2[:2,:2])*np.linalg.det(S2[2:,2:])/np.linalg.det(S2)))
# Q649 XOR TC
H=lambda p:-sum(x*np.log2(x) for x in p if x>0)
print('TC xor',3*1-H([.25]*4))
# Q647 dcor for Y=X^2
n=2000;x=rng.standard_normal(n);y=x**2
def dc(a,b):
    A=np.abs(a[:,None]-a[None]);B=np.abs(b[:,None]-b[None])
    A=A-A.mean(0)-A.mean(1)[:,None]+A.mean();B=B-B.mean(0)-B.mean(1)[:,None]+B.mean()
    return np.sqrt((A*B).mean()/np.sqrt((A*A).mean()*(B*B).mean()))
print('corr',np.corrcoef(x,y)[0,1],'dcor',dc(x,y),'dcor indep',dc(x,rng.standard_normal(n)))
