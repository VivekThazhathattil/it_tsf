import numpy as np
from scipy import stats
def psi(ref,cur,bins=10,eps=1e-4):
    q=np.quantile(ref,np.linspace(0,1,bins+1)); q[0]=-np.inf; q[-1]=np.inf
    a=np.histogram(ref,q)[0]/len(ref); b=np.histogram(cur,q)[0]/len(cur); a=np.clip(a,eps,None); b=np.clip(b,eps,None)
    return np.sum((b-a)*np.log(b/a))
