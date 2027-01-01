import numpy as np
def EN(L,e):
    pbar=L.sum(1);Pi=np.where(pbar[:,None]>0,L/np.maximum(pbar[:,None],1e-15),0);p=pbar.copy()
    for _ in range(5000):
        pn=np.minimum(pbar,Pi.T@p+e)
        if np.abs(pn-p).max()<1e-14:break
        p=pn
    return p,pbar
n=10;d=0.5
def net(kind,w=1.0):
    L=np.zeros((n+1,n+1))
    for i in range(n):
        L[i,n]=d
        if kind=='ring':L[i,(i+1)%n]=w
        elif kind=='complete':
            for j in range(n):
                if j!=i:L[i,j]=w/(n-1)
        elif kind=='pairs':  # disconnected pairs
            L[i,i^1]=w
    return L
for e0 in (0.6,0.9):
  print('baseline external assets',e0)
  for s in (0.1,0.3,0.6,0.9):
    ee=np.zeros(n+1);ee[:n]=e0;ee[0]=max(e0-s,0)
    row=[]
    for k in ('ring','complete','pairs'):
        p,pb=EN(net(k),ee);dflt=int((p[:n]<pb[:n]-1e-9).sum());row.append((k,dflt,round(float((pb-p)[:n].sum()),3)))
    print(' shock',s,row)
print('multi-bank shock, e0=0.6, shocked banks lose all external assets')
for k in (1,2,3,5,8):
    ee=np.zeros(n+1);ee[:n]=0.6;ee[:k]=0.0;row=[]
    for kind in ('ring','complete','pairs'):
        p,pb=EN(net(kind),ee);row.append((kind,int((p[:n]<pb[:n]-1e-9).sum()),round(float((pb-p)[:n].sum()),3)))
    print(k,row)
