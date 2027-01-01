import numpy as np
from compress import *
rng=np.random.default_rng(0); Xtr,Xte,ytr,yte=data()
net=Net([64,128,64,10],rng); net.train(Xtr,ytr,rng,epochs=40); print('fp32 acc',net.acc(Xte,yte),'params',sum(w.size+b.size for w,b in zip(net.W,net.b)))
print('--- quant per-tensor weights, bits')
for bits in (8,6,4,3,2):
    Wq=[quant_sym(w,bits)[0] for w in net.W]; Wc=[quant_sym(w,bits,axis=0)[0] for w in net.W]
    err=np.mean([np.sqrt(np.mean((a-b)**2)) for a,b in zip(Wq,net.W)])
    print(bits,'per-tensor acc %.4f per-channel acc %.4f rms err %.4f'%(net.acc(Xte,yte,Wq),net.acc(Xte,yte,Wc),err))
w=rng.standard_normal(10**5); q,_,s=quant_sym(w,8); print('theory rms s/sqrt12',s/np.sqrt(12),'meas',np.sqrt(np.mean((q-w)**2)),'scale',s)
for bits in (8,6,4): 
    q,_,s=quant_sym(w,bits); sig=np.sqrt(np.mean((q-w)**2)); print(bits,'SQNR dB',10*np.log10(1/sig**2),'6.02b-ish',6.02*bits)
# outlier
Wo=[w.copy() for w in net.W]; Wo[1][0,0]=15*np.abs(net.W[1]).max()
print('outlier w=%.2f (x15 max) per-tensor int8 acc'%Wo[1][0,0],net.acc(Xte,yte,[quant_sym(w,8)[0] for w in Wo]),'per-tensor int4',net.acc(Xte,yte,[quant_sym(w,4)[0] for w in Wo]),'per-channel int4',net.acc(Xte,yte,[quant_sym(w,4,axis=0)[0] for w in Wo]),'fp acc with outlier',net.acc(Xte,yte,Wo))
# int8 matmul exact accumulate in int32
x=rng.standard_normal((4,64)); _,xq,sx=quant_sym(x,8); _,wq,sw=quant_sym(net.W[0],8); out=(xq.astype(np.int32)@wq.astype(np.int32))*sx*sw; print('int8 matmul rel err',np.linalg.norm(out-x@net.W[0])/np.linalg.norm(x@net.W[0]))
print('--- pruning')
import copy
for sp in (0,.5,.8,.9,.95,.98):
    n2=copy.deepcopy(net); allw=np.concatenate([np.abs(w).ravel() for w in n2.W]); thr=np.quantile(allw,sp)
    n2.mask=[(np.abs(w)>thr).astype(float) for w in n2.W]; n2.W=[w*m for w,m in zip(n2.W,n2.mask)]
    a0=n2.acc(Xte,yte); n2.train(Xtr,ytr,np.random.default_rng(1),epochs=10,lr=0.01)
    nz=sum(m.sum() for m in n2.mask); print(sp,'no-finetune acc %.4f finetuned %.4f'%(a0,n2.acc(Xte,yte)),'nonzero',int(nz))
# structured: prune hidden units by L2 norm
for keep in (128,64,32,16,8):
    n2=copy.deepcopy(net); norms=np.linalg.norm(n2.W[0],axis=0)*np.linalg.norm(n2.W[1],axis=1); idx=np.argsort(norms)[-keep:]
    W0=n2.W[0][:,idx]; b0=n2.b[0][idx]; W1=n2.W[1][idx]
    h=np.maximum(Xte@W0+b0,0); h=np.maximum(h@W1+n2.b[1],0)@n2.W[2]+n2.b[2]; print('struct keep',keep,'acc %.4f'%(h.argmax(1)==yte).mean())
print('--- distillation')
res={}
for seed in range(10):
    rng=np.random.default_rng(seed); Xa,Xb,ya,yb=data(seed)
    teacher=Net([64,128,64,10],rng); teacher.train(Xa,ya,rng,epochs=40)
    sub=np.random.default_rng(seed).choice(len(ya),100,replace=False); Xs,ys=Xa[sub],ya[sub]
    tl=teacher.fwd(Xa[sub]); 
    r={'teacher':teacher.acc(Xb,yb)}
    for name,kw in (('hard',dict()),('soft T=1 a=.9',dict(T=1,alpha=.9)),('soft T=4 a=.9',dict(T=4,alpha=.9)),('soft T=8 a=.9',dict(T=8,alpha=.9))):
        st=Net([64,10],np.random.default_rng(seed+100)); st.train(Xs,ys,np.random.default_rng(seed+200),epochs=200,lr=0.05,bs=20,target=tl if kw else None,**kw); r[name]=st.acc(Xb,yb)
    # unlabeled transfer: student sees teacher on ALL train inputs without labels (just 100 labels)
    tl_all=teacher.fwd(Xa); st=Net([64,10],np.random.default_rng(seed+100)); st.train(Xa,ya,np.random.default_rng(seed+200),epochs=60,lr=0.05,bs=20,target=tl_all,T=4,alpha=1.0); r['soft only, all inputs']=st.acc(Xb,yb)
    for k,v in r.items(): res.setdefault(k,[]).append(v)
for k,v in res.items(): print(k,'mean %.4f sd %.4f'%(np.mean(v),np.std(v)))
# temperature gradient check
z=np.array([[2.,1.,0.]]); t=np.array([[1.,3.,0.]]); T=4.
def L(z): return -(softmax(t,T)*np.log(softmax(z,T))).sum()*T**2
g=T*(softmax(z,T)-softmax(t,T)); eps=1e-6; gn=np.array([(L(z+eps*e)-L(z-eps*e))/(2*eps) for e in np.eye(3)]); print('grad T^2 CE',g,gn)
print('grad magnitude w/o T^2 factor at T=4',(softmax(z,T)-softmax(t,T))/T)
