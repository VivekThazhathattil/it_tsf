"""Verification numerics for ml6 S12 questions (stdout only)."""
import numpy as np
rng=np.random.default_rng(0)
print("== A depth efficiency: tent map composition")
def tent(x): return np.minimum(2*x,2-2*x)  # = 2relu(x)-4relu(x-1/2) (2 relu units)
x=np.linspace(0,1,2**14+1)
for n in range(1,8):
    y=x.copy()
    for _ in range(n): y=tent(y)
    d=np.diff(y); s=np.sign(d); pieces=1+np.sum(s[1:]!=s[:-1])
    print(n,'layers',2*n,'relu units, pieces',pieces)
print("== B receptive field")
def rf(layers):
    r,j=1,1
    for k,s,d in layers: r+=(k-1)*d*j; j*=s
    return r,j
def rf_emp(layers,N=400):
    # empirical support: propagate impulse through ones-kernels (valid, same padding) and count support in input via transposed pass
    out=N//2
    sup=np.zeros(N); 
    # backward: set of input idx affecting output at position out
    pos={out}; sizes=[]
    n=N
    for k,s,d in reversed(layers):
        new=set()
        for p in pos:
            for m in range(k): new.add(p*s+(m-(k-1)//2)*d)
        pos=new
    return max(pos)-min(pos)+1
L=[(3,1,1),(3,1,1),(3,1,1)];print(L,rf(L),rf_emp(L))
L=[(3,1,1),(3,2,1),(3,1,2),(3,2,4)];print(L,rf(L),rf_emp(L))
L=[(7,2,1),(3,2,1),(3,1,1)];print(L,rf(L),rf_emp(L))
print("params 3x3 stack C=64: three 3x3",3*9*64*64,"one 7x7",49*64*64)
print("output size n=224 k=7 p=3 s=2 d=1:",(224+6-7)//2+1, "k=3 d=2 p=2 s=1:",(224+4-2*2-1)//1+1)
print("== C conv backward check")
def xc(u,w): return np.array([u[i:i+len(w)]@w for i in range(len(u)-len(w)+1)])
u=rng.normal(size=12); w=rng.normal(size=3); g=rng.normal(size=10)
L=lambda u,w: g@xc(u,w)
gu=np.zeros(12)
for i in range(12):
    for m in range(3):
        j=i-m
        if 0<=j<10: gu[i]+=g[j]*w[m]
gw=np.array([sum(g[j]*u[j+m] for j in range(10)) for m in range(3)])
eps=1e-6
fu=np.array([(L(u+eps*np.eye(12)[i],w)-L(u-eps*np.eye(12)[i],w))/(2*eps) for i in range(12)])
fw=np.array([(L(u,w+eps*np.eye(3)[i])-L(u,w-eps*np.eye(3)[i]))/(2*eps) for i in range(3)])
print(abs(gu-fu).max(),abs(gw-fw).max(), "gu = full-conv of g with FLIPPED w:",abs(gu-np.convolve(g,w)).max())
print("== pooling shift")
u=np.zeros(16);u[5]=1
mp=lambda u:u.reshape(-1,2).max(1); ap=lambda u:u.reshape(-1,2).mean(1)
for sh in (0,1): v=np.roll(u,sh);print(sh,mp(v),ap(v))
# fraction of outputs changed after 1 shift for random sparse signal
ch=[];ch2=[]
for _ in range(200):
    u=(rng.random(64)<0.2).astype(float);a=mp(u);b=mp(np.roll(u,1));ch.append(np.mean(a!=b))
    a=np.abs(np.diff(u,append=u[0]));
print("maxpool outputs changed by 1-sample shift (sparse binary):",np.mean(ch))
print("== D param counts")
lenet=(5*5*1*6+6)+(5*5*6*16+16)+(400*120+120)+(120*84+84)+(84*10+10);print("LeNet5(C3 full-conn)",lenet)
cfg=[64,64,'M',128,128,'M',256,256,256,'M',512,512,512,'M',512,512,512,'M'];c=3;P=0
for v in cfg:
    if v!='M': P+=9*c*v+v;c=v
conv=P;fc=(512*7*7*4096+4096)+(4096*4096+4096)+(4096*1000+1000);print("VGG16 conv",conv,"fc",fc,"total",conv+fc)
# ResNet-50
def bott(cin,mid,cout): return cin*mid+9*mid*mid+mid*cout+2*cout/2*0
P=7*7*3*64;cin=64
for nb,mid,cout in [(3,64,256),(4,128,512),(6,256,1024),(3,512,2048)]:
    for i in range(nb):
        P+=cin*mid+9*mid*mid+mid*cout
        if i==0:P+=cin*cout
        cin=cout
P+=2048*1000+1000;print("ResNet50 (conv+fc weights, no BN)",P)
print("3x3 conv 256->256 on 28x28 MACs",9*256*256*28*28/1e6,"M; with 1x1 reduce to 64 then 3x3 64->256:",(256*64+9*64*256)*28*28/1e6,"M")
print("EffNet alpha*beta^2*gamma^2 with 1.2,1.1,1.15:",1.2*1.1**2*1.15**2)
