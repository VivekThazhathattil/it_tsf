import numpy as np, math
rng=np.random.default_rng(0)
# V1 latency budget (assumed typical values)
vad=0; endp=500; asr_fin=100; llm_ttft=350; tok_rate=60; first_chunk_tok=10
chunk=first_chunk_tok/tok_rate*1000; tts=150; net=2*40; jb=60
tot=endp+asr_fin+llm_ttft+chunk+tts+net+jb
print('V1 chunk ms',chunk,'total',tot, 'with endp 250:',tot-250)
# V2 endpointing
n=200000
within=rng.lognormal(math.log(0.25),0.8,n)   # within-turn pauses s
# P(cutoff)= P(pause>T) per pause; assume 4 pauses/turn
for T in [0.3,0.5,0.7,1.0,1.5]:
    p=(within>T).mean(); print('V2 T',T,'p_cut/pause',round(p,4),'P(any cut in 4 pauses)',round(1-(1-p)**4,3))
# V3 jitter buffer: delays gamma(shape2, scale 8ms) +base
d=rng.gamma(2,10,500000)
for B in [0,20,40,60,80,120]:
    print('V3 B',B,'late frac',round((d>np.percentile(d,50)*0+ (20+B)).mean(),4))
print('mean delay',d.mean(),'p99',np.percentile(d,99))
# V4 chunking: speech 150 wpm
wps=150/60; tokps=wps*1.3; print('V4 playback tok/s',tokps)
for sent in [8,15,25]:
    print('V4 sent toks',sent,'llm time ms',sent/60*1000,'audio dur s',sent/tokps)
# TTS RTF
for rtf in [0.1,0.3,0.6,1.2]:
    print('V4 rtf',rtf,'underrun if >1:',rtf>1)
# V5 WER
def wer(r,h):
    r=r.split();h=h.split();d=np.zeros((len(r)+1,len(h)+1),int);d[:,0]=range(len(r)+1);d[0,:]=range(len(h)+1)
    for i in range(1,len(r)+1):
        for j in range(1,len(h)+1):
            d[i,j]=min(d[i-1,j]+1,d[i,j-1]+1,d[i-1,j-1]+(r[i-1]!=h[j-1]))
    return d[-1,-1]/len(r)
print('V5',wer('give the patient ten milligrams of metformin twice a day','give the patient two milligrams of metoprolol twice a day'),
 wer('give the patient ten milligrams','give the patient 10 mg'),wer('the cat sat','the cat sat on the mat'))
# bootstrap CI: 200 utterances each with 10 words, error rate 8%
E=rng.binomial(10,0.08,200); w=E.sum()/2000; bs=[rng.choice(E,200).sum()/2000 for _ in range(2000)]; print('V5 ci',w,np.percentile(bs,[2.5,97.5]))
# V7 chunked attention
def mask(T,c,l,left):
    m=np.zeros((T,T),bool)
    for i in range(T):
        ci=i//c; lo=max(0,(ci-left)*c); hi=min(T,(ci+1)*c+l); m[i,lo:hi]=True
    return m
T=100;m=mask(T,10,5,2);print('V7 density',m.mean(),'full',1.0,'delay frames',10+5,'avg wait',(10-1)/2+5)
T=3000;print('V7 T=3000 chunk 40 left 4 look 10 density', (min(1,(40*5+10)/T)))
# V8 mu-law
def mulaw(x,mu=255):return np.sign(x)*np.log1p(mu*abs(x))/np.log1p(mu)
def imu(y,mu=255):return np.sign(y)*((1+mu)**abs(y)-1)/mu
x0=rng.laplace(size=200000);
for lvl_db in [-10,-20,-30,-40]:
    x=x0/np.abs(x0).max()*10**(lvl_db/20)*4; x=np.clip(x,-1,1)
    lin=np.round(x*127)/127; q=np.round(mulaw(x)*127)/127; ml=imu(q)
    snr=lambda a:10*np.log10((x**2).mean()/((x-a)**2).mean())
    print('V8 level',lvl_db,'lin8 snr',round(snr(lin),1),'mulaw snr',round(snr(ml),1))
# V9 Erlang B
def erlangB(A,N):
    B=1.0
    for k in range(1,N+1): B=A*B/(k+A*B)
    return B
A=1000*4/60  # 1000 calls/h? use calls per hour 6000, 3min => A=300
A=6000*3/60;print('V9 A',A)
for N in [300,320,340,360]: print('V9 N',N,erlangB(A,N))
N=300
while erlangB(A,N)>0.01:N+=1
print('V9 N for 1%',N)
# V10 watermark
fs=16000;t=np.arange(fs*5)/fs;speech=np.cumsum(rng.standard_normal(len(t)));speech=speech-np.convolve(speech,np.ones(2000)/2000,'same');speech/=speech.std()
key=np.random.default_rng(123).choice([-1,1],len(t))
alpha=0.02
for a in [0.0,0.01,0.02]:
    y=speech+a*key
    for noise in [0,0.1]:
        z=y+noise*rng.standard_normal(len(t))
        # detect: correlate after high-pass (remove speech low freq)
        hp=z-np.convolve(z,np.ones(9)/9,'same')
        kh=key-np.convolve(key,np.ones(9)/9,'same')
        s=hp@kh/ (np.linalg.norm(kh)*hp.std())
        print('V10 a',a,'noise',noise,'zscore',round(s,2))
