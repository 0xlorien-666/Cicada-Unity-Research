"""Interrupt-tolerant version of selfkey_fft: interrupts make the alignment drift, so look for SHORT aligned
stretches. For every offset o and position i, d_i = U_i - s*X_{i+o}; score windows of 40 runes by English unigram
log-likelihood ratio (sum of log(f_English(d)/ (1/29)) ). Report the best window per section vs. a shuffled-U null.
The trivial self-alignment (U compared with its own copy inside X) is excluded.
Positive control: synthetic English + LP2-ciphertext key with interrupts."""
import sys; sys.path.insert(0,'/home/claude/cicada5/explore'); sys.path.insert(0,'/home/claude/cicada5')
from common import *
SECS=all_sections(); ENG=np.concatenate([s["p"] for s in SECS if s["solved"]])
f=np.bincount(ENG,minlength=29)+1.0; lr=np.log(f/f.sum()*29).astype(np.float32)
U2=np.concatenate([s["c"] for s in SECS if not s["solved"]]); L1c=np.concatenate([s["c"] for s in SECS if s["solved"]])
starts={};pos=0
for s in SECS:
    if not s["solved"]: starts[s["name"]]=pos; pos+=len(s["c"])
W=40
def best_window(U,X,s,self_off=None,chunk=600):
    n,m=len(U),len(X); best=(-1e9,None)
    offs=np.arange(-n+W,m-W)
    for k in range(0,len(offs),chunk):
        oc=offs[k:k+chunk]; idx_=np.arange(n)[None,:]+oc[:,None]; valid=(idx_>=0)&(idx_<m)
        D=(U[None,:]-s*X[np.clip(idx_,0,m-1)])%29; S=np.where(valid,lr[D],-5.0)
        if self_off is not None: S[oc==self_off]=-5.0
        cs=np.cumsum(S,1); win=cs[:,W:]-cs[:,:-W]; j=np.unravel_index(win.argmax(),win.shape)
        if win[j]>best[0]: best=(float(win[j]),(int(oc[j[0]]),int(j[1])))
    return best
rng=np.random.default_rng(5)
X=U2[3000:4400]; c=[];j=0
for x in ENG[:1200]:
    if x==0: c.append(0); continue
    c.append((x+X[j])%29); j+=1
c=np.array(c)
print("CONTROL: true key window score %.1f at %s | same text shuffled: %.1f"%(best_window(c,U2,1)+(best_window(rng.permutation(c),U2,1)[0],))[:1]+best_window(c,U2,1)[1:] if False else "")
b=best_window(c,U2,1); bn=best_window(rng.permutation(c),U2,1)
print(f"CONTROL synthetic: best window {b[0]:.1f} at offset {b[1][0]} (true 3000) | shuffled {bn[0]:.1f}")
print("English 40-rune windows score about %.1f on average"%(np.convolve(lr[ENG],np.ones(W),'valid').mean()))
for s in SECS:
    if s["solved"]: continue
    U=s["c"]
    for srcname,Xs,selfo in (("LP2 cipher",U2,starts[s["name"]]),("LP1 cipher",L1c,None)):
        for sg in (1,-1):
            b=best_window(U,Xs,sg,selfo if sg==1 else None); nb=best_window(rng.permutation(U),Xs,sg)
            print(f"{s['name'][:20]:20s} key={srcname:10s} s={sg:+d}: best {b[0]:5.1f} at {b[1]} | shuffled-U best {nb[0]:5.1f}",flush=True)
