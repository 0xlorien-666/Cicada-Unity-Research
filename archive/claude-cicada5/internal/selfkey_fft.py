"""Key = the Liber Primus's own text at some offset ("the answer is within the LP").
If unsolved text U = P + s*X (mod 29) where X is some stretch of LP text (any LP2 ciphertext, LP1 ciphertext or
LP1 plaintext), then U_i - s*X_{i+o} is English at the right offset o -> high IoC.
All offsets at once: one-hot cross-correlation via FFT gives N_v(o) = #{i: U_i - s*X_{i+o} = v} for every v.
Score = IoC of that distribution at each offset (overlap >= 150). Positive control: synthetic U built from
LP English + a stretch of LP2 ciphertext with LP-style interrupts (key not advanced at plaintext F)."""
import sys; sys.path.insert(0,'/home/claude/cicada5/explore'); sys.path.insert(0,'/home/claude/cicada5')
from common import *
from numpy.fft import rfft, irfft
def scan(U,X,s,minov=150):
    n,m=len(U),len(X); N=1<<int(np.ceil(np.log2(n+m)))
    OU=[rfft((U==a).astype(float),N) for a in range(29)]
    OX=[rfft(((s*X)%29==b).astype(float)[::-1],N) for b in range(29)]
    cnt=np.zeros((29,n+m-1))
    for a in range(29):
        for b in range(29):
            cnt[(a-b)%29]+=np.rint(irfft(OU[a]*OX[b],N)[:n+m-1])
    tot=cnt.sum(0); ok=tot>=minov
    ioc=np.where(ok,(cnt*(cnt-1)).sum(0)/np.maximum(tot*(tot-1)/29,1),0)
    k=int(ioc.argmax()); return ioc[k],k-(m-1),int(tot[k]),ioc[ok]
SECS=all_sections()
ENG=np.concatenate([s["p"] for s in SECS if s["solved"]])
U2=np.concatenate([s["c"] for s in SECS if not s["solved"]])
L1c=np.concatenate([s["c"] for s in SECS if s["solved"]])
# control
X=U2[3000:4400]; c=[];j=0
for x in ENG[:1200]:
    if x==0: c.append(0); continue
    c.append((x+X[j])%29); j+=1
c=np.array(c); v,o,t,_=scan(c,U2,1); print(f"CONTROL synthetic (English + LP2 text at 3000, with interrupts): best IoC {v:.3f} at offset {o} overlap {t}")
for s in SECS:
    if s["solved"]: continue
    for srcname,X in (("LP2 cipher",U2),("LP1 cipher",L1c)):
        for sg in (1,-1):
            v,o,t,allv=scan(s["c"],X,sg)
            print(f"{s['name'][:20]:20s} key={srcname:10s} s={sg:+d}: best IoC {v:.3f} (offset {o}, overlap {t}); offsets 99.9th pct {np.percentile(allv,99.9):.3f}",flush=True)
