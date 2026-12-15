"""Extend the Fourier/coincidence period scan to periods 60-200 (covers e.g. a 64-byte or 128-nibble hash key).
Control: Koan 2 (period 13) and a synthetic period-64 random key on LP English (length matched to big sections)."""
import sys; sys.path.insert(0,'/home/claude/cicada5/explore'); sys.path.insert(0,'/home/claude/cicada5')
from common import *
def scan(c,Pmin,Pmax):
    n=len(c); lags=np.arange(1,min(Pmax*4,n//2)); r=np.array([(c[l:]==c[:-l]).mean() for l in lags]); N=n-lags
    z=(r-1/29)/np.sqrt((1/29)*(28/29)/N); out=[]
    for P in range(Pmin,Pmax+1):
        m=[z[k*P-1] for k in range(1,len(lags)//P+1) if k*P-1<len(z)]
        if len(m)>=2: out.append((np.mean(m)*np.sqrt(len(m)),P))
    return sorted(out,reverse=True)[:3]
rng=np.random.default_rng(9); P=np.tile(np.concatenate([s["p"] for s in all_sections() if s["solved"]]),2)[:3000]
k=rng.integers(0,29,64); syn=(P+k[np.arange(3000)%64])%29
print("CONTROL period-64 key, n=3000:",scan(syn,60,200))
syn2=syn[:1200]; print("CONTROL period-64 key, n=1200:",scan(syn2,60,200))
for s in all_sections():
    if not s["solved"] and len(s["c"])>500: print(f"{s['name'][:22]:22s}",scan(s["c"],60,200))

# Control WITH interrupts (plaintext F left unencrypted, key not advanced) - the LP rule
def enc_int(p,k):
    c=p.copy(); j=0
    for i,x in enumerate(p):
        if x==0: continue
        c[i]=(x+k[j%len(k)])%29; j+=1
    return c
print("plaintext F rate %.3f"%(P==0).mean())
for per in (13,29,64,128):
    k=rng.integers(0,29,per)
    for n in (1200,3000):
        print(f"CONTROL with interrupts, period {per}, n={n}:",scan(enc_int(P[:n],k),max(2,per-10) if per>20 else 2,200 if per>20 else 59)[:2])
