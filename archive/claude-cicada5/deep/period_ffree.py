"""Interrupt-robust period scan. Interrupts (skipped plaintext F) shift the key phase, which blinds the ordinary
scan for long periods. Fix: only count rune pairs (i, i+P) with NO F rune between them (inclusive), so no interrupt
can have intervened. Score period P by pooling lags P, 2P (F-free pairs only).
Controls: LP English with random period-P keys and the LP interrupt rule."""
import sys; sys.path.insert(0,'/home/claude/cicada5/explore'); sys.path.insert(0,'/home/claude/cicada5')
from common import *
def ffree_scan(c,Ps):
    isF=(c==0).astype(int); cs=np.concatenate([[0],np.cumsum(isF)]); out=[]
    for P in Ps:
        zs=[]
        for m in (1,2):
            L=m*P
            if L>=len(c): break
            i=np.arange(len(c)-L); ok=(cs[i+L+1]-cs[i])==0
            if ok.sum()<8: continue
            r=(c[i[ok]]==c[i[ok]+L]).mean(); N=ok.sum(); zs.append((r-1/29)/np.sqrt((1/29)*(28/29)/N))
        if zs: out.append((float(np.mean(zs)*np.sqrt(len(zs))),P))
    return sorted(out,reverse=True)
rng=np.random.default_rng(12); Pl=np.tile(np.concatenate([s["p"] for s in all_sections() if s["solved"]]),5)
def enc_int(p,k):
    c=p.copy(); j=0
    for i,x in enumerate(p):
        if x==0: continue
        c[i]=(x+k[j%len(k)])%29; j+=1
    return c
Ps=range(2,151)
for per in (13,29,64,100):
    for n in (1700,12956):
        r=ffree_scan(enc_int(Pl[:n],rng.integers(0,29,per)),Ps); print(f"CONTROL period {per:3d} n={n:5d}: true P rank {([p for _,p in r].index(per)+1) if per in [p for _,p in r] else "n/a (too few F-free pairs)"}, top {r[:2]}")
U=np.concatenate([s["c"] for s in all_sections() if not s["solved"]])
print("ALL UNSOLVED (single continuous key hypothesis):",ffree_scan(U,Ps)[:4])
for s in all_sections():
    if not s["solved"] and len(s["c"])>700: print(f"  {s['name'][:22]:22s}",[(round(a,1),p) for a,p in ffree_scan(s['c'],Ps)[:3]])
