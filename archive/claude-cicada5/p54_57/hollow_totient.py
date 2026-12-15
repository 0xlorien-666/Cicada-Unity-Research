"""Pages 54-57 focus. Page 56 (An End) is solved by subtracting phi(p) for consecutive primes from 2, skipping one F.
Hypothesis: the neighbouring Hollow pages (54-55) use the same totient family with a different start/direction.
Keys: phi(p) and p, for consecutive primes starting at ANY prime index 0..9999, ascending AND descending
(descending = the stream runs backwards, e.g. ending at prime 2 where page 56 begins); also phi(n) for consecutive
integers from any start 1..5000. Decoder: interrupt + re-roll aware. Units: p54, p55, p54+55, p55+54, and each read
backwards. Control: page 56 itself must come out on top."""
import sys,time,numpy as np,sympy
sys.path.insert(0,'/home/claude/cicada5/explore'); sys.path.insert(0,'/home/claude/cicada5/deep'); sys.path.insert(0,'/home/claude/cicada5'); sys.path.insert(0,'/home/claude/cicada5/ledger')
from viterbi2 import decode2
from lp import lp2_pages, GP, lat
P=lp2_pages(); L=320
pr=np.array(list(sympy.primerange(2,200000)))[:10400]
phi_n=np.array([int(sympy.totient(k)) for k in range(1,5400)])
rows=[];names=[]
for s in range(10000):
    a=pr[s:s+L]; rows+= [(a-1)%29, a%29]; names+= [f"phi(prime) asc from #{s}",f"prime asc from #{s}"]
    if s>=1:
        d=pr[max(0,s-L+1):s+1][::-1]; d=np.pad(d,(0,L-len(d)),constant_values=2)
        rows+= [(d-1)%29, d%29]; names+= [f"phi(prime) DESC from #{s}",f"prime DESC from #{s}"]
for s in range(0,5000,1): rows.append(phi_n[s:s+L]%29); names.append(f"phi(n) from n={s+1}")
K=np.array(rows,dtype=np.int64); print("keys:",len(K),flush=True)
def best(c,top=3):
    out=[]
    for sign in (1,-1):
        for inv in (False,True):
            sc=np.zeros(len(K))
            for a in range(0,len(K),12000): sc[a:a+12000]=decode2(c[:300],K[a:a+12000],sign,inv)
            for i in np.argsort(-sc)[:top]: out.append((round(float(sc[i]),3),names[i],sign,inv))
    return sorted(out,reverse=True)[:top]
t0=time.time()
print("CONTROL page 56:",best(P[56]["runes"])[:2],f"[{time.time()-t0:.0f}s]",flush=True)
U={"p54":P[54]["runes"],"p55":P[55]["runes"],"p54+55":np.r_[P[54]["runes"],P[55]["runes"]],"p55+54":np.r_[P[55]["runes"],P[54]["runes"]]}
U.update({k+" reversed":v[::-1].copy() for k,v in list(U.items())})
for k,v in U.items(): print(f"{k:18s}",best(v)[:2],f"[{time.time()-t0:.0f}s]",flush=True)
