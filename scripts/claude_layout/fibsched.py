# Pre-registered test: does the image 32 grid's prime schedule act as a "gravity" rule on LP2 p0-2 (729 runes)?
# Rule family (from the Dec 14 handoff): address a -> m*a mod 729, symbol x -> m*x mod 29 (rune index 0-28).
# Count a in 0..728 with r[m*a mod 729] == m*r[a] mod 29. Chance about 1/29 per address.
# Schedule fixed before looking: the 16 Fibonacci-index primes, singly and as running products in spiral order.
import sys, random, numpy as np
sys.path.insert(0,'/home/user/cic'); from lp import *
from math import gcd
t='\n'.join(open('/home/user/cic/lp.txt',encoding='utf-8').read().split('\n')[9:])
lp2='$'.join(t.split('$')[7:]); r=[IDX[c] for c in lp2 if c in IDX][:729]
assert len(r)==729 and sum(r)==10101
P=[2,3,5,7,13,23,43,79,149,263,463,829,1481,2593,4507,7817]
def score(m,seq=r):
    if gcd(m,729)!=1 or m%29==0: return None
    return sum(seq[(m*a)%729]==(m*seq[a])%29 for a in range(729))
rules={}
cum=1
for p in P:
    rules[f'p={p}']=p
    cum=cum*p; rules[f'prod..{p}']=cum
res={k:score(m) for k,m in rules.items()}
valid={k:v for k,v in res.items() if v is not None}
print('excluded (3 divides):',[k for k,v in res.items() if v is None])
best=max(valid,key=valid.get); print('n rules',len(valid),'best',best,valid[best],'of 729; mean',round(np.mean(list(valid.values())),1),'chance about',round(729/29,1))
# control: max over the same number of random generators coprime to 729 and 29
units=[m for m in range(2,729*29) if gcd(m,729)==1 and m%29]
mx=[]
random.seed(1)
for _ in range(2000):
    vals=[score(random.choice(units)) for _ in range(len(valid))]; mx.append(max(vals))
print('control max: mean',round(np.mean(mx),1),'p(max>=best)',round(np.mean([x>=valid[best] for x in mx]),3))
# positive control: plant the best-looking rule p=2 into a shuffled copy at 30% of addresses
s=r[:]; random.shuffle(s)
for a in random.sample(range(729),220): s[(2*a)%729]=(2*s[a])%29
print('positive control, planted p=2 at 220 addresses:',score(2,s),'vs real',res['p=2'])
for k,v in sorted(valid.items(),key=lambda kv:-kv[1])[:6]: print(' ',k,v)
# Variant: 3 replaced by the reversible ternary digit rotation a -> 3(a mod 243)+a//243, applied in spiral order
def rot(a): return 3*(a%243)+a//243
def apply_steps(steps):
    perm=list(range(729)); mult=1
    for p in steps:
        perm=[rot(x) if p==3 else (p*x)%729 for x in perm]; mult=(mult*p)%29
    return perm,mult
out=[]
for k in range(1,17):
    perm,mult=apply_steps(P[:k])
    out.append((sum(r[perm[a]]==(mult*r[a])%29 for a in range(729)),k))
print('running schedule with 3 as digit rotation:',[(P[k-1],v) for v,k in out])
print('max',max(out)[0],'vs control max mean above (16 rules)')
