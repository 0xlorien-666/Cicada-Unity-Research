"""Reproduce core arithmetic from the research save point. Python 3, standard library only."""
from math import isqrt, gcd
import hashlib, struct

def prime(n): return n>=2 and all(n%d for d in range(2,isqrt(n)+1))
def factors(n):
    out=[]; d=2
    while d*d<=n:
        while n%d==0: out.append(d); n//=d
        d+=1
    return out+([n] if n>1 else [])
P=[n for n in range(2,3302) if prime(n)]
A=[[272,138,341,131,151],[366,199,130,320,18],[226,245,91,245,226],[18,320,130,199,366],[151,131,341,138,272]]
B=[[434,1311,312,278,966],[204,812,934,280,1071],[626,620,809,620,626],[1071,280,934,812,204],[966,278,312,1311,434]]
cs=[]
for m in (A,B):
    lines=[sum(r) for r in m]+[sum(c) for c in zip(*m)]+[sum(m[i][i] for i in range(5)),sum(m[i][4-i] for i in range(5))]
    assert len(set(lines))==1
    assert m==[r[::-1] for r in m[::-1]]
    c=sum(m[y][x] for y in range(5) for x in range(5) if x==2 or y==2); cs.append(c)
    q=sum(map(sum,m))-c
    print('Magic constant',lines[0],'cross',c,factors(c),'quadrants',q,factors(q))
    print('Quadrant sums',[sum(m[y][x] for y in ys for x in xs) for ys in (range(2),range(3,5)) for xs in (range(2),range(3,5))])
    print('Reflection XOR',[[r[x]^r[4-x] for x in range(5)] for r in m])
print('Cross XOR',cs[0]^cs[1],factors(cs[0]^cs[1]))
for n in (91,809,900,718,882,73619,140,1729,3301,1033,109,1889):
    print(n, factors(n), 'prime index',P.index(n)+1 if n in P else None, 'hex',hex(n),'oct',oct(n))
gp=P[:29]; paired=[p for p in gp if 110-p in gp]; unpaired=[p for p in gp if p not in paired]
print('Paired',paired,sum(paired),'unpaired',unpaired,sum(unpaired))
print('Neighbor controls',[(b,sum(p<b-p and b-p in gp for p in gp)) for b in range(100,121)])
assert 341^312==109 and 312-341==-29 and 1311^278==1033
stacks=[(n,55-n,27-n,28+n) for n in range(14)]
assert sorted(p for s in stacks for p in s)==list(range(56))
print('Stacks',stacks)
print('SHA512',hashlib.sha512(b''.join(struct.pack('>H',v) for m in (A,B) for r in m for v in r)).hexdigest())
