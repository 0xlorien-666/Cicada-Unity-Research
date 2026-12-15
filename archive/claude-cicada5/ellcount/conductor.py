"""Do Cicada's primes 3301 and 1033 occur as CONDUCTORS of elliptic curves over Q?
Search small general Weierstrass equations y^2 + a1xy + a3y = x^3 + a2x^2 + a4x + a6 (a1,a3 in {0,1}, a2 in {-1,0,1},
|a4|,|a6| <= R) for discriminant = +/- q^k (q prime, so the curve has good reduction everywhere else).
Prime-power discriminant with q >= 5 and c4 not divisible by q  -> multiplicative reduction -> conductor exactly q."""
import numpy as np, itertools, sys
R=int(sys.argv[1]) if len(sys.argv)>1 else 400
def disc(a1,a2,a3,a4,a6):
    b2=a1*a1+4*a2; b4=2*a4+a1*a3; b6=a3*a3+4*a6; b8=a1*a1*a6+4*a2*a6-a1*a3*a4+a2*a3*a3-a4*a4
    c4=b2*b2-24*b4
    return -b2*b2*b8-8*b4**3-27*b6*b6+9*b2*b4*b6, c4
def ispow(n,q):
    n=abs(int(n)); k=0
    if n==0: return 0
    while n%q==0: n//=q; k+=1
    return k if n==1 else 0
found={3301:[],1033:[]}
a4s=np.arange(-R,R+1,dtype=object)
for a1,a3,a2 in itertools.product((0,1),(0,1),(-1,0,1)):
    for a4 in range(-R,R+1):
        for a6 in range(-R,R+1):
            D,c4=disc(a1,a2,a3,a4,a6)
            for q in found:
                k=ispow(D,q)
                if k and c4%q: found[q].append(((a1,a2,a3,a4,a6),D,k))
for q,v in found.items():
    print(f"conductor {q}: {len(v)} equations found (|a4|,|a6|<={R})")
    for e in v[:8]: print("   [a1,a2,a3,a4,a6] =",list(e[0]),"  disc = %s = %s%d^%d"%(e[1],'-' if e[1]<0 else '+',q,e[2]))
