"""Key-stream generators, every one tied to the number 5 (plus full linear family as a control)."""
import mpmath, itertools
from gp import *
L=3400
def take(g,n=L): return [next(g)%29 for _ in range(n)]
def gen_primes(n, start=2):
    g=primes_from(start); return [next(g) for _ in range(n)]
P=gen_primes(L*5+50)
def digits(x, base, n=L):
    mpmath.mp.dps=int(n*1.6)+50
    v=mpmath.mpf(x); out=[]
    v=v-mpmath.floor(v)
    for _ in range(n):
        v*=base; d=int(mpmath.floor(v)); out.append(d); v-=d
    return out
def fib(a,b,n=L):
    o=[]
    for _ in range(n): o.append(a%29); a,b=b,(a+b)
    return o
def all_streams():
    S={}
    for a in range(29):
        for b in range(29): S[f"lin {a}*i+{b}"]=[(a*i+b)%29 for i in range(L)]
    S["5^i"]=[pow(5,i,29) for i in range(L)]
    S["5^(i+1)"]=[pow(5,i+1,29) for i in range(L)]
    S["i^5"]=[pow(i,5,29) for i in range(L)]
    S["(i+1)^5"]=[pow(i+1,5,29) for i in range(L)]
    S["pentagonal"]=[(n*(3*n-1)//2)%29 for n in range(1,L+1)]
    S["5-simplex/pentatope"]=[(n*(n+1)*(n+2)*(n+3)//24)%29 for n in range(1,L+1)]
    for off in (0,2,3,4,5):
        S[f"primes from P[{off}]"]=[p%29 for p in P[off:off+L]]
        S[f"phi(p) from P[{off}]"]=[(p-1)%29 for p in P[off:off+L]]
        S[f"phi(p)+5 from P[{off}]"]=[(p-1+5)%29 for p in P[off:off+L]]
        S[f"every5th prime from {off}"]=[p%29 for p in P[off::5][:L]]
        S[f"phi(every5th prime) from {off}"]=[(p-1)%29 for p in P[off::5][:L]]
    S["phi(n) n>=1"]=[phi(n)%29 for n in range(1,L+1)]
    S["phi(n) n>=5"]=[phi(n)%29 for n in range(5,L+5)]
    S["phi(5n)"]=[phi(5*n)%29 for n in range(1,L+1)]
    S["prime gaps"]=[(P[i+1]-P[i])%29 for i in range(L)]
    S["fib"]=fib(0,1); S["fib from F5"]=fib(5,8); S["lucas"]=fib(2,1); S["fib mod5-step"]=fib(0,1,L*5)[::5]
    S["phi(fib)"]=[phi(max(1,f))%29 for f in fib(1,1,L)]
    S["3301 progression"]=[(3301*i)%29 for i in range(L)]
    for name,x in [("sqrt5",mpmath.sqrt(5)),("golden",(1+mpmath.sqrt(5))/2),("pi",mpmath.pi),("e",mpmath.e)]:
        S[f"{name} base10"]=digits(x,10); S[f"{name} base29"]=digits(x,29)
    return S
