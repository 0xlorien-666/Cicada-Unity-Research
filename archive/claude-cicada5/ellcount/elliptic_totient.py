"""'Elliptic totient' battery.
Cicada solved page 0.16 with phi(p) = p-1 = number of non-zero residues mod p, taken prime by prime.
The elliptic-curve analogue is #E(F_p) = p + 1 - a_p (points on the curve mod p). Test streams
#E(F_p), a_p, and #E(F_p)-1 (mod 29) for every curve y^2 = x^3 + a x + b with |a|,|b| <= 12, plus 11a1 and 37a1,
on all unsolved units (restart) and continuously. Positive control: phi(p) on solved page 0.16 (same scorer)."""
import sys,numpy as np; sys.path.insert(0,'..')
from gp import primes_from, segments; from fast import qs; from units import units
L=1200; g=primes_from(); PR=[next(g) for _ in range(L)]
def counts(coef):
    a1,a2,a3,a4,a6=coef; N=[];A=[]
    for p in PR:
        x=np.arange(p); y=np.arange(p)
        # count solutions of y^2 + a1xy + a3y = x^3 + a2x^2 + a4x + a6 mod p by brute force on the smaller side
        lhs=(y[None,:]**2 + a1*x[:,None]*y[None,:] + a3*y[None,:])%p if p<400 else None
        if p<400:
            rhs=(x**3+a2*x*x+a4*x+a6)%p; n=int((lhs==rhs[:,None]).sum())+1
        else:   # short form only beyond 400 (all our general curves are converted to short form first)
            sq=np.zeros(p,int); sq[(y*y)%p]+=1
            n=int(sq[(x**3+a4*x+a6)%p].sum())+1
        N.append(n); A.append(p+1-n)
    return np.array(N),np.array(A)
curves={}
for a in range(-12,13):
    for b in range(-12,13):
        if 4*a**3+27*b*b: curves[f"y2=x3{a:+d}x{b:+d}"]=(0,0,0,a,b)
# 11a1 and 37a1 in short form: 11a1 -> y^2 = x^3 - 13392x - 1080432 ; 37a1 -> y^2 = x^3 - 16x + 16
curves["11a1(short)"]=(0,0,0,-13392,-1080432); curves["37a1(short)"]=(0,0,0,-16,16)
rows=[];names=[]
for nm,c in curves.items():
    N,A=counts(c)
    for kind,v in (("#E",N),("a_p",A),("#E-1",N-1)): rows.append(v%29); names.append(f"{nm} {kind}")
K=np.array(rows); print("streams:",len(K))
U=units(); C=[np.array(c) for _,c in U]+[np.array([x for _,c in U for x in c][:L])]
best=[-99,None]; hits=[]
for ui,c in enumerate(C):
    c=c[:L]; k=K[:,:len(c)]
    for m,P in (("c-k",c-k),("c+k",c+k),("inv-k",28-c-k),("inv+k",28-c+k)):
        f,w=qs(P%29); i=int(w.argmax())
        if w[i]>best[0]: best=[float(w[i]),(ui,names[i],m)]
        hits+= [(ui,names[j],m,float(w[j])) for j in np.where(w>-6.0)[0]]
print("best",best,"hits",len(hits)); print(hits[:10])
c=np.array(segments()[16]); phi=np.array([(p-1)%29 for p in PR][:len(c)])
print("control phi(p) on 0.16:",qs([(c[:len(phi)]-phi[:len(c)])%29]))
