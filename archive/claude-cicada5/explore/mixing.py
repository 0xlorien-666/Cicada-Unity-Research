"""Mixing transforms that would explain a FLAT IoC (they spread English letter statistics), tested
exhaustively with IoC, which is blind to any extra substitution layer.
(a) Block NTT over F_29: block n in {2,4,7,14,28}, every root w of order n, scale 1 or 1/n, every block offset.
(b) Hill 2x2 over F_29: ALL 29^4 matrices (invertible ones matter), both pair offsets - via separable histograms.
(c) Repeated differences / prefix sums of order 1-3 (calculus on the rune stream).
Positive controls: plaintext pushed through a random NTT block / random Hill matrix must be recovered (IoC ~1.8)."""
from common import *
def ioc_counts(h): n=h.sum(-1); return (h*(h-1)).sum(-1)/(n*(n-1)/29)
def ioc(v): return ioc_counts(np.bincount(v,minlength=29).astype(float))
def roots(n): return [w for w in range(1,29) if pow(w,n,29)==1 and all(pow(w,k,29)!=1 for k in range(1,n))]
def ntt_blocks(x,n,w,scale,off):
    W=np.array([[pow(w,i*j,29) for j in range(n)] for i in range(n)])*scale%29
    m=(len(x)-off)//n; B=x[off:off+m*n].reshape(m,n); return (B@W.T%29).ravel()
def ntt_best(x):
    best=(0,None)
    for n in (2,4,7,14,28):
        for w in roots(n):
            for scale in (1,pow(n,-1,29)):
                for off in range(n):
                    v=ioc(ntt_blocks(x,n,w,scale,off))
                    if v>best[0]: best=(v,(n,w,scale,off))
    return best
def hill_best(x):
    best=(0,None)
    ab=np.array([(a,b) for a in range(29) for b in range(29)])
    for off in (0,1):
        P=x[off:off+((len(x)-off)//2)*2].reshape(-1,2)
        out=(ab[:,0,None]*P[None,:,0]+ab[:,1,None]*P[None,:,1])%29        # 841 x m
        H=np.stack([np.bincount(r,minlength=29) for r in out]).astype(float)  # 841 x 29
        det_ok=None
        for i in range(841):
            tot=H[i][None,:]+H; v=ioc_counts(tot)
            a,b=ab[i]; dets=(a*ab[:,1]-b*ab[:,0])%29; v[dets==0]=0
            j=int(v.argmax())
            if v[j]>best[0]: best=(float(v[j]),(off,(a,b),tuple(ab[j])))
    return best
def calc_best(x):
    best=(0,None)
    for k in (1,2,3):
        d=x.copy()
        for _ in range(k): d=np.diff(d)%29
        s=x.copy()
        for _ in range(k): s=np.cumsum(s)%29
        for nm,v in ((f"diff^{k}",d),(f"cumsum^{k}",s)):
            i=ioc(v)
            if i>best[0]: best=(i,nm)
    return best
SECS=all_sections(); rng=np.random.default_rng(3)
p=[s for s in SECS if s["name"].startswith("004")][0]["p"]
print("plaintext IoC %.3f"%ioc(p))
# controls
w=roots(7)[2]; Winv=pow(w,-1,29); syn=ntt_blocks(p,7,w,1,0); print("CONTROL NTT: cipher IoC %.3f -> best %s"%(ioc(syn),ntt_best(syn)))
while True:
    M=rng.integers(0,29,(2,2))
    if (M[0,0]*M[1,1]-M[0,1]*M[1,0])%29: break
syn=(p[:len(p)//2*2].reshape(-1,2)@M.T%29).ravel(); print("CONTROL Hill: cipher IoC %.3f -> best %.3f"%(ioc(syn),hill_best(syn)[0]))
syn=np.cumsum(p)%29; print("CONTROL calculus (cumsum): cipher IoC %.3f -> best %s"%(ioc(syn),calc_best(syn)))
print()
for s in SECS:
    if s["solved"]: continue
    x=s["c"]; a=ntt_best(x); b=hill_best(x); c=calc_best(x)
    print(f"{s['name'][:22]:22s} raw IoC {ioc(x):.3f} | NTT best {a[0]:.3f} {a[1]} | Hill best {b[0]:.3f} | calculus best {c[0]:.3f} {c[1]}")
