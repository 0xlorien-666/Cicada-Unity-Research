"""Battery: elliptic-curve ideas over F_29.
(A) keystreams x(kG), y(kG), x+y, x-y for EVERY non-singular curve and EVERY base point G (~97k streams).
(B) 'EC alphabet': on each anomalous curve (#E=29, group = Z/29), label points by lexicographic order
    (INF=0, affine points 1..28) -> bijection sigma between discrete logs and labels. Cipher works in log space:
    p = sigma(sigma^-1(c) - k)  and the reverse  p = sigma^-1(sigma(c) - k), for 60 core streams.
First 100 runes of every unsolved unit (restart) + the continuous text. Threshold as before: best 45-window > -6.0."""
import sys,numpy as np; sys.path.insert(0,'..')
from ec29 import curves, anom, add, INF, p
from fast import qs; from units import units; from streams import all_streams
U=units(); C=[np.array(c[:100]) for _,c in U]; cat=[x for _,c in U for x in c][:100]; C.append(np.array(cat)); L=100
best=[-99,None]; hits=[]
def run(K,names,label):
    for ui,c in enumerate(C):
        k=K[:,:len(c)]
        for m,P in (("c-k",c-k),("c+k",c+k),("inv-k",28-c-k),("inv+k",28-c+k)):
            f,w=qs(P%29); i=int(w.argmax())
            if w[i]>best[0]: best[:]=[float(w[i]),(label,ui,names[i],m)]
            hits.extend((label,ui,names[j],m,float(w[j])) for j in np.where(w>-6.0)[0])
# (A)
rows=[];names=[]
for (a,b),pts in curves.items():
    for G in pts:
        xs=[];ys=[];P=INF
        while len(xs)<L:
            P=add(P,G,a)
            if P is INF: xs.append(0); ys.append(0)
            else: xs.append(P[0]); ys.append(P[1])
        xs=np.array(xs);ys=np.array(ys)
        for kind,v in (("x",xs),("y",ys),("x+y",(xs+ys)%p),("x-y",(xs-ys)%p)):
            rows.append(v); names.append(f"E({a},{b}) G={G} {kind}")
K=np.array(rows); print("(A) EC streams:",len(K))
for s in range(0,len(K),20000): run(K[s:s+20000],names[s:s+20000],"A")
print("(A) best",best,"hits",len(hits))
# (B)
S=all_streams(); core=[n for n in S if not n.startswith("lin ")]+[f"lin 0*i+{b}" for b in range(29)]+[f"lin 1*i+{b}" for b in range(29)]
KC=np.array([S[n][:L] for n in core])
nb=0
for (a,b) in anom:
    pts=curves[(a,b)]; lab={pt:i+1 for i,pt in enumerate(sorted(pts))}; lab[INF]=0
    for G in pts:
        sig=np.zeros(29,int); P=INF
        for d in range(29): sig[d]=lab[P]; P=add(P,G,a)   # sigma: log -> label
        inv=np.argsort(sig)
        for dirn,(fwd,bwd) in (("log",(inv,sig)),("lab",(sig,inv))):
            for ui,c in enumerate(C):
                cl=fwd[c]; k=KC[:,:len(c)]
                for m,P2 in (("-k",bwd[(cl-k)%29]),("+k",bwd[(cl+k)%29])):
                    f,w=qs(P2); i=int(w.argmax()); nb+=len(k)
                    if w[i]>best[0]: best[:]=[float(w[i]),("B",(a,b),G,dirn,ui,core[i],m)]
                    hits.extend(("B",(a,b),G,dirn,ui,core[j],m,float(w[j])) for j in np.where(w>-6.0)[0])
print("(B) sigma-alphabet decrypts:",nb,"| overall best",best,"| hits",len(hits))
for h in hits[:10]: print(h)
