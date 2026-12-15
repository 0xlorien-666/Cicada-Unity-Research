"""Elliptic curves over F_29 (29 = size of the rune alphabet).
1) Enumerate every non-singular curve y^2 = x^3 + a x + b (mod 29), count points, find ANOMALOUS curves (#E = 29),
   whose point group is cyclic of order 29 - i.e. isomorphic to the rune alphabet itself.
2) Build keystreams from scalar multiples kG: x(kG), y(kG), (x+y), and the 'point index' walk.
3) Five-dot conic: the unique conic through the 5 dots on page 7 - ellipse or not?"""
import sys, collections; sys.path.insert(0,'..')
p=29; INF=None
def add(P,Q,a):
    if P is INF: return Q
    if Q is INF: return P
    (x1,y1),(x2,y2)=P,Q
    if x1==x2 and (y1+y2)%p==0: return INF
    l=((3*x1*x1+a)*pow(2*y1,-1,p) if P==Q else (y2-y1)*pow(x2-x1,-1,p))%p
    x3=(l*l-x1-x2)%p; return (x3,(l*(x1-x3)-y1)%p)
def points(a,b): return [(x,y) for x in range(p) for y in range(p) if (y*y-(x**3+a*x+b))%p==0]
curves={}
for a in range(p):
    for b in range(p):
        if (4*a**3+27*b*b)%p: curves[(a,b)]=points(a,b)
cnt=collections.Counter(len(v)+1 for v in curves.values())
print("non-singular curves:",len(curves)," #E distribution:",dict(sorted(cnt.items())))
anom=[k for k,v in curves.items() if len(v)+1==29]
print("ANOMALOUS (#E=29) curves:",len(anom), anom[:12])
def stream(a,G,L,kind):
    out=[];P=INF;k=0
    while len(out)<L:
        P=add(P,G,a); k+=1
        if P is INF: out.append(0) if kind!="skipinf" else None; continue
        x,y=P; out.append({"x":x,"y":y,"x+y":(x+y)%p,"x-y":(x-y)%p,"skipinf":x}[kind])
    return out[:L]
if __name__=="__main__":
    a,b=anom[0]; G=curves[(a,b)][0]
    print("example anomalous curve a=%d b=%d, G=%s, multiples:"%(a,b,G),[add(G,G,a)], "order check:",
          sum(1 for _ in range(1)) )
    P=INF
    for k in range(1,30): P=add(P,G,a)
    print("29*G =",P)
