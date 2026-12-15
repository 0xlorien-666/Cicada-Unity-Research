"""Find the five-dot clusters on LP2 pages 7, 23, 56 and test whether they are the same figure
under rotation / reflection / scaling (Procrustes on all point matchings)."""
import glob, itertools, numpy as np
from PIL import Image
from scipy import ndimage
L="/home/claude/up/tools/cicada_tools-main/liber_primus/"
def dots(n):
    im=np.array(Image.open(glob.glob(L+f"*/{n}.jpg")[0]).convert('L'))<100
    lab,k=ndimage.label(im); out=[]
    for i,sl in enumerate(ndimage.find_objects(lab),1):
        h=sl[0].stop-sl[0].start; w=sl[1].stop-sl[1].start
        area=(lab[sl]==i).sum()
        if 25<h<80 and 25<w<80 and abs(h-w)<8 and area>0.7*h*w*0.785:
            out.append(ndimage.center_of_mass(lab==i) if False else ((sl[0].start+sl[0].stop)/2,(sl[1].start+sl[1].stop)/2))
    return np.array([(x,y) for y,x in out])
def norm(P): P=P-P.mean(0); return P/np.sqrt((P**2).sum())
def match(A,B):
    best=(9,None)
    for perm in itertools.permutations(range(5)):
        Bp=norm(B[list(perm)]); An=norm(A)
        for refl in (False,True):
            X=An*[ -1,1] if refl else An
            U,s,Vt=np.linalg.svd(X.T@Bp); R=U@Vt
            d=np.sqrt(((X@R-Bp)**2).sum())
            if d<best[0]: best=(d,(perm,refl,np.degrees(np.arctan2(R[0,1],R[0,0]))))
    return best
D={n:dots(n) for n in (7,23,56)}
for n,p in D.items(): print(n,len(p),p.round().tolist())
# NOTE: the Procrustes block below can return an improper rotation, so ignore its angle/reflection labels.
# The exact check is the coordinate test at the end.
for a,b in itertools.combinations(D,2):
    if len(D[a])==5==len(D[b]): print(a,b,"procrustes dist %.3f"%match(D[a],D[b])[0],match(D[a],D[b])[1])
rng=np.random.default_rng(5); null=[match(rng.random((5,2)),rng.random((5,2)))[0] for _ in range(300)]
print("random 5-point sets: median %.3f, 1st pct %.3f"%(np.median(null),np.percentile(null,1)))

def same(P,Q,tol=3): return all(min(np.hypot(*(p-q)) for q in Q)<=tol for p in P)
p=D[7]
print("23 == 7 flipped top-bottom  :", same(np.c_[p[:,0],3675-p[:,1]],D[23]))
print("56 == 7 flipped left-right  :", same(np.c_[2402-p[:,0],p[:,1]-419],D[56]))
