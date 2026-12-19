"""R38. Pass pinned 009_branches/section.json and 013_cuneiform/section.json."""
import json,hashlib,sys
from pathlib import Path
import numpy as np
ab="ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ"
def get(path,digest):
    obj=json.loads(Path(path).read_text(encoding="utf-8"))
    assert hashlib.sha256(json.dumps(obj,sort_keys=True).encode()).hexdigest()==digest
    return [np.array([ab.index(c) for c in p["text"] if c in ab]) for p in obj["pages"]]
r=get(sys.argv[1],"9d9aff83af1709fd19e9ce8d9987e64b562ce05f28eaae40089673e8b7771912")
c=get(sys.argv[2],"e2c92f4e2803b17b8ffcdb9ac4c0614f5c60230b37eb30089d1b278d6ed8b2da")
rs=np.array(list(map(len,r)));cs=np.array(list(map(len,c)))
print("page counts",rs,cs,"differences",rs-cs)
R=np.concatenate(r).reshape(247,7)
C=np.concatenate(c).reshape(240,7)
audio=np.array([[7,375,236,190,27,17,181],[351,223,14,47,293,98,7],[456,232,121,114,72,23,15],[16,65,270,331,270,65,16],[15,23,72,114,121,232,456],[7,98,293,47,14,223,351],[181,17,27,190,236,375,7]])
assert np.all(audio.sum(0)==1033) and np.all(audio.sum(1)==1033) and audio.trace()==np.fliplr(audio).trace()==1033
print("audio total",audio.sum(),"row mod",1033%29)
rng=np.random.default_rng(3301)

def search(B):
    result=[]
    for vertical in [1,-1]:
        for horizontal in [1,-1]:
            a=B[::vertical,::horizontal]
            # Each row has 7 differences. Count the phase of each difference.
            def hist(x):
                counts=np.bincount((x+29*np.arange(240)[:,None]).ravel(),minlength=240*29).reshape(240,29)
                return np.vstack((np.zeros(29,dtype=int),counts.cumsum(0)))
            early=hist((R[:240]-a)%29)
            late=hist((R[7:]-a)%29)
            s=early+late[-1]-late
            k,m=np.unravel_index(s.argmax(),s.shape)
            result.append((int(s[k,m]),int(k),int(m),vertical,horizontal))
    return max(result)
planted=(np.delete(R,np.arange(100,107),axis=0)+11)%29
assert search(planted)[0]==1680
damaged=planted.copy()
damaged.ravel()[:100]=(damaged.ravel()[:100]+1)%29
assert search(damaged)[0]>=1580
observed=search(C)
null=np.array([search(np.roll(C.ravel(),i).reshape(C.shape))[0] for i in range(1680)])
print("deletion planted",search(planted),"perturbed",search(damaged))
print("deletion actual","score,row,offset,vertical,horizontal",observed)
print("deletion rotations",np.quantile(null,[0,.5,.95,1]),int(sum(null>=observed[0])),len(null))

variants=np.unique(np.array([(s*np.rot90(a,i)).ravel()%29 for s in (1,-1) for a in (audio,audio.T) for i in range(4)]),axis=0)
print("distinct audio transforms including sign",len(variants))
def tile_matrix(A):
    return np.lib.stride_tricks.sliding_window_view(A,(7,7)).reshape(-1,49)
def tiles(A):
    T=tile_matrix(A)
    # constant offset fit separately per tile and per audio transform
    q=(T[:,None,:]-variants)%29
    n=len(q)*len(variants)
    h=np.bincount((q.reshape(n,49)+29*np.arange(n)[:,None]).ravel(),minlength=n*29).reshape(len(T),len(variants),29)
    i,j,k=np.unravel_index(h.argmax(),h.shape)
    m=T.reshape(-1,7,7)
    row=m.sum(2)%29
    col=m.sum(1)%29
    eq=((row==row[:,:1]).all(1)&(col==row[:,:1]).all(1))
    return int(h[i,j,k]),int(i),int(j),int(k),int(eq.sum())

for name,A in [("roots",R),("cuneiform",C)]:
    planted=A.copy()
    planted[40:47]=(audio+12)%29
    assert tiles(planted)[0]==49
    o=tiles(A)
    null=np.array([tiles(rng.permuted(A,axis=0))[0] for _ in range(500)])
    print(name,"tiles actual",o,"planted",tiles(planted),"null median/95/max",np.quantile(null,[.5,.95,1]),"upper",int(sum(null>=o[0])))

if len(sys.argv)<4:sys.exit()
# R31 score training and independent solved reference.
import math
root=Path(sys.argv[3])/"liber_primus"
D={str(i):json.loads(next(root.glob(f"{i:03d}_*/section.json")).read_text(encoding="utf-8")) for i in [0,1,2,3,4,5,6,7,16,17]}
assert hashlib.sha256(json.dumps(D,sort_keys=True).encode()).hexdigest()=="eb1efad0417756536a0fd3a67974e9cb692f383606ac5388d27e5f2818f32da4"

def arr(t):return np.array([ab.index(c)for c in t if c in ab])
sol={}
for n in [0,1,2,3,4,5,6,16,17]:
 sec=D[str(n)]; a=arr(''.join(p['text']for p in sec['pages']))
 for f in sec['transformers']:
  if f['type']=='AtbashTransformer':a=28-a
  elif f['type']=='ShiftTransformer':a=(a+3)%29
  else:
   mask=~np.isin(np.arange(len(a)),f['interrupt_indices'])
   key=arr(f['key']) if 'key' in f else np.array([i-1 for i in range(2,1500) if all(i%j for j in range(2,math.isqrt(i)+1))])
   a[mask]=(a[mask]-np.resize(key,mask.sum()))%29
 sol[n]=a
ct=sum(np.bincount(a[:-1]*29+a[1:],minlength=841).reshape(29,29) for k,a in sol.items() if k<7)
f=(ct.sum(0)+1)/(ct.sum()+29);log=np.log((ct+8*f)/(ct.sum(1)[:,None]+8))
def score(y):return log[y[...,:-1],y[...,1:]].mean(-1)

def inv(A):
    n=len(A)
    a=np.column_stack((A,np.eye(n,dtype=int)))%29
    rank=0
    for j in range(n):
        u=np.flatnonzero(a[rank:,j])
        if not len(u):continue
        i=u[0]+rank
        a[[i,rank]]=a[[rank,i]]
        a[rank]=a[rank]*pow(int(a[rank,j]),-1,29)%29
        f=a[:,j].copy()
        f[rank]=0
        a=(a-f[:,None]*a[rank])%29
        rank+=1
    return rank,a[:,n:] if rank==n else None
rank,I=inv(audio)
print("audio rank",rank)
if I is None:sys.exit()
assert np.array_equal(audio@I%29,np.eye(7,dtype=int))
print("inverse row sum",I.sum(1)%29,"inverse column sum",I.sum(0)%29)
matrices=np.unique(np.array([np.rot90(a,j) for m in [audio%29,I] for a in [m,m.T] for j in range(4)]),axis=0)
def linear(y):
    best=(-100.,None,None)
    n=0
    for direction in [1,-1]:
        for start in range(7):
            z=y[::direction][start:]
            z=z[:len(z)//7*7].reshape(-1,7)
            p=(z[None]@matrices%29).reshape(len(matrices),-1)
            sc=score(p)
            i=sc.argmax()
            n+=len(sc)
            if sc[i]>best[0]:best=(float(sc[i]),(direction,start,int(i)),p[i])
    return best,n
p=sol[17][:len(sol[17])//7*7]
plant=(p.reshape(-1,7)@I%29).ravel()
out,_=linear(plant)
print("solved",score(sol[16]),score(sol[17]),"planted exact",score(p),score(plant),out[:2])
assert np.array_equal(plant.reshape(-1,7)@audio%29,p.reshape(-1,7))
for name,A in [("roots",R),("cuneiform",C)]:
    best,n=linear(A.ravel())
    null=np.array([linear(np.roll(rng.permutation(A,axis=0).ravel(),rng.integers(7)))[0][0] for _ in range(200)])
    print(name,"raw",score(A.ravel()),"linear",best[:2],"models",n,"controls",int(sum(null>=best[0])),len(null),np.quantile(null,[0,.5,.95,1]))
