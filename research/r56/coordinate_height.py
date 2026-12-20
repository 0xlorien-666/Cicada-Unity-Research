import json, numpy as np
from PIL import Image
from scipy.spatial.distance import cdist
A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
U=json.load(open('mobius/unsolved.json'));D={p['number']:p for u in U.values() for p in u['data']['pages']}
def runs(v):
 z=np.flatnonzero(np.diff(np.r_[0,v.astype(int),0]));return list(zip(z[::2],z[1::2]))
def read(p):
 m=np.array(Image.open(f'r56/p{p}.jpg').convert('L'))[:,598:1802]<140
 r=[(y,z) for y,z in runs(m.sum(1)>10) if 100<=z-y<=130]
 ls=D[p]['text'].splitlines();print('PAGE',p,'bands',len(r),'lines',len(ls))
 if len(r)!=len(ls):return []
 coords=[];v=[];row=[];bad=[];ordinal=0
 for j,((y,z),t) in enumerate(zip(r,ls)):
  seq=[A.index(c) for c in t if c in A];n=len(seq);cols=[(a,b) for a,b in runs(m[y:z].sum(0)>2) if np.ptp(np.where(m[y:z,a:b])[0])>=80]
  if len(cols)!=n or any(c.isdigit() for c in t):
   bad.append((j+1,n,len(cols)));ordinal+=n;continue
  for (a,b),q in zip(cols,seq):coords.append((598+(a+b-1)/2,(y+z-1)/2));v.append(q);row.append(j)
  ordinal+=n
 print('accepted',len(v),'excluded rows',bad)
 return np.array(coords),np.array(v),np.array(row)
P={p:read(p) for p in [1,2,4,5,7,9,10,11,12,13,14,55]}
P={p:t for p,t in P.items() if len(t) and len(t[0])}
def pairs(a,b,s,o,same):
 q=a*np.array(s)+np.array(o);dist=cdist(q,b,metric='chebyshev');ii=np.argmin(dist,axis=1);jj=np.argmin(dist,axis=0)
 valid=[(i,j) for i,j in enumerate(ii) if jj[j]==i and dist[i,j]<=20 and (not same or i<j)]
 return np.array(valid,dtype=int).reshape(-1,2)
X=P[4][0];plant=pairs(X,X*[-1,1]+[2399,0],[-1,1],[2399,0],False);print('plant',len(plant),len(X),np.all(plant[:,0]==plant[:,1]))
assert len(plant)==len(X) and np.all(plant[:,0]==plant[:,1])
mods={'cross':[(1,1,[-1,-1],[2399,3599]),(2,2,[-1,-1],[2399,3599])],'spirals':[(p,p,[-1,1],[2399,0]) for p in [4,5,7]],'roots':[(9,10,[1,1],[0,0]),(11,12,[1,1],[0,0]),(13,14,[1,1],[0,0])],'hollow':[(55,55,[-1,1],[2399,0])]}
N=20000;rng=np.random.default_rng(3301)
def scores(a,b):return np.stack([(a==b).sum(-1),((a+b)%29==0).sum(-1),(a+b==28).sum(-1)],-1)
for name,tests in mods.items():
 observed=np.zeros(3,int);null=np.zeros((N,3),int);cnt=0
 for p,q,s,o in tests:
  if p not in P or q not in P:print('unregistered page',p,q);continue
  a,u,ar=P[p];b,v,br=P[q];ij=pairs(a,b,s,o,p==q);print('test',name,p,q,'pairs',len(ij))
  if not len(ij):continue
  i,j=ij.T;actual=scores(u[i],v[j]);observed+=actual;cnt+=len(ij)
  # shuffle positional labels within printed row
  def perm(v,r):
   z=np.tile(v,(N,1))
   for rr in np.unique(r):
    ii=np.where(r==rr)[0];z[:,ii]=rng.permuted(z[:,ii],axis=1)
   return z
  z=perm(u,ar);w=z if p==q else perm(v,br);n=scores(z[:,i],w[:,j]);null+=n
  print('actual',actual,'expected',np.round(n.mean(0),3))
 if cnt:
  sd=null.std(0);zs=(observed-null.mean(0))/np.maximum(sd,1e-9);ns=(null-null.mean(0))/np.maximum(sd,1e-9)
  print('MODULE',name,'count',cnt,'obs',observed,'mean',np.round(null.mean(0),3),'family p',(1+(ns.max(1)>=zs.max()).sum())/(N+1))
