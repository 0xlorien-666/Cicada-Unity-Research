from pathlib import Path
from collections import deque,Counter
import numpy as np
R=Path(__file__).parent
exec((R/'cicada_two_leads_audit.py').read_text().split('for name,v in')[0])
X=x.reshape(27,27)
def reflections(n,centres):
 a=np.arange(n*n);r,c=divmod(a,n)
 return [((2*y-r)%n)*n+(2*z-c)%n for y,z in centres]
def recover(n,centres,values):
 # sums over each reflection edge. BFS solve signed-offset constraints; self-edge anchors sign.
 N=n*n; rr=reflections(n,centres); edges=[[] for _ in range(N)]
 for p in rr:
  for i,j in enumerate(p):
   if i<=j:
    t=int(values[i]+values[j])%29;edges[i].append((j,t));edges[j].append((i,t))
 seen=np.zeros(N,bool);sg=np.zeros(N,int);b=np.zeros(N,int);out=np.full(N,-1,int);free=[];sizes=[]
 for i in range(N):
  if seen[i]:continue
  seen[i]=True;sg[i]=1;q=deque([i]);ids=[];root=None
  while q:
   a=q.popleft();ids.append(a)
   for j,t in edges[a]:
    if not seen[j]:seen[j]=True;sg[j]=-sg[a];b[j]=(t-b[a])%29;q.append(j)
    else:
     g=(sg[a]+sg[j])%29;rhs=(t-b[a]-b[j])%29
     if g:
      z=rhs*pow(int(g),-1,29)%29
      assert root is None or z==root;root=z
     else:assert rhs==0
  sizes.append(len(ids))
  if root is None:free.append(len(ids))
  else:out[ids]=(sg[ids]*root+b[ids])%29
 assert np.array_equal(out[out>=0],values[out>=0])
 return N-len(free),int(sum(out>=0)),dict(Counter(sizes)),dict(Counter(free))
rng=np.random.default_rng(531729)
for n,v in [(27,x),(53,rng.integers(0,29,53**2))]:
 for cc in [[(0,0)],[(0,0),(1,0)],[(0,0),(1,0),(2,0)],[(0,0),(1,0),(0,1)],[(0,0),(99%n,0),(0,110%n)],[(0,0),divmod(99,n),(divmod(110,n))]]:
  print('reflection graphs',n,cc,'rank, uniquely known, component sizes, free component sizes',recover(n,cc,v))
# A real direct symmetry prediction on ciphertext. Check all 729 half-turn centers for exact equality and modular opposite values.
# no fixed points; count each pair once. Control permutes each page's non-F values; preserves F positions.
N=729;a=np.arange(N);r,c=divmod(a,27);p=np.array(reflections(27,[(i,j) for i in range(27) for j in range(27)]));i,j=np.where(a[None,:]<p);u=np.tile(np.arange(N),(N,1))[i,j].reshape(N,-1);v=p[i,j].reshape(N,-1)
def stat(t):
 return np.array([(t[u]==t[v]).sum(1).max(), ((t[u]+t[v])%29==0).sum(1).max()])
obs=stat(x);print('all actual half-turn center maxima exact, negative',obs.tolist())
for typ in [0,1]:
 scores=(x[u]==x[v]).sum(1) if typ==0 else ((x[u]+x[v])%29==0).sum(1);k=np.argmax(scores);print('best centre',typ,divmod(int(k),27),'matches',scores[k],'of',u.shape[1])
# 1000 controls, selected maximum over 729 centers; page inventory and F positions preserved
bounds=np.cumsum([0]+[len(ix(t)) for t in pages]);groups=[np.arange(a,b)[x[a:b]!=0] for a,b in zip(bounds,bounds[1:])]
null=[]
for k in range(1000):
 y=x.copy()
 for g in groups:y[g]=rng.permutation(y[g])
 null.append(stat(y))
null=np.array(null);print('1000 null maximum means',null.mean(0).tolist(),'tails',((1+(null>=obs).sum(0))/1001).tolist())
