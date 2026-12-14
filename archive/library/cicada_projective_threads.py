import numpy as np, sympy as sp, zipfile, hashlib
from collections import Counter
from pathlib import Path
import pandas as pd
p=29
A=np.array([[11,12,28],[3,24,10],[11,27,23]],dtype=np.int64)
B=np.array([[0,10,6],[25,9,11],[6,6,20]],dtype=np.int64)
P=np.array([(1,i,j) for i in range(p) for j in range(p)]+[(0,1,i) for i in range(p)]+[(0,0,1)])
lookup={tuple(v):i for i,v in enumerate(P)}
def norm(v):
 v=tuple(int(i)%p for i in v);u=next(i for i in v if i);return tuple(i*pow(u,-1,p)%p for i in v)
def perm(M):return np.array([lookup[norm(M@v)] for v in P])
def cycles(q):
 seen=set();out=[]
 for i in range(len(q)):
  if i in seen:continue
  c=[]
  while i not in seen:seen.add(i);c.append(i);i=int(q[i])
  out.append(c)
 return out
for name,M in [('even',A),('odd',B),('EO',A@B),('OE',B@A)]:
 q=perm(M);print(name,'matrix',M%p,'cycles',Counter(map(len,cycles(q))), 'fixed',[tuple(P[i]) for i in range(len(q)) if q[i]==i], 'invariant line coefficients',[tuple(P[i]) for i,j in enumerate(perm(M.T)) if i==j], 'charpoly',sp.factor(sp.Matrix(M%p).charpoly().as_expr(),modulus=p))
# Relative orientation control for the original 5x5 matrices.
W=sp.Matrix([[272,138,341,131,151],[366,199,130,320,18],[226,245,91,245,226],[18,320,130,199,366],[151,131,341,138,272]])
I=sp.Matrix([[434,1311,312,278,966],[204,812,934,280,1071],[626,620,809,620,626],[1071,280,934,812,204],[966,278,312,1311,434]])
U=sp.eye(5);one=sp.ones(5,1);Q=sp.Matrix.hstack(one,*[U[:,i]+U[:,4-i]-2*U[:,2] for i in range(2)],*[U[:,i]-U[:,4-i] for i in range(2)])
def block(M):
 X=Q.inv()*M*Q;return [X[1:3,1:3],X[3:5,3:5]]
def orientations(M):return [M,M[:,::-1],M.T,M.T[:,::-1]]
def fixed(M):
 a,b,c,d=map(int,M);return {x for x in range(p) if (c*x*x+(d-a)*x-b)%p==0}|({p} if c%p==0 else set())
print('orientation common fixed point grid: counts')
for w in orientations(W):
 print([len(fixed(block(w)[0]*block(i)[0])&fixed(block(w)[1]*block(i)[1])) for i in orientations(I)])
# Projective multiplication control: random invertible traceless matrices, as in prior block audit.
rng=np.random.default_rng(20261213);N=30000
Id=np.eye(3,dtype=np.int64)
def det(m):
 a,b,c=m[:,0,0],m[:,0,1],m[:,0,2];d,e,f=m[:,1,0],m[:,1,1],m[:,1,2];g,h,i=m[:,2,0],m[:,2,1],m[:,2,2];return (a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g))%p
def sample(n):
 out=[];k=0
 while k<n:
  m=rng.integers(0,p,(n-k+100,3,3));m[:,2,2]=(-m[:,0,0]-m[:,1,1])%p;m=m[det(m)!=0];out.append(m);k+=len(m)
 return np.concatenate(out)[:n]
def power(M,n):
 out=np.broadcast_to(Id,M.shape).copy()
 while n:
  if n&1:out=out@M%p
  M=M@M%p;n//=2
 return out
def scalar(m):return (m[:,0,0]!=0)&np.all(m==m[:,0,0,None,None]*Id,axis=(1,2))
def singer(m):return scalar(power(m,871))&~scalar(power(m,67))&~scalar(power(m,13))
X,Y=sample(N),sample(N);hits=singer(X@Y%p);print('random traceless pairs',N,'Singer',hits.sum(),hits.mean())
# Conditional null: keep each exact block, randomly change relative basis by conjugating B.
def sample_general(n):
 out=[];k=0
 while k<n:
  m=rng.integers(0,p,(n-k+100,3,3));m=m[det(m)!=0];out.append(m);k+=len(m)
 return np.concatenate(out)[:n]
G=sample_general(N);Ginv=power(G,29**3*(29**3-1)*(29**2-1)*(29-1)-1) # GL order -1
assert np.all(G@Ginv%p==Id)
h=singer(A@G@B@Ginv%p);print('relative conjugation control',N,'Singer',h.sum(),h.mean())
# Prime clock calibration: test direct readouts and audio-controlled 29-state scheduling.
path=Path(__file__).parent/'cicada_work/cicada5-research.zip'
with zipfile.ZipFile(path) as z:df=pd.read_csv(z.open('cicada5/geom/glyph_map.csv')).sort_values(['page','line','pos'])
ct=df[df.page==56].rune.to_numpy(); alphabet='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ';assert hashlib.sha256(''.join(alphabet[i] for i in ct).encode()).hexdigest()=='c7fbf793ff74c949c7e250d1ed4e9d420a48f4ceef604dc00b10f02971c6bb6e'
key=(np.array(list(sp.primerange(2,1000)))[:84]-1)%p
prime=np.array(list(sp.primerange(2,110))); allprime=np.array(list(sp.primerange(2,10000)))
# All 871 seeds, both directions of each of 4 orbit generators.
# 8 orbit patterns * 871 * 10 direct readouts. For scheduling, coordinate parity selects E/O,
# E/T, O/T or E/O/T by residue mod 3. Test fixed initial wheel addresses 0,4,25 (not fit all 29).
ops={'E':lambda x:-3*x%p,'O':lambda x:(9*x+6)%p,'T':lambda x:(x+6)%p}
train_best=-1; best_full=-1; held=[];desc=[]; total=0
# track actual selection by training only; report all tied held-out scores.
def evaluate(v,label):
 global train_best,best_full,held,desc,total
 total+=v.shape[0];match=v%p==key; tr=match[:,:42].sum(1);te=match[:,42:].sum(1);full=tr+te
 idx=int(full.argmax())
 if full[idx]>best_full:best_full=int(full[idx]);best_label[0]=(label,idx,int(tr[idx]),int(te[idx]))
 m=int(tr.max())
 if m>train_best:train_best=m;held=[];desc=[]
 if m==train_best:
  ii=np.flatnonzero(tr==m);held.extend(te[ii].tolist());desc.extend([(label,int(i)) for i in ii])
best_label=[None]
for n,M in [('even',A),('odd',B),('EO',A@B),('OE',B@A)]:
 base=perm(M)
 for direction,pe in [('forward',base),('inverse',np.argsort(base))]:
  orbit=np.empty((len(P),84),int);orbit[:,0]=np.arange(len(P))
  for t in range(1,84):orbit[:,t]=pe[orbit[:,t-1]]
  coord=P[orbit]
  for j in range(3):
   x=coord[:,:,j];evaluate(x,(n,direction,'coord',j));evaluate(prime[x]-1,(n,direction,'coord totient',j))
  evaluate(orbit,(n,direction,'ordinal mod29'));evaluate(allprime[orbit]-1,(n,direction,'ordinal prime totient'))
  for j in (1,2):
   x=coord[:,:,j]
   for selectors in [('E','O'),('E','T'),('O','T'),('E','O','T')]:
    for seed in [0,4,25]:
     y=np.empty_like(x);y[:,0]=seed
     for t in range(1,84):
      choose=x[:,t-1]%len(selectors); old=y[:,t-1];y[:,t]=np.choose(choose,[ops[s](old) for s in selectors])
     evaluate(y,(n,direction,j,selectors,seed,'wheel'));evaluate(prime[y]-1,(n,direction,j,selectors,seed,'wheel totient'))
print('key candidates',total,'full best',best_full,best_label[0],'training best',train_best,'held-out scores',Counter(held),'ties',len(held),'first selected',desc[:3])
# Singer difference set on the line at infinity. Cycle order begins at (1,0,0).
S=perm(A@B); cyc=cycles(S)[0]; v=P[cyc]; mask=v[:,0]==0; D=np.flatnonzero(mask)
print('line at infinity offsets',D.tolist())
counts=np.bincount(((D[:,None]-D[None,:])%871).ravel(),minlength=871)
assert counts[0]==30 and np.all(counts[1:]==1)
F=np.fft.fft(mask.astype(float));print('difference multiplicities',Counter(counts),'DFT nonzero min/max',abs(F[1:]).min(),abs(F[1:]).max(),'DC',F[0])
# Test geometric clock markers against five F's on known page, all cyclic phases.
mat=mask[(np.arange(871)[:,None]+np.arange(len(ct))[None,:])%871].astype(np.int8)
fpos=np.flatnonzero(ct==0);overlap=mat[:,fpos].sum(1);print('page56 F positions',fpos.tolist(),'maximum overlap',overlap.max(),'hist over phases',Counter(overlap),'phases marking exactly true F and no other F',np.sum((mat[:,56]==1)&(overlap==1)))
N=10000;test=[]
for _ in range(N):test.append(mat[:,rng.choice(len(ct),len(fpos),replace=False)].sum(1).max())
print('random 5 position control',Counter(test),'empirical tail',np.mean(np.array(test)>=overlap.max()))
