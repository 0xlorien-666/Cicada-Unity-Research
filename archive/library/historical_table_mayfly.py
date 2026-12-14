from pathlib import Path
exec(Path(__file__).with_name('lp1_branches_followup.py').read_text().split('T={')[0])
from itertools import product
rng=np.random.default_rng(2013)
p=ps[:464]; H=np.arange(29)>=20
print('file-size arithmetic (sizes reported in user inventory, bytes not inspected)')
for n in [4010732,3992970,118818811,1183811,3368,118818811-1183811,4010732-3992970]:
 print(n,sp.factorint(n),oct(n),hex(n),'prime index',sp.primepi(n) if sp.isprime(n) else '-')
print('table missing sum',p[20:200].sum(),'retained sum',p[:20].sum()+p[200:].sum())
print('10-wide missing column sums',p[20:200].reshape(18,10).sum(0).tolist())
print('pause columns missing rectangle',p[23:200:10].tolist(),'sum',sum(p[23:200:10]))
print('pause row delta',464-174,(464-174)//10)
# Validate block reversal/rotation with masked boundary, varying only simple pre-specified operations.
# score by pointwise log bigram likelihood adjusted for unigram; training on solved sections, excluding self on controls.
P=[r for _,_,r in page_arrays(11)]
def model(r,mask,attach,mode):
 cut=np.flatnonzero(mask[r])+attach;cut=np.unique(np.r_[0,cut,len(r)]);out=[]
 for j,(lo,hi) in enumerate(zip(cut,cut[1:])):
  v=r[lo:hi];n=len(v)
  if mode=='reverse':v=v[::-1]
  elif mode=='alternate reverse' and j%2:v=v[::-1]
  elif mode=='A reverse' and n and v[0]<10:v=v[::-1]
  elif mode=='B reverse' and n and 10<=v[0]<20:v=v[::-1]
  elif mode=='rotate +1':v=np.roll(v,1)
  elif mode=='rotate -1':v=np.roll(v,-1)
  elif mode=='even odd':v=np.r_[v[::2],v[1::2]]
  elif mode=='odd even':v=np.r_[v[1::2],v[::2]]
  out.extend(v)
 return np.array(out,int)
masks=[H,(np.arange(29)>=20)&(np.arange(29)<26),np.arange(29)>=26]
labels=list(product(range(3),[0,1],['reverse','alternate reverse','A reverse','B reverse','rotate +1','rotate -1','even odd','odd even']))
c=np.full((29,29),.5)
for i in solved:
 r=decode(i);np.add.at(c,(r[:-1],r[1:]),1)
L=np.log(c/c.sum(1,keepdims=True))-np.log(c.sum(0)/c.sum())
def score(r):return L[r[:-1],r[1:]].sum()
def test(pages):
 baseline=sum(score(r) for r in pages); n=sum(len(r)-1 for r in pages)
 return np.array([(sum(score(model(r,masks[m],a,mode)) for r in pages)-baseline)/n for m,a,mode in labels])
train=test(P[:2]); held=test(P[2:]); j=train.argmax();print('Mayfly separator transpositions',len(labels),'chosen on pp23-24',labels[j],'train improvement',train[j],'test pp25-26',held[j],'overall',test(P).max(),flush=True)
N=199;hits=0;trhits=0
for _ in range(N):
 q=[]
 for r in P:
  x=r.copy();ix=np.flatnonzero(x!=0);x[ix]=rng.permutation(x[ix]);q.append(x)
 t=test(q[:2]);v=test(q[2:]);hits+=v[t.argmax()]>=held[j];trhits+=t.max()>=train[j]
print('Mayfly shuffle full selection controls train',trhits,'holdout',hits,'/',N,flush=True)
# gap-length distribution and book-wide exact mask spacing under page shuffle; global max across sections and 1..10 lags.
Pall=[[r for _,_,r in page_arrays(i)] for i in range(7,16)]
def stats(pg):
 return np.array([sum(np.sum(H[r[:-k]]&H[r[k:]]) for r in pg if len(r)>k) for k in range(1,11)])
obs=np.array([stats(pg) for pg in Pall]);N=999;null=[]
for _ in range(N):
 q=[]
 for pg in Pall:
  t=[]
  for r in pg:
   x=r.copy();ix=np.flatnonzero(x!=0);x[ix]=rng.permutation(x[ix]);t.append(x)
  q.append(stats(t))
 null.append(q)
null=np.array(null);mu=null.mean(0);sd=null.std(0);z=(obs-mu)/sd;zz=(null-mu)/sd;j=np.unravel_index(np.argmax(abs(z)),z.shape)
print('bookwide strongest missing-mask lag',j[0]+7,j[1]+1,'observed',obs[j],'expected',mu[j],'z',z[j],'global max control',sum(np.max(abs(zz),axis=(1,2))>=abs(z[j])),'/',N)
print('Mayfly lag 1..10',obs[4].tolist(),mu[4].round(2).tolist(),z[4].round(3).tolist())
