from pathlib import Path
exec(Path(__file__).with_name('lp1_branches_followup.py').read_text().split('T={')[0])
from itertools import combinations
P={p['number']:r for i in range(7,18) for p,t,r in page_arrays(i)}
V={n:gp[v] for n,v in P.items()}
old=ps[20:200];new=ps[2268:2448]
print('intervals',[(int(x[0]),int(x[-1]),len(x),int(x.sum()),sp.factorint(int(x.sum()))) for x in [old,new]])
print('index shift',2268-20)
for name,x in [('old',old),('new',new),('difference',new-old)]:
 M=x.reshape(18,10); print(name,'rows',M.sum(1).tolist(),'cols',M.sum(0).tolist(),'cols mod29',(M.sum(0)%29).tolist(),'zero rows mod29',np.flatnonzero(M.sum(1)%29==0).tolist())
print('same residues mod29',sum(old%29==new%29),'reversed',sum(old%29==new[::-1]%29))
print('same prime gap',sum(np.diff(old)==np.diff(new)), 'of 179')
# fixed window length, compare all 180-prime intervals, not just observed.
c=np.r_[0,ps.cumsum()]; w=c[180:]-c[:-180]
for limit in [464,2448,5000]:
 x=w[:limit-179];hits=[(i+1,int(v),int(v//1637)) for i,v in enumerate(x) if v%1637==0];print('window end <=',limit,'windows',len(x),'divisible 1637',hits,'square quotients',[t for t in hits if math.isqrt(t[2])**2==t[2]])
# Known constants independently chosen before new interval analysis.
for n in [71,73,180,273,404,531,804,808,809,1440,1637,1638,1680,3301,1033,3368,3650,4070,10270,1776]:
 print('channels',n,int(sp.primepi(n)),int(sp.totient(n)),sp.factorint(n))
# Compare all equal length adjacent pairs within artwork (same rule as previous experiment).
G=[[p['number'] for p,t,r in page_arrays(i)] for i in range(7,16)]
E=[(i,len(np.r_[V[i],V[j]]),int(V[i].sum()+V[j].sum())) for g in G for i,j in zip(g,g[1:])]
for (i,n,s),(j,m,t) in combinations(E,2):
 if n!=m or abs(i-j)<=1:continue
 lo,hi=sorted([s,t]);z=ps[(ps>lo)&(ps<=hi)]; print('equal pair',i,j,n,len(z),int(z.sum()),int(z.sum())%1637)
# Cyclic prime interval streams, fit only left 404 and test same fixed choices on right 404.
# Language model from the documented solved sections, Laplace smoothed.
counts=np.ones((29,29)); marg=np.ones(29)
for i in solved:
 v=decode(i); np.add.at(counts,(v[:-1],v[1:]),1);np.add.at(marg,v,1)
log=np.log(counts/counts.sum(1,keepdims=True)); adj=log-np.log(marg/marg.sum())[None,:]
def score(v,L): return L[v[...,:-1],v[...,1:]].mean(-1)
x=np.r_[P[6],P[7]]; y=np.r_[P[21],P[22]][::-1];
R=np.random.default_rng(20261209); N=999
print('baseline',[(name,float(score(v,log)),float(score(v,adj))) for name,v in [('left',x),('right reflected',y),('solved warning',decode(0)),('solved second koan',decode(5))]])
for name,p in [('historical',old),('folded',new),('difference',new-old)]:
 streams=[]; params=[]
 for typ,k in [('prime',p),('totient',p-1),('gap',np.roll(p,-1)-p),('pi',np.searchsorted(ps,p)+1)]:
  for rev in [False,True]:
   for shift in range(180):
    q=(k[::-1] if rev else k)[(np.arange(404)+shift)%180]
    for sign in [-1,1]:streams.append(sign*q%29);params.append((typ,rev,shift,sign))
 K=np.array(streams); print('models',name,len(K))
 for metric,L in [('raw',log),('frequency adjusted',adj)]:
  j=int(np.argmax(score((x+K)%29,L))); a1=float(score((x+K[j])%29,L)); b1=float(score((y+K[j])%29,L)); ids=np.flatnonzero(y!=0); h=0
  for i in range(N):
   u=y.copy();u[ids]=R.permutation(u[ids]);h+=score((u+K[j])%29,L)>=b1
  print('fit left holdout right',name,metric,params[j],a1,b1,'control >=',h,'/',N,'raw baseline',float(score(y,L)))
