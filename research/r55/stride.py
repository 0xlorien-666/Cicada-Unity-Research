# source parsing from check.py, without running its tests
exec(open('r55/check.py').read().split('for filename,blob,offset')[0])
from itertools import combinations
w=[(int(a),sig(x[a:z])) for a,z in zip(b,b[1:]) if z-a==3];p=defaultdict(list)
for i,(a,s) in enumerate(w):p[s].append(i)
pairs=np.array([q for v in p.values() for q in combinations(v,2)])
loc=np.array([a for a,s in w]);d0=np.abs(loc[pairs[:,1]]-loc[pairs[:,0]])
ij=np.array(list(combinations(range(len(pairs)),2)))
g0=np.gcd(d0[ij[:,0]],d0[ij[:,1]]).max()
rng=np.random.default_rng(1729);N=100000
r=np.array([rng.permutation(len(loc)) for _ in range(N)])
d=np.abs(loc[r[:,pairs[:,1]]]-loc[r[:,pairs[:,0]]]);g=np.gcd(d[:,ij[:,0]],d[:,ij[:,1]]).max(axis=1)
print('distances',d0.tolist(),'max pairwise gcd',g0,'null median',np.median(g),'family tail',(1+(g>=g0).sum())/(N+1))
print('fixed count multiples209',int((d0%209==0).sum()),'fixed tail',(1+((d%209==0).sum(1)>=2).sum())/(N+1),'post hoc')
for start,target in [(376,(219,58)),(1033,(185,51))]:
 print('progression target',start,target)
 for a in range(start%209,len(x)-2,209):
  if a in [376,585,1033,1451]:continue
  whole=(a in b and a+3 in b and a+1 not in b and a+2 not in b)
  print(a,whole,sig(x[a:a+3]))
obs=0;null=np.zeros(N,int);n=0
for k,(y,c) in R.items():
 if k=='009_branches':continue
 w=[(int(a),sig(y[a:z])) for a,z in zip(c,c[1:]) if z-a==3];p=defaultdict(list)
 for i,(a,s) in enumerate(w):p[s].append(i)
 q=np.array([z for v in p.values() for z in combinations(v,2)]).reshape(-1,2)
 if len(q)==0:continue
 loc=np.array([a for a,s in w]);actual=((loc[q[:,1]]-loc[q[:,0]])%209==0).sum();obs+=actual;n+=len(q)
 r=np.array([rng.permutation(len(loc)) for _ in range(N)])
 dz=loc[r[:,q[:,1]]]-loc[r[:,q[:,0]]];null+=(dz%209==0).sum(1)
 print('holdout',k,'multiples209',actual,'eligible',len(q))
print('Pooled fixed stride holdout',obs,'of',n,'expected',null.mean(),'tail',(1+(null>=obs).sum())/(N+1))
