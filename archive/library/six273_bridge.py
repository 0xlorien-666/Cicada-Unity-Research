from pathlib import Path
exec(Path(__file__).with_name('lp1_branches_followup.py').read_text().split('T={')[0])
from collections import Counter
pages={p['number']:r for i in range(7,18) for p,t,r in page_arrays(i)}
nums=[p for p,r in pages.items() if len(r)==273]; X=np.array([pages[p] for p in nums]); rng=np.random.default_rng(421273)
print('arithmetic',273%29,273**2%29,6*273,(6*273)%29,sp.isprime(6*273-1),sp.primepi(1637),math.gcd(273,420),sp.primitive_root(421),sp.primepi(2029))
print('wing sentence sums verify',[(len(seq(t)),int(gp[seq(t)].sum())) for t in re.split(r'\.+',''.join(p['text'] for p in d[12][1]['pages'])) if len(seq(t)) and sp.isprime(int(gp[seq(t)].sum()))])
# 21-length transforms across 13 blocks in each page, field 421, both physical orientations
w=pow(int(sp.primitive_root(421)),20,421); W=np.array([[pow(w,i*j,421) for j in range(21)] for i in range(21)])
print('21st root',w,sp.n_order(w,421))
T=[279,1033,1229,2262,421,308]
def evals(x):
 p=gp[x]; ss=[]
 for m in (p.reshape(6,13,21),p.reshape(6,21,13).transpose(0,2,1)):
  z=m@W%421; k=z[:,:,1:]==0;ss.extend([int(k.sum()),int((k.sum((0,1))>=2).sum())]);
 for m in (p.reshape(6,39,7),p.reshape(6,7,39).transpose(0,2,1)):
  s=m.sum(2); ss.extend([int((s==279).sum()),int(np.isin(s,T).sum())])
 return np.array(ss)
obs=evals(X); B=4999; count=np.zeros_like(obs); mean=np.zeros(len(obs));
for _ in range(B):
 y=X.copy()
 for i in range(6):
  ix=np.flatnonzero(X[i]!=0); y[i,ix]=rng.permutation(X[i,ix])
 v=evals(y); count+=v>=obs; mean+=v
print('stats: 21block zeros, repeated harmonic count (row then col), 7block sum279 count, all target count (row then col)');print('obs',obs,'mean',mean/B,'exceed',count,'/',B)
# page 17 and 41 aligned matches; compare other pairs chosen by matching 17/41 and use exact F-fixed controls, not postselected max.
a,b=X[1],X[4]; match=np.flatnonzero(a==b)+1;print('17/41 exact match positions',match.tolist(),'F matches',int(np.sum((a==b)&(a==0))))
# all full-length counts, count group relationships to all authentic wing primes, difference -1 or +1
wings=[1109,9227,587,1637,2203,2029,3571]; g=Counter(map(len,pages.values())); print('equal page length groups (>=2), multiplied length',[(n,k,n*k) for n,k in g.items() if k>=2]);print('group sum near wing prime',[(n,k,n*k,t) for n,k in g.items() if k>=2 for t in wings if abs(n*k-t)<=1]);
# use all counts with same sum? not independent significance, only bookkeeping
