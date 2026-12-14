# Reuse address construction from template audit, without repeating holdout search.
exec(open('/mnt/data/roots_stirling_template.py').read().split('# 48 Euclidean orientations')[0])
# Six full (nonzero) orbit classes, group eight cubes by the insertion labels, test the fixed 809 direction.
ks=sorted(C); fam=np.array([tuple(j for j,p in k) for k in ks]); uf=sorted(set(map(tuple,fam))); lab=np.array([uf.index(tuple(f)) for f in fam]);dst=(1+809*(X-1))%N
B=10000; rng=np.random.default_rng(1729809); ids=[];off=0
for p in P:ids.append(np.flatnonzero(p!=0)+off);off+=len(p)
def stats(r):
 e=((r[X]==r[dst])&(r[X]!=0)).sum(1); return np.bincount(lab,weights=e,minlength=6).astype(int)
o=stats(R);null=[]
for _ in range(B):
 r=R.copy()
 for j in ids:r[j]=rng.permutation(r[j])
 null.append(stats(r))
null=np.array(null);m=null.mean(0);sd=null.std(0);print('family label permutation observed expected')
for f,a,b in zip(uf,o,m):print(f,perm([(i,0) for i in f]),a,round(b,3))
print('max standardized corrected tail',sum(((null-m)/sd).max(1)>=((o-m)/sd).max()),B)
# condition approximately on total observed matches; multinomial calibrated to observed means
s=rng.multinomial(int(o.sum()),m/m.sum(),size=B); exp=o.sum()*m/m.sum(); chi=lambda x:((x-exp)**2/exp).sum(-1);print('conditional heterogeneity',chi(o),sum(chi(s)>=chi(o)),B)
