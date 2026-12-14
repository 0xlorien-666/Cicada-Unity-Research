from pathlib import Path
exec(Path(__file__).with_name('lp1_branches_followup.py').read_text().split('T={')[0])
from itertools import combinations
pages={p['number']:r for i in range(7,18) for p,t,r in page_arrays(i)}
nums=[p for p,r in pages.items() if len(r)==273]; X=np.array([pages[p] for p in nums]); V=gp[X]; M=V.reshape(6,7,3,13); Q=X.reshape(6,7,3,13)
print('Pages',nums,'total',V.sum(),'per page',V.sum(1).tolist())
# Freeze strided and adjacent selectors; tensor projection over row and branch.
C=M.sum((1,2)); print('13 strided sums for every page:');print(C)
print('126-rune slices across all six pages',C.sum(0).tolist())
print('same slice across pages, collisions and twin primes')
pairs=list(combinations(range(6),2)); prime_lut=np.zeros(4000,bool);prime_lut[ps[ps<4000]]=True
for i,j in pairs:
 for k in range(13):
  u,v=C[i,k],C[j,k]
  if u==v or (abs(u-v)==2 and prime_lut[u] and prime_lut[v]):print(nums[i],nums[j],k+1,int(u),int(v))
print('1127 actual 7x3 blocks:')
aa,bb=M[4,:,:,3],M[5,:,:,3];print(aa);print(bb);print('row sums',aa.sum(1),bb.sum(1),'branch sums',aa.sum(0),bb.sum(0),'same positions',np.sum(aa==bb),'multiset overlap',sum((collections.Counter(aa.ravel())&collections.Counter(bb.ravel())).values()),'sorted multiplicities equal',sorted(collections.Counter(aa.ravel()).values())==sorted(collections.Counter(bb.ravel()).values()))
print('1127 paired differences', (bb-aa).tolist());print('page41 to44, total',V[5].sum()-V[4].sum(),'outside selected slice',int(V[5].sum()-bb.sum()-V[4].sum()+aa.sum()))
# Check three 279 columns and two 421 columns for exact frequency profile matches.
for p,c in [(17,6),(25,22),(41,10),(11,35),(25,20),(11,15)]:
 i=nums.index(p);v=V[i].reshape(7,39)[:,c-1];print('target',p,c,v.tolist(),'sum',v.sum(),'index sum',sum(np.searchsorted(gp,v)+1),'sum squares',np.sum(v*v),'mod29', (v%29).tolist())
# Other compatible page: only p40 shares the 7 x 3 x k layout, with k=11. Freeze A at slice4, B at middle-column relative fraction 21/39, choose nearest centre 18 (1-based).
for p,r in pages.items():
 if len(r) and len(r)%21==0 and len(r)!=273:
  k=len(r)//21;m=gp[r].reshape(7,3*k); center=round(21/39*(3*k)); a1=m[:,[3,3+k,3+2*k]] if k>=4 else None;b1=m[:,center-2:center+1];print('other compatible',p,len(r),'A columns',[4,4+k,4+2*k],'A',a1.sum() if a1 is not None else None,'B columns',[center-1,center,center+1],'B',b1.sum(),'B columns sums',b1.sum(0))
# Control aligned-slice checksum collisions vs all 13 slices. Preserve F positions and page rune histograms.
def statistics(v):
 c=v.reshape(6,7,3,13).sum((1,2)); d=np.array([c[i]-c[j] for i,j in pairs]); t=np.array([prime_lut[c[i]]&prime_lut[c[j]] for i,j in pairs]); return np.array([np.sum(d==0),np.sum((abs(d)==2)&t),np.sum(d[:,3]==0),np.sum((abs(d[:,3])==2)&t[:,3]),np.sum(np.isin(c,[1031,1033,1229,1259]))])
obs=statistics(V);rng=np.random.default_rng(20261209);n=19999;ge=np.zeros(len(obs),int);mean=np.zeros(len(obs));
for _ in range(n):
 v=V.copy()
 for i in range(6):
  ix=np.flatnonzero(X[i]!=0);v[i,ix]=rng.permutation(V[i,ix])
 s=statistics(v);ge+=s>=obs;mean+=s
print('collision statistics [all aligned equal, all aligned twin prime, slice4 equal, slice4 twin, all target prime sums]',obs.tolist(),'null means',(mean/n).tolist(),'exceed',ge.tolist(),'/',n)
# 6-page superposition: all balanced triples, sum difference in rune index or prime residue, both directions and reversals of output. Train language score on solved sections.
counts=np.ones((29,29))
for i in solved:
 v=decode(i);np.add.at(counts,(v[:-1],v[1:]),1)
log=np.log(counts/counts.sum(1,keepdims=True))
weights=np.array([[1 if j in k else -1 for j in range(6)] for k in combinations(range(6),3)])
def superpose(x):
 y=np.concatenate([(weights@x)%29,(weights@gp[x])%29]); y=np.concatenate([y,y[:,::-1]])
 sc=log[y[:,:-1],y[:,1:]].mean(1);j=int(sc.argmax());return float(sc[j]),j
s,j=superpose(X);ge=0;B=1999
for _ in range(B):
 y=X.copy()
 for i in range(6):
  ix=np.flatnonzero(X[i]!=0);y[i,ix]=rng.permutation(X[i,ix])
 ge+=superpose(y)[0]>=s
print('superposition best',s,'model',j,'weights',weights[j%20].tolist(),'prime residue',bool(j%40>=20),'reverse',bool(j>=40),'control',ge,'/',B,'reference solved',[(i,round(float(log[decode(i)[:-1],decode(i)[1:]].mean()),4)) for i in solved])
# Number theory extensions of the known dimensions
for n in [1127,961,1637,1638,83424,273,126,13031,13571,13572]:
 print('arithmetic',n,'factor',sp.factorint(n),'octal',oct(n),'hex',hex(n),'base60',divmod(n,60),'mod29',n%29,'prime index',sp.primepi(n) if sp.isprime(n) else None)
print('common Fourier field',sp.isprime(1637), '1637^2-1 factors',sp.factorint(1637**2-1),'divisible by1638?',(1637**2-1)%1638==0)
# Triple identical row sums in a strided 21-rune slice, test whole tensor (not only the chosen block).
def triple_stats(v):
 r=v.reshape(6,7,3,13).sum(2)
 t=(r[:,:-2,:]==r[:,1:-1,:])&(r[:,1:-1,:]==r[:,2:,:]);
 return np.array([t.sum(),(t&(r[:,:-2,:]==217)).sum(),t[5,:,3].sum(),(t[5,:,3]&(r[5,:-2,3]==217)).sum()])
obs=triple_stats(V);print('all actual triple equal rows',[(nums[i],j+1,k+1,int(M.sum(2)[i,j,k])) for i,j,k in zip(*np.where((M.sum(2)[:,:-2,:]==M.sum(2)[:,1:-1,:])&(M.sum(2)[:,1:-1,:]==M.sum(2)[:,2:,:])))])
n=49999;ge=np.zeros(4,int);mean=np.zeros(4)
for _ in range(n):
 v=V.copy()
 for i in range(6):
  ix=np.flatnonzero(X[i]!=0);v[i,ix]=rng.permutation(V[i,ix])
 s=triple_stats(v);ge+=s>=obs;mean+=s
print('triple stats all, any217, p44 slice4, p44 slice4 217',obs.tolist(),'null means',(mean/n).tolist(),'exceed',ge.tolist(),'/',n)
# Generalized comparison with the other five 7-divisible LP2 pages and solved text pages: 3 evenly spaced columns if width divisible by3.
for i in range(18):
 for page,t,r in page_arrays(i,plain=i in solved):
  if len(r) and len(r)%21==0 and len(r)!=273:
   mm=gp[r].reshape(7,3,-1).sum(2) if False else gp[r].reshape(7,3,-1).sum(1)
   hits=np.argwhere((mm[:-2]==mm[1:-1])&(mm[1:-1]==mm[2:]))
   print('extra triple control',i,page['filename'],len(r),[(int(j+1),int(k+1),int(mm[j,k])) for j,k in hits])
