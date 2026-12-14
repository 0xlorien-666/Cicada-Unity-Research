from pathlib import Path
exec(Path(__file__).with_name('lp1_branches_followup.py').read_text().split('T={')[0])
from itertools import combinations
from collections import Counter
pages={p['number']:r for i in range(7,18) for p,t,r in page_arrays(i)}
nums=[p for p,r in pages.items() if len(r)==273]; X=np.array([pages[p] for p in nums]); N=273; P=gp[X]; pairs=list(combinations(range(6),2)); rng=np.random.default_rng(273421)
print('length multiplicities',Counter(map(len,pages.values())).most_common(10)); print('pages',nums,'sum page numbers',sum(nums)); print('sums',P.sum(1),'sum total',P.sum(),'factors',sp.factorint(int(P.sum()))); print('totient sums',P.sum(1)-N); print('octal',oct(N),'421 index',sp.primepi(421),'field',sp.isprime(547),sp.primitive_root(547))
def corrs(x):
 a=np.fft.rfft(np.eye(29)[x],axis=1); b=np.fft.rfft(np.eye(29)[x[:,::-1]],axis=1)
 return np.array([[np.rint(np.fft.irfft((a[i]*v[j].conj()).sum(-1),n=N)).astype(int) for v in (a,b)] for i,j in pairs])
C=corrs(X); print('pair direct reverse max circular and shift')
for (i,j),c in zip(pairs,C): print(nums[i],nums[j],c[0,0],c[1,0],c.max(),np.unravel_index(c.argmax(),c.shape))
def stats(x):
 p=gp[x]; c=corrs(x); h=np.array([np.bincount(x[:,j],minlength=29).max() for j in range(N)]); return np.array([c[:,:,0].max(),c.max(),np.sum(h>=3),np.sum(h>=4),np.sum(p.sum(0)%29==0),np.sum(np.isin(p.sum(0),ps)),np.sum((x.sum(0)%29)==0)])
obs=stats(X); print('OBS direct/rev max, all shifts max, >=3 same, >=4 same, prime column sum divisible29, prime column sum, index column zero',obs)
lengths=[3,7,13,21,39,91];
def gridstats(x):
 p=gp[x]; out=[]
 for n in lengths:
  for mat in [p.reshape(6,-1,n),p.reshape(6,n,-1).transpose(0,2,1)]:
   s=mat.sum(2); out.append(sum(np.intersect1d(s[i],s[j]).size for i,j in pairs))
 return np.array(out)
G=gridstats(X); print('grid collision counts (row,col)',G.reshape(-1,2).tolist())
for n in lengths:
 for typ,mat in [('row',P.reshape(6,-1,n)),('col',P.reshape(6,n,-1).transpose(0,2,1))]:
  s=mat.sum(2)
  for target in [279,1033,1229,2262,421,308]:
   for i,j in zip(*np.where(s==target)):print('GRID TARGET',n,typ,nums[i],j+1,target)
root=pow(int(sp.primitive_root(547)),2,547); W=np.array([[pow(root,i*j,547) for j in range(N)] for i in range(N)],dtype=np.int64)
print('NTT root',root,'order',sp.n_order(root,547));
for label,data in [('index',X),('prime',P)]:
 spec=data@W%547; print(label,'zero bins',[(nums[i],[(int(k),N//math.gcd(int(k),N)) for k in np.flatnonzero(row==0)]) for i,row in enumerate(spec)]); print(label,'shared zeros',np.flatnonzero((spec==0).sum(0)>=2).tolist())
B=499; count=np.zeros_like(obs); gc=np.zeros_like(G); means=np.zeros(len(obs)); gmean=np.zeros(len(G)); ntobs=np.array([np.sum((d@W%547)[:,1:]==0) for d in [X,P]]); ntc=np.zeros(2,int); ntmean=np.zeros(2); 
for _ in range(B):
 y=X.copy()
 for i in range(6):
  ids=np.flatnonzero(X[i]!=0); y[i,ids]=rng.permutation(X[i,ids])
 v=stats(y); g=gridstats(y); count+=v>=obs; gc+=g>=G; means+=v; gmean+=g
 nv=np.array([np.sum((d@W%547)[:,1:]==0) for d in [y,gp[y]]]); ntc+=nv>=ntobs; ntmean+=nv
print('STATS means',means/B,'exceed',count,'/',B);print('GRIDS means',gmean.reshape(-1,2)/B,'exceed',gc.reshape(-1,2),'/',B); print('NTT observed',ntobs,'mean',ntmean/B,'exceed',ntc,'/',B)
