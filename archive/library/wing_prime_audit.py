import zipfile,json,numpy as np,sympy as sp
from pathlib import Path
z=zipfile.ZipFile(Path(__file__).with_name('cicada_tools-main.zip'))
a='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
gp=dict(zip(a,map(int,sp.primerange(2,110)))); N=10000; rng=np.random.default_rng(3301)
prime=np.zeros(109*3008+1,bool); prime[list(sp.primerange(2,len(prime)))]=1
for name in z.namelist():
 if not name.endswith('section.json'):continue
 i=int(name.split('/')[-2][:3]);
 if not 7<=i<=15:continue
 d=json.loads(z.read(name)); pp=[]; vals=[]; start=0; ends=[]
 for p in d['pages']:
  for ch in p['text']:
   if ch in gp:vals.append(gp[ch]);pp.append(p['number'])
   elif ch=='.' and len(vals)>start:ends.append(len(vals));start=len(vals)
 if len(vals)>start:ends.append(len(vals))
 v=np.array(vals); pp=np.array(pp); edges=np.r_[0,ends]; lengths=np.diff(edges); sums=np.add.reduceat(v,edges[:-1]); obs=int(prime[sums].sum()); odds=int((sums%2).sum());
 print(name.split('/')[-2], 'sentences',len(sums),'observed',obs,'odd sums',odds,'total',sum(v),'prime total',sp.isprime(int(sum(v))))
 for mode in ('section','page','page_fixed_F'):
  if mode=='section': groups=[np.arange(len(v))]
  else: groups=[np.where((pp==p)&((v!=2) if mode=='page_fixed_F' else True))[0] for p in np.unique(pp)]
  counts=[]
  for _ in range(N//500):
   mat=np.tile(v,(500,1))
   for ix in groups:mat[:,ix]=rng.permuted(mat[:,ix],axis=1)
   sc=np.add.reduceat(mat,edges[:-1],axis=1); counts.extend(prime[sc].sum(axis=1))
  counts=np.array(counts); tail=int(sum(counts>=obs));print(' ',mode,'mean',round(counts.mean(),4),'tail',tail,'p',(tail+1)/(N+1),'bonferroni',min(1,9*(tail+1)/(N+1)))
 if i==12:
  print('WING detail: sentence, pages, length, sum, F count, prime index, factors, sum-minus-count')
  for j,(l,r) in enumerate(zip(edges[:-1],edges[1:])):
   print(j+1,pp[l],pp[r-1],r-l,int(sums[j]),int(sum(v[l:r]==2)),int(sp.primepi(int(sums[j]))) if prime[sums[j]] else '-',sp.factorint(int(sums[j])),int(sums[j]-(r-l)))
  print('prime checksum sum',int(sums[prime[sums]].sum()),'factor',sp.factorint(int(sums[prime[sums]].sum())), 'prime sentence lengths',lengths[prime[sums]].tolist(), 'combined length',int(lengths[prime[sums]].sum()))
  print('prime checksum index factors',[(int(x),int(sp.primepi(int(x))),int(x%29),int(x%60)) for x in sums[prime[sums]]])
