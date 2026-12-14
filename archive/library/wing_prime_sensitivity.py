import zipfile,json,numpy as np,sympy as sp
from pathlib import Path
z=zipfile.ZipFile(Path(__file__).with_name('cicada_tools-main.zip'))
a='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'; gp=dict(zip(a,map(int,sp.primerange(2,110))))
pages=json.loads(z.read(next(n for n in z.namelist() if '012_wing_tree/section.json' in n)))['pages']; N=50000;rng=np.random.default_rng(1433)
prime=np.zeros(109*1433+1,bool);prime[list(sp.primerange(2,len(prime)))]=1
for heading in (True,False):
 v=[];pp=[];ends=[];start=0
 for p in pages:
  t=p['text'];
  if not heading and p['number']==27:t=t.split('>',1)[1]
  for c in t:
   if c in gp:v.append(gp[c]);pp.append(p['number'])
   elif c=='.' and len(v)>start:ends.append(len(v));start=len(v)
 if len(v)>start:ends.append(len(v))
 v=np.array(v);pp=np.array(pp);edges=np.r_[0,ends];sums=np.add.reduceat(v,edges[:-1]);obs=int(prime[sums].sum()); lengths=np.diff(edges);n=int(len(sums));print('include heading',heading,'n',n,'obs',obs,'odd',int(sum(sums%2)))
 for mode in ('page','page_fixed_F','page_fixed_F_local_29'):
  groups=[]
  for p in np.unique(pp):
   ix=np.where(pp==p)[0]
   chunks=[ix] if mode!='page_fixed_F_local_29' else [ix[j:j+29] for j in range(0,len(ix),29)]
   groups.extend(x[v[x]!=2] if mode!='page' else x for x in chunks)
  tail=0; total=0
  for _ in range(N//500):
   mat=np.tile(v,(500,1))
   for ix in groups:
    if len(ix)>1:mat[:,ix]=rng.permuted(mat[:,ix],axis=1)
   sc=np.add.reduceat(mat,edges[:-1],axis=1); ct=prime[sc].sum(1);tail+=int(sum(ct>=obs));total+=int(sum(ct))
  print(mode,'tail',tail,'mean',total/N,'p',(tail+1)/(N+1))
print('1433 prime?',sp.isprime(1433),'index',sp.primepi(1433),'391',sp.factorint(391),'prime checksum index sum',sum([186,1144,107,259,328,308,500]))
