import zipfile,json,numpy as np,sympy as sp
from pathlib import Path
z=zipfile.ZipFile(Path(__file__).with_name('cicada_tools-main.zip')); a='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'; gp=np.array(list(sp.primerange(2,110))); ps=np.array(list(sp.primerange(2,100000))); d={int(n.split('/')[-2][:3]):json.loads(z.read(n)) for n in z.namelist() if n.endswith('section.json')};
def seq(t):return np.array([a.index(c) for c in t if c in a],dtype=int)
def get(i):
 pages=[seq(p['text']) for p in d[i]['pages']]; v=np.concatenate(pages); lines=[seq(s) for s in ''.join(p['text'] for p in d[i]['pages']).split('.')];lens=[len(x) for x in lines if len(x)];edges=np.r_[0,np.cumsum(lens)]; pp=np.repeat(np.arange(len(pages)),[len(x) for x in pages]);return v,edges,pp
counts={i:len(get(i)[0]) for i in range(7,16)}; targets={i:int(ps[n-1]) for i,n in counts.items()}; N=10000;rng=np.random.default_rng(308); anyhit=np.zeros(N,bool); hhit=np.zeros(N,bool)
for i in range(7,16):
 v,e,pp=get(i); oth=[x for j,x in targets.items() if i!=j]; sums=np.add.reduceat(gp[v],e[:-1]); print('section',i,'cross hits',[(j+1,int(s)) for j,s in enumerate(sums) if s in oth]);groups=[np.flatnonzero((pp==p)&(v!=0)) for p in np.unique(pp)]; local=np.zeros(N,bool)
 for b in range(N//250):
  mat=np.tile(v,(250,1));
  for g in groups: mat[:,g]=rng.permuted(mat[:,g],axis=1)
  sm=np.add.reduceat(gp[mat],e[:-1],axis=1); sl=slice(b*250,(b+1)*250);local[sl]=np.isin(sm,oth).any(1);anyhit[sl]|=local[sl];
  if i!=15:hhit[sl]|=(sm==2029).any(1)
 print('null any cross',local.sum())
print('book wide any cross hit',anyhit.sum(),N,'any other section 2029',hhit.sum())
h=get(15)[0]; r=gp[h].reshape(7,44);print('Hollow 7x44 row sums',r.sum(1),'44x7 column sums',gp[h].reshape(44,7).sum(0)); print('2029/308',2029/308,'2029 sum 41',2029/41)
_,_,pp=get(15);groups=[np.flatnonzero((pp==p)&(h!=0)) for p in np.unique(pp)]; nh=np.zeros(3,int); N3=50000
for _ in range(N3//500):
 mat=np.tile(h,(500,1));
 for g in groups:mat[:,g]=rng.permuted(mat[:,g],axis=1)
 vals=gp[mat]; row=vals.reshape(-1,7,44).sum(2);col=vals.reshape(-1,44,7).sum(1);nh += [(row[:,3]==2262).sum(),(row==2262).any(1).sum(),((row==2262).any(1)|(col==2262).any(1)).sum()]
print('Hollow 2262 null row4, any row, any row or col',nh,'of',N3,'p',(nh+1)/(N3+1))
