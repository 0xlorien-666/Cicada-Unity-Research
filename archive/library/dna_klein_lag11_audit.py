import zipfile,json,numpy as np
from pathlib import Path
from itertools import product
from scipy.stats import fisher_exact
root=Path(__file__).parent
z=zipfile.ZipFile(root/'recovered/cicada_tools-main.zip')
a='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
P={p['number']:np.array([a.index(c) for c in p['text'] if c in a],int) for n in sorted(z.namelist()) if n.endswith('section.json') and int(n.split('/')[-2][:3])>=7 for p in json.loads(z.read(n))['pages'] if p['number']<56}
print('total runes',sum(map(len,P.values())))
# DNA code: all directed single-base transitions, standard stops (NCBI table 1).
stops={'TAA','TAG','TGA'}; codons=[''.join(x) for x in product('ACGT',repeat=3)]
for src,dst in [('A','G'),('T','C'),('C','T'),('G','A')]:
 pairs=[(c,c[:i]+dst+c[i+1:]) for c in codons for i in range(3) if c[i]==src]
 new=[(x,y) for x,y in pairs if x not in stops and y in stops]; lost=[(x,y) for x,y in pairs if x in stops and y not in stops]
 print(src+'->'+dst,'gain',new,'loss',lost)
# Fixed orbit of lag-11 shift +15 under sign/inversion (do not count 15 itself as new evidence).
orb=sorted({15,-15%29,pow(15,-1,29),-pow(15,-1,29)%29}); partners=[v for v in orb if v!=15];print('orbit',orb,'partners',partners)
counts=np.zeros((56,29),int)
for p,x in P.items():
 if len(x)>11: counts[p]=np.bincount((x[11:]-x[:-11])%29,minlength=29)
for half in ['all','early','late']:
 sel=np.arange(56); sel=sel[(sel<27) if half=='early' else (sel>=27) if half=='late' else np.ones(56,bool)]
 print('half',half)
 for parity in [0,1]:
  c=counts[sel[sel%2==parity]].sum(0); print('parity',parity,'N',c.sum(),'orbit counts',[(i,int(c[i])) for i in orb],'partner rate',c[partners].sum()/c.sum())
# Paired even/odd pages, swap whole page labels; fixed hypotheses: +15, partners only, and full orbit.
B=50000;rng=np.random.default_rng(421)
ps=[p for p in range(0,56,2) if counts[p].sum() and counts[p+1].sum()]
c=counts[np.array([[p,p+1] for p in ps])];s=rng.integers(0,2,size=(B,len(ps)));j=np.arange(len(ps));e=c[j,s].sum(1);o=c[j,1-s].sum(1)
for label,v in [('known +15',[15]),('new symmetry partners',partners),('full orbit',orb)]:
 ce=c[:,0].sum(0);co=c[:,1].sum(0);obs=co[v].sum()/co.sum()-ce[v].sum()/ce.sum();null=o[:,v].sum(1)/o.sum(1)-e[:,v].sum(1)/e.sum(1)
 print(label,'paired page N',len(ps),'odd-even',obs,'two sided p',(1+sum(abs(null)>=abs(obs)))/(B+1))
# Compare the four relative transforms as mutually exclusive classes on regular rune orbits.
# Exceptional indices (including 0) removed so every ordered pair has at most one class.
regular=np.array([x for x in range(1,29) if len({x,-x%29,pow(x,-1,29),-pow(x,-1,29)%29})==4]);print('regular',len(regular),'excluded',sorted(set(range(29))-set(regular)))
for lag in [1,5,11,28]:
 for parity in [0,1]:
  r=np.zeros(5,int)
  for p,x in P.items():
   if p%2!=parity or len(x)<=lag:continue
   u=x[:-lag];v=x[lag:];m=np.isin(u,regular);u=u[m];v=v[m];inv=np.array([pow(int(t),-1,29) for t in u]);q=[v==u,v==(-u)%29,v==inv,v==(-inv)%29];r+=np.array([t.sum() for t in q]+[(~np.logical_or.reduce(q)).sum()])
  print('lag',lag,'page parity',parity,'identity,negation,inverse,negative inverse,other',r.tolist())
