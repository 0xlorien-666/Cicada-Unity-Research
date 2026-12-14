import zipfile,json,re,numpy as np
from pathlib import Path
z=zipfile.ZipFile(Path(__file__).parent/'recovered/cicada_tools-main.zip')
a='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
P={p['number']:p['text'] for n in sorted(z.namelist()) if n.endswith('section.json') and int(n.split('/')[-2][:3])>=7 for p in json.loads(z.read(n))['pages']}
W={p:[np.array([a.index(c) for c in w if c in a],int) for w in re.split(r'[-.<>0-9]+',t)] for p,t in P.items()}; W={p:[w for w in ws if len(w)] for p,ws in W.items() if p<56 and any(len(w) for w in ws)}
rng=np.random.default_rng(421); B=20000
# [even hits, odd hits, even opportunities, odd opportunities, expected even hits, expected odd hits]
def feat(w):
 n=len(w); b=w.sum()%2; out=np.zeros(6)
 if n>=6:
  out[b]=(w[5:]==w[:-5]).sum();out[2+b]=n-5
  c=np.bincount(w,minlength=29);out[4+b]=(n-5)*(c*(c-1)).sum()/(n*(n-1))
 return out
# contrast and composition-centered contrast, fixed beta weighted echo excess from previous model
def stat(x):
 h=x[...,:2]; n=x[...,2:4]; e=x[...,4:];
 return np.stack([h[...,0]/n[...,0]-h[...,1]/n[...,1], (h[...,0]-e[...,0])/n[...,0]-(h[...,1]-e[...,1])/n[...,1], np.sum((h-e)*np.array([np.log(2),np.log(.8)]),axis=-1)],axis=-1)
O=np.zeros((2,6)); shifts=np.zeros((2,4,6)); rotations=np.zeros((B,2,6)); jit={k:np.zeros((B,2,6)) for k in [1,2]}; local=np.zeros((2,4),int)
for p,ws in W.items():
 h=int(p>=27); x=np.concatenate(ws); n=len(x); lens=np.array(list(map(len,ws))); starts=np.r_[0,np.cumsum(lens)]; xx=np.tile(x,2)
 O[h]+=sum(map(feat,ws))
 # every possible circular shift of the entire page's fixed word length template
 tab=np.zeros((n,6))
 for L in set(lens):
  if L<6:continue
  ft=np.array([feat(xx[j:j+L]) for j in range(n)])
  for s in starts[:-1][lens==L]:tab+=ft[(np.arange(n)+s)%n]
 assert np.allclose(tab[0],sum(map(feat,ws)))
 for j,k in enumerate([-2,-1,1,2]):shifts[h,j]+=tab[k%n]
 rotations[:,h]+=tab[rng.integers(n,size=B)]
 # independently jitter boundaries, keeping each word nonempty; use nonoverlapping boundary sets to avoid conflicts.
 # choose odd or even boundaries (random each replicate), jitter each chosen boundary uniformly among valid positions.
 # pairs of words stay within original two-word spans; all original page endpoints fixed.
 for k in [1,2]:
  phase=rng.integers(2,size=B); arr=np.zeros((B,6))
  for phaseval in [0,1]:
   ix=np.flatnonzero(phase==phaseval)
   if phaseval:arr[ix]+=feat(ws[0])
   for j in range(phaseval,len(ws)-1,2):
    w=np.concatenate(ws[j:j+2]); cut=len(ws[j]); opts=np.arange(max(1,cut-k),min(len(w)-1,cut+k)+1)
    f=np.array([feat(w[:q])+feat(w[q:]) for q in opts]);arr[ix]+=f[rng.integers(len(opts),size=len(ix))]
   if (len(ws)-phaseval)%2:arr[ix]+=feat(ws[-1])
  jit[k][:,h]+=arr
 # isolated boundaries: count how many can increase fixed weighted echo-excess score
 for j in range(len(ws)-1):
  w=np.concatenate(ws[j:j+2]); cut=len(ws[j]); opts=np.arange(max(1,cut-2),min(len(w)-1,cut+2)+1)
  f=np.array([feat(w[:q])+feat(w[q:]) for q in opts]); sc=(f[:,:2]-f[:,4:])@np.array([np.log(2),np.log(.8)]); v=sc[np.where(opts==cut)[0][0]]
  local[h]+=[1,int(sc.max()>v+1e-9),int(sc.min()<v-1e-9),int(sc.max()-sc.min()>1e-9)]
print('pages',len(W),'words',sum(map(len,W.values())),'runes',sum(len(w) for ws in W.values() for w in ws))
print('observed halves',O,'total',O.sum(0),'stats',stat(O.sum(0)))
for k,v in zip([-2,-1,1,2],shifts.sum(0)):print('fixed global shift',k,v,'stats',stat(v))
for label,N in [('page rotations',rotations),('local jitter 1',jit[1]),('local jitter 2',jit[2])]:
 for h in [0,1,2]:
  v=O[h] if h<2 else O.sum(0); n=N[:,h] if h<2 else N.sum(1); obs=stat(v); null=stat(n)
  print(label,'half',h,'mean feature',n.mean(0),'mean stats',null.mean(0),'p',(1+(null>=obs).sum(0))/(B+1))
print('local boundary counts [total, can improve, can worsen, nonconstant]',local,local.sum(0))
# Cross-boundary 5-step returns, raw sequence stays fixed. Count within and crossing for comparison.
for h in [0,1]:
 out=np.zeros((2,2),int)
 for p,ws in W.items():
  if int(p>=27)!=h:continue
  x=np.concatenate(ws); ids=np.repeat(np.arange(len(ws)),list(map(len,ws))); hits=x[5:]==x[:-5]; within=ids[5:]==ids[:-5]
  for b,m in enumerate([within,~within]):out[b]+=[hits[m].sum(),m.sum()]
 print('within/crossing',h,out)
