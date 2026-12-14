import numpy as np, zipfile,json,itertools
z=zipfile.ZipFile('/mnt/data/recovered/cicada_tools-main.zip'); A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'; orbits=np.array([[2,27,15,14],[3,26,10,19],[4,25,22,7],[5,24,6,23],[8,21,11,18],[9,20,13,16]])
def mi(t):
 p=t/t.sum(axis=(-2,-1),keepdims=True); e=p.sum(-1,keepdims=True)*p.sum(-2,keepdims=True);return np.sum(np.where(p>0,p*np.log(np.maximum(p,1e-15)/np.maximum(e,1e-15)),0),axis=(-2,-1))
rng=np.random.default_rng(2029); N=20000; secs={}
for n in z.namelist():
 if n.endswith('section.json') and 7<=int(n.split('/')[-2][:3])<=15:
  s=json.loads(z.read(n)); raw=np.array([A.index(c) for p in s['pages'] for c in p['text'] if c in A]); secs[int(n.split('/')[-2][:3])]=raw
for i,raw in sorted(secs.items()):
 tab=np.bincount(raw,minlength=29)[orbits]; q=rng.permuted(np.tile(tab.ravel(),(N,1)),axis=1).reshape(-1,6,4); obs=mi(tab); print('section',i,'ordinary n',tab.sum(),'MI',round(obs,6),'label shuffled <=',sum(mi(q)<=obs),'/',N)
# Dependence measure changes under arbitrary per-orbit representatives, because state labels are relative to chosen representative.
tab=np.bincount(secs[15],minlength=29)[orbits]; shifts=np.array([(0,*x) for x in itertools.product(range(4),repeat=5)]); rotated=tab[np.arange(6)[None,:,None],np.arange(4)[None,None,:]^shifts[:,:,None]]; vals=mi(rotated); print('Hollow representative sensitivity min median max fixed',vals.min(),np.median(vals),vals.max(),mi(tab),'rank fixed <=',sum(vals<=mi(tab)+1e-12),'/',len(vals))
# Filter out all five exceptions, then test fixed lag 27 (sixth ring remaining length), 88, 128, 215, and familiar 64; use 6 orbit groups and 4 state XOR. preserve each page's filtered composition.
cl=np.full(29,-1);st=cl.copy()
for i,o in enumerate(orbits):cl[o]=i;st[o]=np.arange(4)
raw=secs[15]; mask=cl[raw]>=0; v=raw[mask]; split=sum(mask[:232]);lags=[27,64,88,128,215]
def score(x):
 out=[]
 for l in lags:
  a,b=x[...,:-l],x[...,l:]; e=cl[a]==cl[b];out.extend([e.sum(-1),*((e&((st[a]^st[b])==k)).sum(-1) for k in range(4))])
 return np.stack(out,axis=-1)
obs=score(v); sims=[]
for _ in range(N//250):
 m=np.tile(v,(250,1));m[:,:split]=rng.permuted(m[:,:split],axis=1);m[:,split:]=rng.permuted(m[:,split:],axis=1);sims.append(score(m))
q=np.concatenate(sims);mu=q.mean(0);sd=q.std(0);zs=(obs-mu)/sd; ns=(q-mu)/sd;print('filtered lag scores',list(zip(lags,obs.reshape(-1,5).tolist(),zs.reshape(-1,5).round(2).tolist())),'family upper tail',sum(ns.max(1)>=zs.max()),'/',N)
