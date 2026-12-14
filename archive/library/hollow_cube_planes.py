import numpy as np, zipfile,json,itertools
from sympy import primerange,factorint,primepi
from pathlib import Path
z=zipfile.ZipFile(Path(__file__).parent/'recovered/cicada_tools-main.zip'); A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'; gp=np.array(list(primerange(2,110))); exc=[0,1,12,17,28]
def pages(i):return json.loads(z.read(next(n for n in z.namelist() if n.endswith('section.json') and int(n.split('/')[-2][:3])==i)))['pages']
def seq(t):return np.array([A.index(c) for c in t if c in A])
h=np.concatenate([seq(p['text']) for p in pages(15)]); H=h.reshape(14,22)
coords=[(5,c) for c in range(5,17)]+[(r,16) for r in range(6,9)]+[(8,c) for c in range(15,4,-1)]+[(r,5) for r in range(7,5,-1)]; x=np.array([H[r,c] for r,c in coords]);v=x[~np.isin(x,exc)]; w=gp[v]; assert len(v)==27
# every rotation, reversed sequence is redundant for balance
orders=np.array([np.roll(np.arange(27),-k) for k in range(27)])
def planes(a):return np.stack([a.sum(tuple(i-3 for i in range(3) if i!=ax)) for ax in range(3)],axis=-2)
def eval(a):
 c=a[:,orders].reshape(-1,27,3,3,3); g=planes(gp[c]); ix=planes(c); eq=(g[...,0]==g[...,2])&(ix[...,0]==ix[...,2]); center=(g[...,1]==427)&(ix[...,1]==122); return eq,center,g,ix
q,mid,g,i=eval(v[None]);print('exact balances by offset/axis',np.argwhere(q[0]).tolist());print('central checksums fixed',g[0,0].tolist(),i[0,0].tolist());print('center',int(w[13]),int(v[13]));print('plane factorizations',[(int(n),factorint(int(n))) for n in g[0,0].ravel()]); print('central plane',gp[v.reshape(3,3,3)[1]].tolist());
# fixed geometry outer plane balance, also all cyclic shifts; condition on inventory
rng=np.random.default_rng(3301); N=50000; counts=np.zeros(4,int)
for k in range(N//500):
 p=rng.permuted(np.tile(v,(500,1)),axis=1); e,m,_,_=eval(p); counts += [e[:,0,0].sum(),e[:,0].any(1).sum(),e.any((1,2)).sum(),(e&m).any((1,2)).sum()]
print('null fixed axis, fixed phase any axis, any phase/axis, any phase/axis specific middle sums',counts,N)
# Scan every rectangle ring with exactly 27 retained; exact target or paired targets, keeping page inventory and F fixed.
ringids=[];labs=[]
for rows in range(2,155):
 if 308%rows:continue
 cols=308//rows
 for depth in range((min(rows,cols)+1)//2):
  rr,cc=np.indices((rows,cols)); mask=np.minimum.reduce([rr,cc,rows-1-rr,cols-1-cc])==depth
  ids=np.flatnonzero(mask.ravel());ringids.append(ids);labs.append((rows,cols,depth+1))
for lab,ids in zip(labs,ringids):
 u=h[ids];u=u[~np.isin(u,exc)];
 if len(u)==27:print('27-ring',lab,int(gp[u].sum()),int(u.sum()))
# fixed dual target over ring search; 27 exact length and both sums.  Also any 27-count match to any recorded book anchor pair via p(n).
N=100000;cnt=np.zeros(3,int); anchors=np.array([109,1033,2113,3301,1889,2029]); idx=np.array([int(primepi(int(n))) for n in anchors]); octal=np.array([int(str(n),8) if all(c in '01234567' for c in str(n)) else -1 for n in anchors]); print('anchors',list(zip(anchors,idx,octal)))
for _ in range(N//1000):
 m=np.tile(h,(1000,1));
 for lo,hi in [(0,232),(232,308)]:
  ids=np.arange(lo,hi);ids=ids[h[ids]!=0];m[:,ids]=rng.permuted(m[:,ids],axis=1)
 keep=~np.isin(m,exc); gv=gp[m]*keep; iv=m*keep; obs=np.zeros((1000,3),bool)
 for lab,ids in zip(labs,ringids):
  n=keep[:,ids].sum(1);s=gv[:,ids].sum(1);t=iv[:,ids].sum(1); good=(n==27)&(s==1729)&(t==464)
  obs[:,0]|=good if lab==(14,22,6) else False;obs[:,1]|=good
  obs[:,2]|=(n==27)&((s[:,None]==octal)&(t[:,None]==idx)).any(1)
 cnt+=obs.sum(0)
print('dual target null fixed/all rings/anchor family',cnt,N)
# root page lengths and sums; no further fitting
print('roots pages',[(p['page_number'] if 'page_number' in p else j+8,len(seq(p['text'])),int(gp[seq(p['text'])].sum())) for j,p in enumerate(pages(9))])
