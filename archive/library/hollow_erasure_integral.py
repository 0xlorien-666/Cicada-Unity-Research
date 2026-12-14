import numpy as np, json, zipfile
from pathlib import Path
from sympy import primerange
z=zipfile.ZipFile(Path(__file__).parent/'recovered/cicada_tools-main.zip')
A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
gp=np.array(list(primerange(2,110))); j=json.loads(z.read(next(n for n in z.namelist() if n.endswith('/015_hollow/section.json'))));h=np.array([A.index(c) for p in j['pages'] for c in p['text'] if c in A]);assert len(h)==308
E=[0,1,12,17,28];R=[]
for k in range(7):
 y=x=k; yy=13-k;xx=21-k
 R.append(np.array([y*22+i for i in range(x,xx+1)]+[i*22+xx for i in range(y+1,yy+1)]+[yy*22+i for i in range(xx-1,x-1,-1)]+[i*22+x for i in range(yy-1,y,-1)]))
S=np.unique(gp%29); missing=np.setdiff1d(np.arange(29),S);print('GP support',S,'missing',missing)
# Edge observations a_i = (v_i+v_(i+1))/2. F erases an edge, not a vertex. Each resulting path permits 29 starting values; all vertices must be valid prime residues.
def path(a,missing_edges):
 n=len(a); out=[]
 for k,l in zip(missing_edges,np.roll(missing_edges,-1)):
  length=(int(l)-int(k)-1)%n; ix=(k+1+np.arange(length))%n
  vals=np.arange(29)[:,None]; v=vals[:,0]; vs=[v]
  for q in a[ix]:v=(2*q-v)%29;vs.append(v)
  V=np.stack(vs,axis=1); bad=(~np.isin(V,S)).sum(1);out.append((int(k),int(l),length+1,int(sum(bad==0)),int(bad.min()),int(np.sum(bad==bad.min()))))
 return out
print('F erasures on complete rings, positions zero based in clockwise ring; (start F,end F,vertices,valid seeds,min forbidden,number attaining min)')
for k,r in enumerate(R[:3]):
 v=h[r];print(k+1,path(gp[v]%29,np.flatnonzero(v==0)))
print('remove four nonzero exceptional symbols, retain F erasures')
for k,r in enumerate(R[:3]):
 v=h[r];v=v[~np.isin(v,E[1:])];print(k+1,path(gp[v]%29,np.flatnonzero(v==0)))
# Odd rings uniquely reconstruct. Test all same scale factors and output support; scale 1 = averages, 15 = pair sums. No offset fit.
def odd(a):
 n=a.shape[-1]; seed=(a*((-1)**np.arange(n))).sum(-1)%29;v=seed;vs=[v]
 for i in range(n-1):v=(2*a[...,i]-v)%29;vs.append(v)
 return np.stack(vs,axis=-1)
print('odd rings: reconstructed forbidden residues')
for k,r in enumerate(R[3:],4):
 v=h[r];v=v[~np.isin(v,E)];a=gp[v]%29; rec=odd(a);print(k,len(a),'average',sum(~np.isin(rec,S)),'sum',sum(~np.isin(odd(a*15%29),S)), 'forbidden positions',np.flatnonzero(~np.isin(rec,S)).tolist())
# Test common multiplicative scale (no additional per-ring choices) for odd rings. Compare shuffled order preserving exact ring inventory.
rng=np.random.default_rng(426);B=20000;scales=np.arange(1,29);obs=np.zeros(28,int);null=np.zeros((B,28),int)
for r in R[3:]:
 v=h[r];v=v[~np.isin(v,E)];a=gp[v]%29;rec=odd(a);obs+=(~np.isin(rec[None,:]*scales[:,None]%29,S)).sum(1)
 for i in range(0,B,500):
  x=rng.permuted(np.tile(a,(500,1)),axis=1); rec=odd(x);null[i:i+500]+=(~np.isin(rec[:,None,:]*scales[None,:,None]%29,S)).sum(2)
print('odd total vertices',110,'fixed average forbidden',obs[0],'fixed sum forbidden',obs[14],'best common scale',scales[obs.argmin()],'forbidden',obs.min(),'all scales zero?',sum(obs==0));print('null <= observed average',sum(null[:,0]<=obs[0]),'sum',sum(null[:,14]<=obs[14]),'best scale',sum(null.min(1)<=obs.min()),'of',B,'mean average',null[:,0].mean())
# Average + difference constraints: derive difference from mirror partner data, fixed offset 12 from report. On ring edges, consecutive ring vertices are compared using differences of raw linear ciphertext at corresponding addresses. Test whether derived endpoints are valid GP residues and whether adjacent estimates agree, for fixed raw mirror (not fit). 
# More direct independent channel: if A=(u+v)/2 and D=v-u, A and D of adjacent edges must satisfy 2(A_next-A)=D+D_next. Test D_i from chronological manuscript differential at same address, in index or GP, and no fitting. 
for k,r in enumerate(R,1):
 a=gp[h[r]]%29;d=(h[r]-h[(r-1)%308])%29; valid=(2*(np.roll(a,-1)-a)-d-np.roll(d,-1))%29==0;print('direct second channel',k,'consistent edges',sum(valid),'of',len(r))
