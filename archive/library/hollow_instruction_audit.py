import zipfile,json,numpy as np
from sympy import primerange,primepi,totient
from pathlib import Path
Z=zipfile.ZipFile(Path(__file__).parent/'recovered/cicada_tools-main.zip'); A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'; P=np.array(list(primerange(2,50000))); gp=P[:29]; E=[0,1,12,17,28]
D={int(n.split('/')[-2][:3]):json.loads(Z.read(n)) for n in Z.namelist() if n.endswith('section.json')}
def seq(t):return np.array([A.index(c) for c in t if c in A],dtype=np.int16)
def text(s):return ''.join(p['text'] for p in D[s]['pages'])
def decode(s):
 x=seq(text(s))
 for tr in D[s]['transformers']:
  m=np.ones(len(x),bool);m[tr.get('interrupt_indices',[])]=False; n=tr['type']
  if n=='AtbashTransformer':x=28-x
  elif n=='ShiftTransformer':x=(x+tr['shift'])%29
  elif n=='VigenereTransformer':x[m]=(x[m]-np.resize(seq(tr['key']),m.sum()))%29
  elif n=='TotientPrimeTransformer':x[m]=(x[m]-P[:m.sum()]+1)%29
 return x
# Train on solved LP1 sections, test on independently held-out LP2 pages.
L=np.ones((29,29));
for s in range(7):
 x=decode(s);np.add.at(L,(x[:-1],x[1:]),1)
L=np.log(L/L.sum(1,keepdims=True))
def score(x):return L[x[...,:-1],x[...,1:]].mean(-1)
print('positive control raw56, decoded56, decoded57',score(seq(text(16))),score(decode(16)),score(decode(17)))
H=seq(text(15));G=np.arange(308).reshape(14,22); rings=[]; sums=[]
for k in range(7):
 h,w=14-2*k,22-2*k
 r=np.r_[G[k,k:22-k],G[k+1:14-k,21-k],G[13-k,k:21-k][::-1],G[k+1:13-k,k][::-1]]
 assert len(r)==2*h+2*w-4
 rings.append(r);sums.append(int(gp[H[r][~np.isin(H[r],E)]].sum()))
print('ring sums',sums)
# Known operation: prime-totient shifts, restarted at each ring or continuous; offsets 0, 84 from decoded p56, and ring prime counts. Four corners, two directions, two nesting orders. Test keeping all positions, skipping F only, or skipping five exception indices. Skip positions left unchanged, not erased.
I=[];K=[];labs=[]
for corner in range(4):
 for dr in [1,-1]:
  for inward in [True,False]:
   rr=[]
   for k,r in enumerate(rings):
    h,w=14-2*k,22-2*k; start=[0,w-1,w+h-2,2*w+h-3][corner];rr.append(r[(start+dr*np.arange(len(r)))%len(r)])
   order=list(range(7)) if inward else list(range(6,-1,-1)); paths=[rr[k] for k in order]; idx=np.concatenate(paths)
   for skip in ['none','F','five']:
    m=~np.isin(H[idx],[] if skip=='none' else [0] if skip=='F' else E)
    for mode in ['carry0','carry84','restart0','restart_pi']:
     key=np.zeros(len(idx),int)
     if mode.startswith('carry'):key[m]=(P[(84 if mode=='carry84' else 0)+np.arange(m.sum())]-1)%29
     else:
      off=0
      for k,r in zip(order,paths):
       mask=m[off:off+len(r)]; shift=0 if mode=='restart0' else int(primepi(sums[k])); key[off:off+len(r)][mask]=(P[shift+np.arange(mask.sum())]-1)%29;off+=len(r)
     for sign in [-1,1]:I.append(idx);K.append(sign*key);labs.append((corner,dr,inward,skip,mode,sign))
I=np.array(I);K=np.array(K);obs=score((H[I]+K)%29);raw=score(H[I]); print('ring models',len(I),'best',labs[obs.argmax()],obs.max(),'raw same path',raw[obs.argmax()]);print('best raw ring traversal',raw.max());
# Conditional null preserves all exceptional positions, and the remaining rune multiset in each page AND ring, so all ring checksums are unchanged.
rng=np.random.default_rng(919);groups=[]
for r in rings:
 for p in [r<232,r>=232]:
  ids=r[p&~np.isin(H[r],E)];groups.append(ids)
B=2000;hits=0;gainhits=0; bestgain=(obs-raw).max()
for _ in range(B//20):
 q=np.tile(H,(20,1))
 for ids in groups:q[:,ids]=rng.permuted(q[:,ids],axis=1)
 a=q[:,I]; v=score((a+K)%29); hits+=(v.max(1)>=obs.max()).sum();gainhits+=((v-score(a)).max(1)>=bestgain).sum()
print('ring null maximum score, maximum gain',hits,gainhits,B,'bestgain',bestgain)
# Magic square: exact printed values, no cipher tuning.
M=np.array([[434,1311,312,278,966],[204,812,934,280,1071],[626,620,809,620,626],[1071,280,934,812,204],[966,278,312,1311,434]])
print('square magic sums',M.sum(0),M.sum(1),'ring sums',M.sum()-M[1:-1,1:-1].sum(),M[1:-1,1:-1].sum()-M[2,2],M[2,2]);print('square ring totients',[int(totient(int(v))) for v in [10404,5292,809]])
# Page pointers 9 and 18: exact 24x22 rectangle, half 264, page break 4 cells past midpoint. Compare two mirrored halves using 4 fixed orientations and 6 previously-used rune relations.
page={p['number']:seq(p['text']) for s in range(7,18) for p in D[s]['pages']}
x=np.r_[page[9],page[18]]; assert len(x)==528
inv=np.array([0]+[pow(i,-1,29) for i in range(1,29)]);F=np.array([np.arange(29),(-np.arange(29))%29,inv,(-inv)%29,14*np.arange(29)%29,27*np.arange(29)%29]); labs2=[]; inds=[]
for reverse in [False,True]:
 idx=np.arange(528);idx=np.r_[idx[268:],idx[:268]] if reverse else idx; u,v=idx.reshape(24,22)[:12],idx.reshape(24,22)[12:]
 for f in [v,v[::-1],v[:,::-1],v[::-1,::-1]]:inds.append((u.ravel(),f.ravel()));labs2.append((reverse,len(inds)-1 if not reverse else len(inds)-5))
U,V=np.array(inds).transpose(1,0,2); valid=(x[U]!=0)&(x[V]!=0)
def stat(q):return ((F[None,:,None,:] if False else F[None,None,:, :]) if False else (F[:,q[:,U]].transpose(1,2,0,3)==q[:,V][:,:,None,:])&valid[None,:,None,:]).sum(-1)
o=stat(x[None])[0];print('page fold counts rows orientation, cols id neg inv both 14 27',o.tolist())
B=10000;out=[];g=[np.flatnonzero(x[:268]!=0),np.flatnonzero(x[268:]!=0)+268]
for _ in range(B//100):
 q=np.tile(x,(100,1))
 for ids in g:q[:,ids]=rng.permuted(q[:,ids],axis=1)
 out.append(stat(q))
y=np.concatenate(out);mu=y[:2000].mean(0);sd=y[:2000].std(0);z=(o-mu)/sd; k=np.unravel_index(z.argmax(),z.shape); print('page fold strongest',k,'count',o[k],'mean',mu[k],'z',z[k],'max adjusted tail',(((y[2000:]-mu)/sd).max((1,2))>=z.max()).sum(),8000)
