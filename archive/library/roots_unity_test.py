import zipfile,json,re,collections,math
from pathlib import Path
import numpy as np,sympy as sp
from PIL import Image
from io import BytesIO
z=zipfile.ZipFile(Path(__file__).parent/'cicada_tools-main.zip'); a='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'; ps=np.array(list(sp.primerange(2,100000))); gp=ps[:29]; d={int(n.split('/')[-2][:3]):(n,json.loads(z.read(n))) for n in z.namelist() if n.endswith('section.json')}; rng=np.random.default_rng(1229)
def seq(t):return np.array([a.index(c) for c in t if c in a],dtype=int)
def raw(i):return np.concatenate([seq(p['text']) for p in d[i][1]['pages']])
def decode(i):
 s=raw(i).copy()
 for t in d[i][1]['transformers']:
  k=t['type']; skip=t.get('interrupt_indices',[]); ids=np.setdiff1d(np.arange(len(s)),skip)
  if k=='AtbashTransformer':s=28-s
  elif k=='ShiftTransformer':s=(s+t['shift'])%29
  elif k=='VigenereTransformer':s[ids]=(s[ids]-np.resize(seq(t['key']),len(ids)))%29
  elif k=='TotientPrimeTransformer':s[ids]=(s[ids]-(ps[:len(ids)]-1))%29
 return s
solved=[0,1,2,3,4,5,6,16,17]
# Preserve punctuation and line breaks when substituting plaintext.
def page_arrays(i,plain=False):
 s=decode(i) if plain else raw(i); off=0
 for p in d[i][1]['pages']:
  n=len(seq(p['text'])); r=s[off:off+n];off+=n; it=iter(r);t=''.join(a[next(it)] if c in a else c for c in p['text']);yield p,t,r
from functools import lru_cache
@lru_cache(None)
def field(n):return next(p for p in sp.primerange(29,10000) if (p-1)%n==0)
@lru_cache(None)
def ntt(n,p):
 r=pow(int(sp.primitive_root(p)),(p-1)//n,p);assert sp.n_order(r,p)==n
 return r,np.array([[pow(r,i*j,p) for j in range(n)] for i in range(n)])
p,t,r=list(page_arrays(9))[5];Q={'1033':r[17:38],'gap':r[38:45],'1229':r[45:68]}
assert [gp[q].sum() for q in Q.values()]==[1033,279,1229]
for label,q in [*Q.items(),('whole',r[17:68])]:
 n=len(q);p=field(n);root,M=ntt(n,p);I=M[(-np.arange(n))%n]*pow(n,-1,p)%p;assert np.array_equal(M@I%p,np.eye(n,dtype=int))
 for vname,v in [('index',q),('prime',gp[q])]:
  spec=v@M%p;assert np.array_equal(spec@I%p,v%p)
  print('FOCUS',label,'n',n,'field',p,'root',root,vname,'spectrum',spec.tolist(),'nonDC zero',(np.flatnonzero(spec[1:]==0)+1).tolist(),flush=True)
p=967;g=int(sp.primitive_root(p));w=pow(g,(p-1)//7,p)
print('COMMON FIELD',p,'generator',g,'7th root',w,flush=True)
for label in ['1033','gap']:
 q=Q[label];M=np.array([[pow(w,j*k,p) for k in range(7)] for j in range(len(q))]);print('COMMON SEVEN',label,(gp[q]@M%p).tolist(),flush=True)
B=999
for i in range(18):
 for plain in ([False,True] if i in solved else [False]):
  groups=collections.defaultdict(list)
  for p,t,r in page_arrays(i,plain):
   for line in t.splitlines():
    q=seq(line)
    if len(q)>1:groups[len(q)].append(q)
  obs=np.zeros(2,int);null=np.zeros((B,2),int);total=0
  for n,L in groups.items():
   V=np.array(L);p=field(n);_,M=ntt(n,p);M=M[:,1:];total+=len(V)
   W=np.broadcast_to(V,(B,*V.shape));W=np.take_along_axis(W,rng.random(W.shape).argsort(-1),-1)
   for j,vals in enumerate([V,gp[V]]):obs[j]+=np.count_nonzero(vals@M%p==0)
   for j,vals in enumerate([W,gp[W]]):null[:,j]+=np.count_nonzero(vals@M%p==0,axis=(1,2))
  print('BOOK',i,'plain',plain,'lines',total,'zero index/prime',obs.tolist(),'null mean',null.mean(0).round(2).tolist(),'upper count',np.sum(null>=obs,axis=0).tolist(),'lower count',np.sum(null<=obs,axis=0).tolist(),flush=True)
# Focus null: shuffle each of the three fragments separately, preserve all checksums.
B=19999
W={k:q[rng.random((B,len(q))).argsort(-1)] for k,q in Q.items()};W['whole']=np.concatenate([W[k] for k in ['1033','gap','1229']],axis=1)
Z={}
for k,V in W.items():
 n=V.shape[1];p=field(n);_,M=ntt(n,p);Z[k]=[(v@M%p)==0 for v in [V,gp[V]]]
print('FOCUS NULL specific zeros 1033 idx5, prime12, whole prime36',*[int(z.sum()) for z in [Z['1033'][0][:,5],Z['1033'][1][:,12],Z['whole'][1][:,36]]], 'joint',int((Z['1033'][1][:,12]&Z['whole'][1][:,36]).sum()),'/'+str(B))
# Correct for searching harmonic positions rather than treating post-hoc bins as pre-specified.
print('FOCUS NULL any prime harmonic in 1033 and whole',int((Z['1033'][1][:,1:].any(1)&Z['whole'][1][:,1:].any(1)).sum()),'/'+str(B))
# Check shared seven-phase cancellation in common field 967, not dependent on separate modulus choices.
for k in ('1033','gap'):
 q=Q[k];M=np.array([[pow(648,j*h,967) for h in range(7)] for j in range(len(q))]);print('COMMON ZERO',k,'observed',np.flatnonzero(gp[q]@M%967==0).tolist(),'random any nonDC',int(((gp[W[k]]@M%967)[:,1:]==0).any(1).sum()),'/'+str(B))
