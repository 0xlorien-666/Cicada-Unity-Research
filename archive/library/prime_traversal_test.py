import zipfile,json,numpy as np,sympy as sp
from pathlib import Path
z=zipfile.ZipFile(Path(__file__).parent/'cicada_tools-main.zip'); a='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
d={int(n.split('/')[-2][:3]):json.loads(z.read(n)) for n in z.namelist() if n.endswith('section.json')}
def seq(i):return np.array([a.index(c) for p in d[i]['pages'] for c in p['text'] if c in a])
c=np.ones((29,29))
for i in [2,4,6]:
 s=seq(i);np.add.at(c,(s[:-1],s[1:]),1)
log=np.log(c/c.sum(1,keepdims=True)); ps=np.array(list(sp.primerange(2,2000000))); rng=np.random.default_rng(421)
def score(s):return log[s[..., :-1],s[...,1:]].mean(-1)
s=seq(16); ix=np.arange(len(s))-(np.arange(len(s))>=56); k=(ps[ix]-1)%29;k[56]=0
print('controls raw56 decoded56 parable',score(s),score((s-k)%29),score(seq(17)))
for i in [13,15]:
 s=seq(i);n=len(s); f=np.flatnonzero(s==0);lens=[sum(c in a for c in p['text']) for p in d[i]['pages']];t=np.arange(n); masks=[np.zeros(n,bool)]
 if i==15:
  masks=[]
  for b in range(2**len(f)):
   m=np.zeros(n,bool);m[f]=[(b>>j)&1 for j in range(len(f))];masks.append(m)
 keys=[];labels=[]
 for stride in [7,13,17,24,28,29,41,60,82]:
  for start in [1,13,17,29,41,174,464]:
   keys.append((ps[start-1+stride*t]-1)%29);labels.append(('stride',start,stride))
 for mod in [29,60,420,1680]:
  x,y=0,1; fib=[]
  for _ in t:fib.append(x);x,y=y,(x+y)%mod
  keys.append((ps[np.array(fib)]-1)%29);labels.append(('fib-index',mod))
 for arr in [[17,13,55,1],[10,7,10,3,50,5,1],[1,7,1,3,5,5,1],[30,4,56,54],[86,58,26,50]]:
  for rev in [False,True]:
   v=arr[::-1] if rev else arr
   keys.append((ps[np.cumsum(np.resize(v,n))-1]-1)%29);labels.append(('artwork cumulative',v))
 base=np.array(keys); K=[];L=[]
 for m in masks:
  ix=t-np.cumsum(m); ix=np.maximum(ix,0)
  for sign in [-1,1]:
   v=sign*base[:,ix];v[:,m]=0;K.append(v);L.extend([(label,sign,tuple(f[m[f]]+1)) for label in labels])
 K=np.concatenate(K).astype(np.int16);K,idx=np.unique(K,axis=0,return_index=True);L=[L[j] for j in idx]
 def evaluate(x):return score((K+x)%29)
 sc=evaluate(s);j=sc.argmax();hits=0
 for _ in range(99):
  x=s.copy(); offset=0
  for l in lens:
   ids=np.arange(offset,offset+l);ids=ids[s[ids]!=0];x[ids]=rng.permutation(s[ids]);offset+=l
  hits+=evaluate(x).max()>=sc[j]
 print(i,n,len(K),score(s),sc[j],L[j],hits,flush=True)
