import numpy as np, itertools, zipfile,json
from pathlib import Path
from sympy import primerange
from collections import Counter
Z=zipfile.ZipFile(Path(__file__).parent/'recovered/cicada_tools-main.zip')
A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'; P=np.array(list(primerange(2,10000))); I=np.arange(29); gp=P[:29]
D={int(n.split('/')[-2][:3]):json.loads(Z.read(n)) for n in Z.namelist() if n.endswith('section.json')}
def seq(t): return np.array([A.index(c) for c in t if c in A],dtype=int)
def text(s): return ''.join(p['text'] for p in D[s]['pages'])
def decode(s):
 x=seq(text(s))
 for tr in D[s]['transformers']:
  m=np.ones(len(x),bool);m[tr.get('interrupt_indices',[])]=False
  if tr['type']=='AtbashTransformer':x=28-x
  elif tr['type']=='ShiftTransformer':x=(x+tr['shift'])%29
  elif tr['type']=='VigenereTransformer':x[m]=(x[m]-np.resize(seq(tr['key']),m.sum()))%29
  elif tr['type']=='TotientPrimeTransformer':x[m]=(x[m]-P[:m.sum()]+1)%29
 return x
L=np.ones((29,29))
for s in range(7):
 x=decode(s);np.add.at(L,(x[:-1],x[1:]),1)
L=np.log(L/L.sum(1,keepdims=True))
def score(x):return L[x[...,:-1],x[...,1:]].mean(-1)
print('positive control',score(seq(text(16))),score(decode(16)),score(decode(17)))
inv=np.array([0]+[pow(int(i),-1,29) for i in I[1:]])
F={'Klein':np.array([I,-I%29,inv,-inv%29]),'quarter':np.array([I,17*I%29,28*I%29,12*I%29])}
# physical state labels follow page 56,23,7,constructed = 01,10,00,11. Assign each permutation of three nonidentity operations; phase/direction traverse all four states. For cyclic model test four cyclic phases and both directions only.
def build(x,layer,offsets):
 n=len(x);idx=np.arange(n); maps=[]; labels=[]
 for group,fs in F.items():
  orders=list(itertools.permutations([1,2,3])) if group=='Klein' else [(1,2,3),(3,2,1)]
  for perm,phase in itertools.product(orders,range(4)):
   # Klein sequence is derived from observed dot order with identity at the third marker. Cyclic sequence natural.
   order=np.array([perm[0],perm[1],0,perm[2]] if group=='Klein' else [0,*perm]); states=order[(layer+phase)%4]; f=fs[states]; fi=np.argsort(f,axis=1)
   for off,rev,skip in itertools.product(offsets,[False,True],[False,True]):
    path=idx[::-1] if rev else idx; active=path[x[path]!=0] if skip else path; t=np.zeros(n,int); t[active]=(P[off:off+len(active)]-1)%29
    z=fi[np.arange(n)[:,None],(f-t[:,None])%29]; z=np.asarray(z,np.int8);maps.append(z);labels.append((group,perm,phase,off,rev,skip))
 # baseline all coordinates unchanged, same schedules
 for off,rev,skip in itertools.product(offsets,[False,True],[False,True]):
  path=idx[::-1] if rev else idx;active=path[x[path]!=0] if skip else path;t=np.zeros(n,int);t[active]=(P[off:off+len(active)]-1)%29;maps.append(((I[None,:]-t[:,None])%29).astype(np.int8));labels.append(('baseline',(),0,off,rev,skip))
 M=np.array(maps);M,ix=np.unique(M,axis=0,return_index=True);return M,[labels[i] for i in ix]
def evaluate(x,layer,groups,offsets,B,seed):
 M,labels=build(x,layer,offsets);n=len(x);pos=np.arange(n);o=score(M[:,pos,x]);k=o.argmax();base=np.array([l[0]=='baseline' for l in labels]); print('models',len(M),'raw',score(x),'best',labels[k],o[k],'best baseline',o[base].max());
 rng=np.random.default_rng(seed);tail=0;delta=0;obsdelta=o[~base].max()-o[base].max();
 for _ in range(B//10):
  q=np.tile(x,(10,1));
  for ids in groups:q[:,ids]=rng.permuted(q[:,ids],axis=1)
  ss=score(M[np.arange(len(M))[None,:,None],pos[None,None,:],q[:,None,:]])
  tail+=sum(ss.max(1)>=o.max());delta+=sum(ss[:,~base].max(1)-ss[:,base].max(1)>=obsdelta)
 print('null maximum',tail,B,'increment over baseline',obsdelta,'null increment',delta,B)
 return labels[k], M[k,pos,x]
raw=D[15]['pages'][1]['text'];x=seq(raw);line=np.repeat(np.arange(len(raw.splitlines())),[len(seq(s)) for s in raw.splitlines()]);groups=[np.where((line==j)&(x!=0))[0] for j in np.unique(line)]
print('page55 printed lines',np.bincount(line));lab,y=evaluate(x,line,groups,[0,84,85,229],1000,551)
H=seq(text(15)); r,c=np.indices((14,22));rings=np.minimum.reduce([r,13-r,c,21-c]).ravel();groups=[np.where((rings==j)&(H!=0)&((np.arange(308)<232)==p))[0] for j in range(7) for p in [True,False]]
print('whole Hollow rings, original output order');evaluate(H,rings,groups,[0,84,85],1000,308)
# Structural reason why group switch isn't uniquely an instruction: affine conjugation gives only scaled translation. Inversion conjugation gives fractional-linear permutation, with zero special handling.
print('Klein state example t=7',[(str(j),fs.tolist()) for j,fs in enumerate(F['Klein'])]);print('mod29 multiplicative phase cycle', [pow(27,j,29) for j in range(28)])
