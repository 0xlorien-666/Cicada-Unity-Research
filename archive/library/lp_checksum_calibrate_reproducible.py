import numpy as np,re
from pathlib import Path
from sympy import primerange
A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
GP=np.array(list(primerange(2,110)))
prime=np.zeros(160000,dtype=bool); prime[list(primerange(2,len(prime)))]=True
# Load original community archive locally, or retrieve public JSON with --web.
# For local execution: python lp_checksum_calibrate.py /path/to/cicada_tools-main.zip
import sys, json, zipfile, urllib.request
names=['000_a_warning','006_an_instruction','001_welcome','012_wing_tree']
def load(name):
    if len(sys.argv)>1 and sys.argv[1] != '--web':
        with zipfile.ZipFile(sys.argv[1]) as z:
            return ''.join(p['text'] for p in json.loads(z.read(next(n for n in z.namelist() if n.endswith(name+'/section.json'))))['pages'])
    url='https://raw.githubusercontent.com/yo-yo-yo-jbo/cicada_tools/main/liber_primus/'+name+'/section.json'
    with urllib.request.urlopen(url,timeout=20) as r:
        return ''.join(p['text'] for p in json.load(r)['pages'])
warning,instruction,welcome,wing=map(load,names)
def parse(t):
 seq=[];cuts=[0]
 for ch in t:
  if ch in A:seq.append(A.index(ch))
  elif ch=='.' and len(seq)>cuts[-1]:cuts.append(len(seq))
 if len(seq)>cuts[-1]:cuts.append(len(seq))
 return np.array(seq),np.array(cuts)
def sums(x,cuts):return np.add.reduceat(GP[x],cuts[:-1],axis=-1)
def summarize(name,x,cuts,y):
 cs=sums(x,cuts);ps=sums(y,cuts);keep=np.diff(cuts)>=5
 print(name,'runes',len(x),'units',sum(keep),'prime C/P',prime[cs[keep]].sum(),prime[ps[keep]].sum(),'equal exact',sum(cs[keep]==ps[keep]),'equal mod29',sum((cs[keep]-ps[keep])%29==0),'both prime',sum(prime[cs[keep]]&prime[ps[keep]]))
 print('length C P primeC primeP',list(zip(np.diff(cuts)[keep],cs[keep],ps[keep],prime[cs[keep]].astype(int),prime[ps[keep]].astype(int))))
 return cs,ps,keep
x,c=parse(warning);y=28-x;cs,ps,keep=summarize('Warning',x,c,y)
# Test every affine alphabet map, split into odd/even sentence units (frozen split).
params=np.array([(a,b) for a in range(1,29) for b in range(29)])
def affine(name,x,c,true=None):
 S=sums((params[:,0,None]*x+params[:,1,None])%29,c);mask=np.diff(c)>=5;S=S[:,mask]; z=prime[S];tr=z[:,::2].sum(1);te=z[:,1::2].sum(1);mx=tr.max();win=tr==mx
 print(name,'affine candidates',len(params),'train best',mx,'tied',win.sum(),'heldout min median max',te[win].min(),np.median(te[win]),te[win].max(),'identity heldout',te[(params==[1,0]).all(1)][0])
 if true is not None:
  i=np.flatnonzero((params==true).all(1))[0];print('true rank by full prime count',1+sum(z.sum(1)>z[i].sum()),'ties',sum(z.sum(1)==z[i].sum()),'true train test',tr[i],te[i]); exact=S==S[i];print('exact checksums first 1,2,3 units candidates',[(exact[:,:k].all(1)).sum() for k in [1,2,3]])
affine('Warning',x,c,[28,28]); x,c=parse(instruction);summarize('Instruction',x,c,x);affine('Instruction',x,c,[1,0])
x,c=parse(welcome);key=np.array([A.index(r) for r in 'ᛞᛁᚢᛁᚾᛁᛏᚣ']);skip=np.zeros(len(x),bool);skip[[48,74,84,132,159,160,250,421,443,465,514]]=True;assert (x[skip]==0).all();clock=np.cumsum(~skip)-(~skip);y=(x-np.where(skip,0,key[clock%8]))%29;cs,ps,keep=summarize('Welcome',x,c,y)
# Exact known key perturbation benchmark: vary one key position (8*28), quantify which checksum detects it.
keys=[key.copy()];
for j in range(8):
 for k in range(29):
  if k!=key[j]:v=key.copy();v[j]=k;keys.append(v)
keys=np.array(keys);Y=(x[None,:]-np.where(skip[None,:],0,keys[:,clock%8]))%29;S=sums(Y,c)[:,keep];target=ps[keep];print('Welcome one-symbol key alternatives',len(keys)-1,'exact first heading survivors',sum(S[:,0]==target[0]),'exact first two survivors',sum((S[:,:2]==target[:2]).all(1)),'exact full survivors',sum((S==target).all(1)),'prime count >= true',sum(prime[S].sum(1)>=prime[target].sum()))
x,c=parse(wing);assert len(x)==1433;affine('Wing',x,c);print('Wing observed prime',sum(prime[sums(x,c)]),'runes',len(x))
from itertools import combinations
from sympy import primepi
print('--- sensitivity: all five-of-ten Warning splits, and all eleven-of-23 Wing splits sampled ---')
for name,t,true in [('Warning',warning,[28,28]),('Instruction',instruction,[1,0]),('Wing',wing,None)]:
 x,c=parse(t);S=sums((params[:,0,None]*x+params[:,1,None])%29,c);S=S[:,np.diff(c)>=5];z=prime[S];n=z.shape[1];k=n//2
 if n<=10:subsets=list(combinations(range(n),k))
 else:
  rng=np.random.default_rng(3301);subsets=[tuple(sorted(rng.choice(n,k,replace=False))) for _ in range(2048)]
 unique=0;actual_unique=0;actual_among=0;held=[];identity=[];pairs=[]
 i=np.flatnonzero((params==true).all(1))[0] if true is not None else None
 for ids in subsets:
  train=z[:,ids].sum(1);w=np.flatnonzero(train==train.max());h=z.sum(1)-train;unique+=len(w)==1;held.append(h[w].mean());identity.append(h[0]);
  if i is not None:actual_unique+=len(w)==1 and w[0]==i;actual_among+=i in w
 if i is not None:
  for a,b in combinations(range(n),2):pairs.append(sum((S[:,[a,b]]==S[i,[a,b]]).all(1)))
 print(name,'splits',len(subsets),'unique winners',unique,'true unique',actual_unique if i is not None else 'NA','true included',actual_among if i is not None else 'NA','avg heldout best-training ties',round(float(np.mean(held)),4),'identity avg heldout',round(float(np.mean(identity)),4),'exact two-checksum unique',sum(v==1 for v in pairs),'of',len(pairs))
print('2113 prime ordinal',primepi(2113),'1033',primepi(1033),'3301',primepi(3301),'109',primepi(109))
