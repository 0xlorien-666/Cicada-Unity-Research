import zipfile,json,numpy as np,sympy as sp
z=zipfile.ZipFile('/mnt/data/cicada_tools-main.zip'); a='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
d={int(n.split('/')[-2][:3]):json.loads(z.read(n)) for n in z.namelist() if n.endswith('section.json')}
def seq(i):return np.array([a.index(c) for p in d[i]['pages'] for c in p['text'] if c in a])
counts=np.ones((29,29));
for i in [2,4,6]:
 s=seq(i);np.add.at(counts,(s[:-1],s[1:]),1)
log=np.log(counts/counts.sum(1,keepdims=True)); primes=np.array(list(sp.primerange(2,100000)))
starts=sorted(set([1,3,5,7,10,13,17,23,29,41,55,59,60,61,82,109,174,319,421,464,1033,3301]+[int(sp.primepi(v)) for v in [13,17,41,59,109,421,1033,3301]]))
rng=np.random.default_rng(3301)
def run(i):
 s=seq(i);n=len(s);f=np.flatnonzero(s==0); lens=[sum(c in a for c in p['text']) for p in d[i]['pages']]; masks=[np.zeros(n,dtype=bool)]
 if i==15:
  for b in range(1,2**len(f)):
   m=np.zeros(n,dtype=bool);m[f]=[(b>>j)&1 for j in range(len(f))];masks.append(m)
 keys=[];labels=[]
 for m in masks:
  for reset in [False,True]:
   ix=np.arange(n)-np.cumsum(m)
   if reset:
    for t in np.cumsum(lens)[:-1]:ix[t:]-=ix[t]+int(m[t])
   for st in starts:
    k=(primes[np.maximum(0,ix+st-1)]-1)%29;k[m]=0
    for sign in [-1,1]:keys.append(sign*k);labels.append((st,reset,sign,tuple((np.flatnonzero(m)+1).tolist())))
 K=np.array(keys,dtype=np.int16);_,idx=np.unique(K,axis=0,return_index=True);K=K[idx]; labels=[labels[j] for j in idx]
 def scores(x):
  v=(K+x)%29;return log[v[:,:-1],v[:,1:]].mean(1)
 sc=scores(s);j=sc.argmax();null=[]
 for _ in range(99):
  x=s.copy();non=np.flatnonzero(s!=0);x[non]=rng.permutation(s[non]);null.append(scores(x).max())
 print(i,n,len(K),log[s[:-1],s[1:]].mean(),sc[j],labels[j],sum(v>=sc[j] for v in null),flush=True)
print('starts',starts,'control',log[seq(17)[:-1],seq(17)[1:]].mean(),flush=True)
for i in [13,15]:run(i)
