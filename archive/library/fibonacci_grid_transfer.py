import numpy as np, zipfile,json
from sympy import primerange
from pathlib import Path
z=zipfile.ZipFile('/mnt/data/recovered/cicada_tools-main.zip'); A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
D={int(n.split('/')[-2][:3]):json.loads(z.read(n)) for n in z.namelist() if n.endswith('section.json')};P=np.array(list(primerange(2,10000)));fib=np.array([0,1,2,3,5,8,13,21,34,55,89,144,233,377,610,987]);
def seq(t):return np.array([A.index(c) for c in t if c in A],int)
def text(s):return ''.join(p['text'] for p in D[s]['pages'])
def dec(s):
 x=seq(text(s));
 for tr in D[s]['transformers']:
  m=np.ones(len(x),bool);m[tr.get('interrupt_indices',[])]=False;n=tr['type']
  if n=='AtbashTransformer':x=28-x
  elif n=='ShiftTransformer':x=(x+tr['shift'])%29
  elif n=='VigenereTransformer':x[m]=(x[m]-np.resize(seq(tr['key']),m.sum()))%29
  elif n=='TotientPrimeTransformer':x[m]=(x[m]-P[:m.sum()]+1)%29
 return x
L=np.ones((29,29))
for s in range(7):
 x=dec(s);np.add.at(L,(x[:-1],x[1:]),1)
L=np.log(L/L.sum(1,keepdims=True))
def score(x):return L[x[...,:-1],x[...,1:]].mean(-1)
x=seq(text(10)); split=sum(len(seq(p['text'])) for p in D[10]['pages'][:4]);print('Mobius length split',len(x),split)
print('fib primes',P[fib]); print('fib totient',(P[fib]-1)%29)
print('p56 raw/known decoded',score(seq(text(16))),score(dec(16)))
# Clock phases, orientation, two starting positions, two skip conventions and sign. Fixed heldout after p18.
ks=np.array([fib%29,(P[fib]-1)%29]);labs=[];I=[];masks=[];signs=[]
for start in [0,20]:
 for skip in [False,True]:
  m=np.arange(len(x))>=start
  if skip:m &= x!=0
  t=np.cumsum(m)-1
  for direction in [1,-1]:
   for phase in range(16):
    for sign in [-1,1]:
     I.append((direction*t+phase)%16);masks.append(m);signs.append(sign);labs.append((start,skip,direction,phase,sign))
I=np.array(I);masks=np.array(masks);signs=np.array(signs)[:,None];
# Test both registers independently. No fit on heldout. Compare with shuffled register, preserving its exact multiset.
def evaluate(k):
 y=(x[None,:]+k[I]*masks*signs)%29
 return score(y[:,:split]),score(y[:,split:])
print('raw train/test',score(x[:split]),score(x[split:]))
rng=np.random.default_rng(3301);B=1000
for name,k in zip(['fib index','fib totient'],ks):
 a,b=evaluate(k); j=a.argmax(); print(name,'models',len(a),'best train',labs[j],a[j],'holdout',b[j],'best retrospective holdout',b.max())
 nt=[];nh=[]
 for _ in range(B):
  u,v=evaluate(rng.permutation(k));i=u.argmax();nt.append(u[i]);nh.append(v[i])
 print('null train p',(1+np.sum(np.array(nt)>=a[j]))/(B+1),'heldout p',(1+np.sum(np.array(nh)>=b[j]))/(B+1),'holdout null mean',np.mean(nh))
# Known page 56 control: periodic Fibonacci versus actual consecutive prime stream with documented interruption.
y=seq(text(16));m=np.ones(len(y),bool);m[56]=False
for name,k in zip(['fib index','fib totient'],ks):
 q=y.copy();q[m]=(q[m]-np.resize(k,m.sum()))%29;print('p56 fixed',name,score(q),'matches known',np.sum(q==dec(16)),'of',len(q))
# GP residue ambiguity under actual differential model: use fixed candidate keys; compare support and marginal residue probabilities on heldout.
counts=np.ones(29)
for s in range(7):np.add.at(counts,(P[dec(s)]%29),1)
counts/=counts.sum();allowed=np.isin(np.arange(29),P[:29]%29);d=np.diff(x,prepend=0)%29
for name,k in zip(['fib index','fib totient'],ks):
 for sign in [-1,1]:
  q=(d+sign*k[np.arange(len(d))%16])%29
  print('differential fixed',name,sign,'unsupported',np.sum(~allowed[q]),'of',len(q),'logprob',np.log(counts[q]).mean())
print('unsupported residues',np.flatnonzero(~allowed))
