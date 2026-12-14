from pathlib import Path
from math import gcd
from collections import Counter
import numpy as np
from sympy import primepi,isprime
# reuse the exact three-page rune transcription embedded in previous audit
import numpy as np
from sympy import primepi
from collections import Counter
A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
P=np.array([2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109])
# exact rune transcription of the cited public section, excluding punctuation.
pages=['''ᛋᚻᛖᚩᚷᛗᛡᚠ-ᛋᚣᛖᛝᚳ.ᚦᛄᚷᚫ-ᚠᛄᛟ-
ᚩᚾᚦ-ᚾᛖᚹᛒᚪᛋᛟᛇᛁᛝᚢ-ᚾᚫᚷᛁᚦ-ᚻᛒᚾᛡ-
ᛈᛒᚾ-ᛇᛄᚦ-ᚪᛝᚣᛉ-ᛒᛞᛈ-ᛖᛡᚠᛉᚷᚠ-
ᛋᛈᛏᚠᛈᚢᛝᚣᛝᛉᛡ-ᚣᚻ-ᛒᚢ-ᚷᚩᛈ-ᛝᚫᚦ-ᛁ
ᚫᚻᛉᚦᛈᚷ-ᚣᚠᛝᚳᛄ-ᚦᚪᛗᛁᛝᛁᛡᚣ-ᚻᛇ-ᛏᚻᚫ
ᛡ-ᛉᚣ-ᛖᚢᛝ-ᚳᚠᚾ-ᛇᚦᛄᛁᚦ-ᚦᛈ-ᚣᛝᛠ-ᚣᚾ
ᛖᚣ-ᛞᛉᛝᚹ-ᛒᚳᛉᛞᛒᚠ-ᛗᛏᚾᛖ-ᛠᛄᚾᛚᚷ
ᛒ-ᛉᚷᚦ.ᚣᛁᛞᚪ-ᛝᚷᛗᛄᚱᚩᛚᛇ-ᚣᛏᛈᛁᚦᛞᛄ-
ᛟᚻᛚ-ᛠ-ᚠᛉᚫᛈᚷᛉ-ᚠᛚᚹᛇᛏᚫ-ᚠᚷᚾ-ᛗᛇᛚᚾ-
ᛝᛗᚠᚱᛡ-ᚪᛋ-ᛠᛗᛝᛉᛉᛇᛞᛒ-ᛟᛞᛗᚩ-ᛠ
ᛇᚻ-ᛞᛝᚷ-ᛟᛝᛚᚢᚱᚾᛏ-ᚫᛋᚣᚢᚻᚱᛏ-ᚻᚳ-ᛋᛟ
ᛏᛟᛝᚢᚱ-ᛋ-ᚠᚩᛖᚹᛠᛟᛚᚠᚫ-ᛗᚱᛝ-ᛞᚪᛗᚱ-ᚹ''','''ᚪᛁᛗᛋᚾ-ᛋᛟᚱᚢᚹᛋᛚᛡ.ᛟᚪᚫᛝᛋᛞᛈᛏ-ᚳᚱᚦ
ᛡ-ᚱᛒᚩᛞᚦᚠ-ᚣᛉᛁᛏ.ᛟᛁ-ᚠᛚᚩ-ᚠᛠ-ᚱᚩᛟᛗᚻ
ᛗᚷᛈᚻ-ᚫᚻᚾᚩᚻᚣ-ᛟᛋᛚ-ᚾᚷ-ᚫᚣ-ᛟᚳᛒᛚᛄ-ᛝ
ᛚᛟ-ᚫᛄᛠᚹ-ᛠᚦᚩ-ᛒᛟᚣ-ᚳᚠᚳᛄ-ᛚᚫ.ᚾ-ᚦᛈ-
ᚢᛉ-ᛟᛉᚷ-ᛈᚠᛋᛇᚫᛟ-ᛝᛈᛇᚩᛖᚪ-ᚷᚫᛡᛝᚦᚩ
-ᛈᚪᛟᚦᚱᛝᚫ-ᚳᛋᛒᛇᚣᚻ-ᛏᛉᛖᛚᚱ.ᚷᚹᚣ-ᛄᚠ
ᛁᚾᛡᚳᚣᛠᛁᛡ-ᚩᚦ-ᛖᚳᚫᚳᛉᛡᛠ-ᚩᛚᚳ-ᚠᚱ
ᛞᛝᛖᚢ-ᛞᚳᛚᛠᛋᛉᚳᚷᛡ.ᚹᛋᚦ-ᚠᛞᛝ-ᛁᛡ
ᛗᚪᚫᚷ-ᚹᛋ-ᚾᛞ-ᚳᛈᚦᛉᛈᛠᛠ-ᚹᚢ-ᛠᚹ-ᚠᚹ
ᛄᚣ-ᛉᛞᚹᚳᚷᚳᛟ-ᛞᛉᛟ-ᚱᛡᚷ-ᚾᛈᚪᚣᛈ-ᚳ
ᚣᚻ-ᚠᛖᛄᛠᚾ-ᛟᚫ-ᚢᚪ-ᚻᚱ-ᛖᛠᚦᚠᛄᚪ-ᛚᛉ
ᛋᛏ-ᛗᚠᛚᚠᛏ-ᚷᛁᚦ-ᚢᛚᚷ-ᛉᛠᛏᛋᛚᛄᛈ-ᛚᛉᛁ''','''ᛟᛗ-ᚢ.ᚻᛏ-ᛒᛇᛚᛞᚻᛒᛗ-ᛠᚱᛒ-ᚾᚻᛒᛖᚷᛇ-
ᛞᛚᚹᛇᛡᛈᚩ-ᚻᛖᛠ-ᚹᛁᚱᛁᚻ-ᚢᚦᚻᚣ-ᚾᛉᛒᚷᛄ
ᛈᚢ-ᛝᛠᚠᚾᛁᛖᛞᛡᛝᚱ-ᛞᛒᛄᛡᛟᛗᛁ-ᚠᛏ-ᛄ
ᛞᛁᚦᚱᛚᛋ-ᛖᛇᚩᚷᛒᛏᛞ-ᚦᚪᚾᚳᚣ-ᛡᛋᚦᛞ-ᛝᚠᛚ
ᛖᚷᚻᚳ-ᛖᚩᛁᛏᚾᛉ-ᛈᛏᚠᚻᚱᛞᛖᚠᛏ-ᚫᚹᚻ-ᛒ
ᚳ-ᚠ-ᛈᚪᛚᚢᛠᚾᛚᛄ-ᛄᚳᛚᚹᛠᛞᚢᛞᛇ-ᛠᛉ
ᛞᚹᚻᛠ-ᚦᛡᚫᚳᛚᛏᚹᛖᛁᚳ-ᛈᛟᛞᚳ-ᚾᚻᚪ-ᚱᛁᚷ
ᚦᛠᛖᛏᚷ-ᚦᚻᚩᛡᚹᚫᛄᛖ-ᛝᛠᛞ-ᚩᚫ-ᚪᛚ-ᛒᛄ
ᚳᚢᛉᛏᚪᛒᛄᛈ-ᚠᛠ-ᚻᛞᚾᛡᚢᛈᛋᚢᚹ.''']
def ix(t): return np.array([A.index(c) for c in t if c in A])

x=np.concatenate([ix(t) for t in pages]); assert len(x)==729 and P[x].sum()==36781
cuts={0,len(x)}; n=0
for c in ''.join(pages):
 if c in A:n+=1
 elif c in '-.':cuts.add(n)
for n in [676,729]:
 for d in [99,110,11]:
  print('cycle',n,d,'number',gcd(n,d),'length',n//gcd(n,d))
print('word 377..383 residues mod9',np.arange(376,383)%9)
print('99 cycles by residue: len,GP,index,F,prime?')
for r in range(9):
 a=x[r::9]; print(r,len(a),P[a].sum(),a.sum(),sum(a==0),isprime(int(P[a].sum())))
# test equality of 8- and 6-rune blocks, starts at an actual boundary; require ends at boundaries as well
# 0: consecutive 8+6, 99/110: offsets of starting address, both directions
pairs=[]
for lag in [8,99,-99,110,-110]:
 p=np.array([(i,i+lag) for i in sorted(cuts) if i+8 in cuts and i+lag in cuts and i+lag+6 in cuts and 0<=i+lag<=723 and i<=721],dtype=int).reshape(-1,2)
 pairs.append(p);print('boundary-aligned 8/6 starts lag',lag,'n',len(p),'pairs',p.tolist())
# also test all starts (not just boundaries), as a fixed broader control
allpairs=[np.array([(i,i+lag) for i in range(722) if 0<=i+lag<=723],dtype=int) for lag in [8,99,-99,110,-110]]
def calc(y,ps):
 q=np.r_[0,np.cumsum(y)];g=np.r_[0,np.cumsum(P[y])]; out=[]
 for p in ps:
  a,b=p.T; ii=q[a+8]-q[a];jj=q[b+6]-q[b];gg=g[a+8]-g[a];hh=g[b+6]-g[b]; m=(ii==jj)&(gg==hh)
  out.append((int(m.sum()),int((m&(ii==93)&(gg==338)).sum())))
 return np.array(out)
print('actual boundaries',calc(x,pairs).tolist());print('actual all starts',calc(x,allpairs).tolist())
for p in allpairs:
 q=np.r_[0,np.cumsum(x)];g=np.r_[0,np.cumsum(P[x])];a,b=p.T; mask=(q[a+8]-q[a]==q[b+6]-q[b])&(g[a+8]-g[a]==g[b+6]-g[b]);print('equal pairs 1-based',[(int(i+1),int(j+1),int(q[i+8]-q[i]),int(g[i+8]-g[i])) for i,j in p[mask]])
rng=np.random.default_rng(676729); N=20000
ids=[]; start=0
for t in pages:
 end=start+len(ix(t)); a=np.arange(start,end);ids.append(a[x[a]!=0]);start=end
obs=np.concatenate([calc(x,pairs),calc(x,allpairs)])
null=np.zeros((N,10,2),dtype=int)
for t in range(N):
 y=x.copy()
 for a in ids:y[a]=rng.permutation(y[a])
 null[t]=np.concatenate([calc(y,pairs),calc(y,allpairs)])
print('null means',null.mean(axis=0).tolist());print('p upper',((1+(null>=obs).sum(0))/(N+1)).tolist()); print('any exact target boundary',sum(null[:,:5,1].sum(1)>0),'any exact target all starts',sum(null[:,5:,1].sum(1)>0))
# list seven-letter words and the GP ordinal 81 target
words=[(i,j) for i,j in zip(sorted(cuts),sorted(cuts)[1:]) if j-i==7]
print('7-rune words',len(words));print('seven words addresses/index/GP',[(i+1,j,int(x[i:j].sum()),int(P[x[i:j]].sum())) for i,j in words]);
# fixed GP 353 and 383 and sum 99 and 110 at actual words or phrases exactly 12,14 runes
for n,s,g in [(12,99,353),(14,110,383),(8,93,338),(6,93,338),(7,111,419)]:
 pos=[i for i in range(len(x)-n+1) if x[i:i+n].sum()==s and P[x[i:i+n]].sum()==g];print('target',n,s,g,'all positions 1-based',[(i+1,i in cuts,i+n in cuts) for i in pos])
# independent fixed 99/110 circular-orbit and equal-length double-checksum tests.
lengths=[6,7,8,12,14]
keys=[(d,k) for d in [99,110] for k in lengths]
ps=[]
for d,k in keys:
 p=np.array([(i,i+d) for i in sorted(cuts) if i+k in cuts and i+d in cuts and i+d+k in cuts and i+d+k<=len(x)],dtype=int).reshape(-1,2); ps.append(p)
def features(y):
 q=np.r_[0,np.cumsum(y)];g=np.r_[0,np.cumsum(P[y])]; out=[]
 for (d,k),p in zip(keys,ps):
  a,b=p.T; out.append(int(((q[a+k]-q[a]==q[b+k]-q[b])&(g[a+k]-g[a]==g[b+k]-g[b])).sum()))
 return out
print('fixed equal-length boundary pair tests',[(key,len(p),v) for key,p,v in zip(keys,ps,features(x))]);
# primality lookup and observed cycle properties
prime_lookup=np.array([isprime(i) for i in range(81*109+1)])
obsprime=sum(prime_lookup[P[x.reshape(81,9)].sum(0)])
ns=np.zeros(10000,dtype=int); nu=np.zeros((10000,len(keys)),dtype=int)
for t in range(len(ns)):
 y=x.copy()
 for a in ids:y[a]=rng.permutation(y[a])
 ns[t]=sum(prime_lookup[P[y.reshape(81,9)].sum(0)]);nu[t]=features(y)
print('99 orbit primes observed/mean/p',obsprime,ns.mean(),(1+sum(ns>=obsprime))/(1+len(ns)))
print('fixed equal-length null mean',nu.mean(0).tolist(),'any matches obs/null',sum(features(x)),(nu.sum(1)>0).mean())
