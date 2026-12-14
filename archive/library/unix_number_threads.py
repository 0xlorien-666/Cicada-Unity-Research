from pathlib import Path
exec(Path(__file__).with_name('lp1_branches_followup.py').read_text().split('T={')[0])
from datetime import datetime,timezone
from collections import Counter
T=1294272797; H=1231507051321
print('Historical candidate timestamps: year weekday timestamp prime mod3301 mod1033')
for y in [2005,2009,2011,2014,2015]:
 t=datetime(y,1,6,0,13,17,tzinfo=timezone.utc); n=int(t.timestamp());print(y,t.strftime('%A'),n,sp.isprime(n),n%3301,n%1033)
print('time in seconds',797,'prime index',sp.primepi(797),'reverse minutes/seconds',17*60+13,'other magic time',divmod(3301,60))
print('PGP independent number arithmetic')
for n in [T,H,797,321,88394,1325734783,1595277641]:
 print(n,'hex',hex(n),'oct',oct(n),'factor',sp.factorint(n),'mod3301',n%3301,'mod1033',n%1033,'mod29',n%29)
print('2013 handle as milliseconds',datetime.fromtimestamp(H/1000,timezone.utc),'milliseconds totient',sp.totient(H%1000))
print('octal tag operations',[(k,v) for k,v in [('add',91+217),('xor',91^217),('and',91&217),('or',91|217)]])
P={p['number']:r for i in range(7,18) for p,t,r in page_arrays(i)}
# Fixed residue extraction across all six pages, both ends. Check equality across ordered pairs.
k=T%3301; six=[11,17,21,25,41,44]
print('Fixed timestamp residue split',k)
for p in six:
 r=gp[P[p]];print(p,len(r),int(r[:k].sum()),int(r[-k:].sum()),int(r[:-k].sum()),int(r[k:].sum()))
print('all reflected exact prefix/suffix matches at fixed length',[(p,q,int(gp[P[p][:k]].sum())) for p in six for q in six if p!=q and gp[P[p][:k]].sum()==gp[P[q][-k:]].sum()])
# Other weekday-compatible years through 2014: check timestamp residue as same split criterion, not fitted per page.
print('candidate years 1970-2014 Thursday or Tuesday, prime and residue')
for y in range(1970,2015):
 t=datetime(y,1,6,0,13,17,tzinfo=timezone.utc)
 if t.weekday() in (1,3):
  n=int(t.timestamp());print(y,t.strftime('%A'),sp.isprime(n),n%3301)
# Test timestamps as repeating numeric key bytes/digits on all unsolved sections, fit on first half and score second half. Uniform random keys with identical period as null.
c=np.ones((29,29))
for i in solved:
 v=decode(i);np.add.at(c,(v[:-1],v[1:]),1)
log=np.log(c/c.sum(1,keepdims=True))
def score(x): return log[x[...,:-1],x[...,1:]].mean(-1)
keys=[]
for n in [T,H,797,88394,1325734783,1595277641]:
 for name,k0 in [('decimal',list(map(int,str(n)))),('hex',[int(x,16) for x in f'{n:x}']),('octal',list(map(int,f'{n:o}'))),('bytes',list(n.to_bytes((n.bit_length()+7)//8,'big'))),('binary',list(map(int,f'{n:b}')))]:
  for k in [k0,k0[::-1]]:
   for shift in range(len(k)):
    keys.append((n,name,np.roll(k,shift)%29))
# fixed models independently fit each art section; F untouched vs regular not tested.
rng=np.random.default_rng(2011)
for i in range(7,16):
 v=raw(i);mid=len(v)//2
 def evaluate(kk):
  m=np.stack([np.resize(k,len(v)) for _,_,k in kk]);w=np.concatenate([(v+m)%29,(v-m)%29]);j=int(score(w[:,:mid]).argmax());return float(score(w[j,mid:])),float(score(v[mid:])),j
 obs,base,j=evaluate(keys); null=[]
 for _ in range(99):
  # preserve each key's period and reuse one random replacement for each number/representation family via common alphabet map
  perm=rng.permutation(29);kk=[(n,name,perm[k]) for n,name,k in keys];null.append(evaluate(kk)[0])
 print('key holdout',i,len(v),len(keys)*2,'winner',keys[j%len(keys)][:2],'score',round(obs,5),'raw',round(base,5),'null >=',sum(x>=obs for x in null),'/99')
