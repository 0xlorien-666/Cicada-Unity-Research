from pathlib import Path
exec((Path(__file__).parent/'hollow_instruction_audit.py').read_text().split('# Train on solved')[0])
from collections import defaultdict
from sympy import mobius,divisors
rng=np.random.default_rng(3301)
L=np.ones((29,29))
for s in range(7):
 x=decode(s);np.add.at(L,(x[:-1],x[1:]),1)
L=np.log(L/L.sum(1,keepdims=True))
def score(x):return L[x[...,:-1],x[...,1:]].mean(-1)
H=seq(text(15)); Q=seq(text(16));print('Control page56 raw / decoded',score(Q),score(decode(16)),flush=True)
print('page56 transformers',D[16]['transformers'])
for k in range(1,5):
 key=np.array([(pow(int(p),k,29)-1)%29 for p in P]);m=np.ones(len(Q),bool);m[D[16]['transformers'][0].get('interrupt_indices',[])]=False
 x=Q.copy();x[m]=(x[m]-key[:m.sum()])%29
 print('page56 J',k,score(x))
I=[];K=[];lab=[]
for k in range(1,5):
 key=np.array([(pow(int(p),k,29)-1)%29 for p in P])
 for rev in [0,1]:
  for reset in [0,1]:
   g=[np.arange(232),np.arange(232,308)] if reset else [np.arange(308)]
   if rev:g=[a[::-1] for a in g[::-1]]
   idx=np.concatenate(g)
   for skip in [0,1]:
    for off in [0,84]:
     for sign in [-1,1]:
      kk=[]
      for a in g:
       m=H[a]!=0 if skip else np.ones(len(a),bool);b=np.zeros(len(a),int);b[m]=sign*key[off:off+m.sum()];kk.extend(b)
      I.append(idx);K.append(kk);lab.append((k,rev,reset,skip,off,sign))
I=np.array(I);K=np.array(K);obs=score((H[I]+K)%29);print('Hollow raw',score(H),'models',len(I))
orders=np.array(lab)[:,0]
for k in range(1,5):
 ids=np.flatnonzero(orders==k);w=ids[obs[ids].argmax()];print('Hollow best J',k,lab[w],obs[w])
N=4000;maxes=[];per=[];groups=[np.flatnonzero(H[:232]!=0),232+np.flatnonzero(H[232:]!=0)]
for _ in range(N//50):
 x=np.tile(H,(50,1))
 for ids in groups:x[:,ids]=rng.permuted(x[:,ids],axis=1)
 v=score((x[:,I]+K)%29);maxes.extend(v.max(1));per.extend(np.stack([v[:,orders==k].max(1) for k in range(1,5)],1))
print('J family maximum tail',sum(np.array(maxes)>=obs.max()),N)
print('per order tails',[(np.array(per)[:,k-1]>=obs[orders==k].max()).sum() for k in range(1,5)],flush=True)
def kas(x):
 counts=np.zeros(121,int);gaps=[]
 for n in [3,4]:
  d=defaultdict(list)
  for i in range(len(x)-n+1):d[tuple(x[i:i+n])].append(i)
  for g in d.values():
   for j in range(len(g)):
    for i in range(j):gaps.append(g[j]-g[i])
 for d in gaps:counts[2:]+=d%np.arange(2,121)==0
 return counts,len(gaps)
obs2,ng=kas(H);print('Kasiski gaps trigrams+4grams',ng,'periods',[(i,int(obs2[i])) for i in [7,14,22,28,29,44,50,60,64,88]])
out=[]
for _ in range(N):
 x=H.copy()
 for ids in groups:x[ids]=rng.permutation(x[ids])
 out.append(kas(x)[0])
out=np.array(out);mu=out[:1000].mean(0);sd=out[:1000].std(0);valid=np.arange(2,121)[sd[2:]>0];z=(obs2[valid]-mu[valid])/sd[valid];print('top periods standardized',[(int(valid[i]),int(obs2[valid[i]]),round(float(z[i]),3)) for i in np.argsort(z)[-5:][::-1]]);print('period max adjusted tail',sum(((out[1000:,valid]-mu[valid])/sd[valid]).max(1)>=z.max()),3000)
print('J2 residue support',len(set((gp.astype('int64')**2-1)%29)),sorted(set((gp.astype('int64')**2-1)%29)))
for n in [299,308,1729,8671,1033*3301]:
 phi=int(totient(n));j2=sum(int(mobius(d))*(n//d)**2 for d in divisors(n));print('number',n,'phi',phi,'J2',j2,'J2 mod29',j2%29,'mu',mobius(n),'ratio',j2//phi)
# Additional page holdout: choose J-family schedule using page54 alone, evaluate on page55.
# Reorder each candidate output back into its own direction, and score each page independently.
a=(H[I]+K)%29
s54=np.array([score(x[i<232]) for x,i in zip(a,I)]);s55=np.array([score(x[i>=232]) for x,i in zip(a,I)]);w=s54.argmax();print('page54 selected',lab[w],s54[w],'page55',s55[w],'raw55',score(H[232:]))
for k in [2,4]:
 ids=np.flatnonzero(orders==k);w=ids[s54[ids].argmax()];print('J page54 selected',lab[w],s54[w],'page55',s55[w])
print('J4 raw key support',len(set((gp.astype('int64')**4-1)%29)))
