from pathlib import Path
exec((Path(__file__).parent/'hollow_instruction_audit.py').read_text().split('# Train on solved')[0])
from itertools import product
# Four group elements: identity, negation, inversion, negative inversion.
E=np.array(E); O=np.full(29,-1); V=np.full(29,-1); M=[]
for x in range(1,29):
 if x in E or O[x]>=0:continue
 row=[x,(-x)%29,pow(x,-1,29),(-pow(x,-1,29))%29]; j=len(M);M.append(row)
 for k,y in enumerate(row):O[y]=j;V[y]=k
M=np.array(M);print('orbit table',M.tolist());assert len(set(M.ravel()))==24
L=np.ones((29,29))
for s in range(7):
 x=decode(s);np.add.at(L,(x[:-1],x[1:]),1)
L=np.log(L/L.sum(1,keepdims=True))
def score(x):return L[x[...,:-1],x[...,1:]].mean(-1)
# Hold exceptional symbols fixed; coordinate permutations act only on ordinary positions.
def perms(n):
 a=np.arange(n);p=[('id',a),('reverse',a[::-1])]
 for d in [1,2,3,4,5,7,8,11,13,14,23,28,29,50]:
  for sign in [-1,1]:p.append(('shift'+str(d*sign),np.roll(a,d*sign)))
 for b in [4,6,8,13,23,29,50]:
  for typ in ['reverse','evenodd','transpose']:
   t=[]
   for start in range(0,n,b):
    z=a[start:start+b]
    if typ=='reverse':z=z[::-1]
    elif typ=='evenodd':z=np.r_[z[::2],z[1::2]]
    else:
     if len(z)%2==0:z=z.reshape(2,-1).T.ravel()
    t.extend(z)
   p.append((typ+str(b),np.array(t)))
 return p
# Fix one coordinate, permute the other. State labels follow the actual group action.
def models(q):
 ids=np.flatnonzero(O[q]>=0); x=O[q[ids]];y=V[q[ids]]; pp=perms(len(ids)); out=[];tags=[]
 for name,p in pp:
  for which in [0,1]:
   for flip in [0,1,2,3]:
    z=q.copy(); z[ids]=M[x[p] if which==0 else x,(y[p] if which==1 else y)^flip];out.append(z);tags.append((name,which,flip))
 return np.array(out),tags
# Positive control, synthetic fractionation of solved LP2 Parable.
plain=decode(17);ids=np.flatnonzero(O[plain]>=0);sim=plain.copy();sim[ids]=M[O[plain[ids]],np.roll(V[plain[ids]],7)^2];z,tags=models(sim);ss=score(z);best=ss.argmax();exact=np.all(z==plain,axis=1); print('planted',len(plain),'models',len(z),'exact models',int(exact.sum()),'best',tags[best],'exact rank',1+int((ss>ss[exact].max()).sum()),'best exact',bool(exact[best]),'raw',score(sim),'plain',score(plain))
H=[seq(p['text']) for p in D[15]['pages']];z,tags=models(H[0]);z2,tags2=models(H[1]);assert tags==tags2; tr=score(z);te=score(z2);win=tr.argmax();obs=te[win];print('Hollow selected',tags[win], 'train',tr[win],'test',obs,'raw scores',[float(score(x)) for x in H],'test best',te.max(),'models',len(tags))
# Efficient controls: all search choices repeated on shuffled page-54, evaluation on shuffled page-55.
rng=np.random.default_rng(330129); null=[]; maxs=[]
for j in range(600):
 q=[]
 for h in H:
  r=h.copy();ix=np.flatnonzero(O[h]>=0);r[ix]=rng.permutation(r[ix]);q.append(r)
 a,_=models(q[0]);b,_=models(q[1]);ww=score(a).argmax();null.append(score(b[ww]));maxs.append(score(b).max())
print('Hollow control',sum(np.array(null)>=obs),len(null),'best test corrected',sum(np.array(maxs)>=te.max()),len(maxs))
# Cross-section test on unchanged manuscript: does suppression of repetitions localize to one channel?
# Compare same-orbit, same-state and both among adjacent ordinary runes. Exact inventory-preserving permutation expectations.
print('section | ordinary pairs | same orbit obs/exp | same state obs/exp | both obs/exp | neither obs/exp')
for s in range(7,18):
 q=seq(text(s));i=np.flatnonzero((O[q[:-1]]>=0)&(O[q[1:]]>=0));a=q[i];b=q[i+1];o=O[a]==O[b];v=V[a]==V[b];r=q[O[q]>=0];n=len(r);c=np.bincount(r,minlength=29);co=np.bincount(O[r],minlength=6);cv=np.bincount(V[r],minlength=4);e=np.array([(co*(co-1)).sum(),(cv*(cv-1)).sum(),(c*(c-1)).sum()])*len(i)/(n*(n-1));print(s,len(i),[int(o.sum()),round(e[0],2)],[int(v.sum()),round(e[1],2)],[int((o&v).sum()),round(e[2],2)],[int((~o&~v).sum()),round(len(i)-e[0]-e[1]+e[2],2)])
# pooled unsolved, retaining page rune inventories & exception positions for the null.
pages=[seq(p['text']) for s in range(7,16) for p in D[s]['pages'] if len(seq(p['text']))>1]
def stat(q):
 a=q[:-1];b=q[1:];m=(O[a]>=0)&(O[b]>=0);o=(O[a]==O[b])&m;v=(V[a]==V[b])&m;return np.array([o.sum(),v.sum(),(o&v).sum(),m.sum()])
ob=sum(map(stat,pages));ns=[]
for j in range(1200):
 z=np.zeros(4,int)
 for h in pages:
  q=h.copy();i=np.flatnonzero(O[q]>=0);q[i]=rng.permutation(q[i]);z+=stat(q)
 ns.append(z)
ns=np.array(ns);print('pooled adjacent stats',ob.tolist(),'null means',ns.mean(0).tolist(),'null sd',ns.std(0).tolist(),'lower tails',np.sum(ns<=ob,axis=0).tolist(),'B',len(ns))
# Stronger control: permute the 24 ordinary labels, keeping the full actual transition graph (including all equal-symbol transitions).
C=np.zeros((29,29),int)
for q in pages:
 a=q[:-1];b=q[1:];m=(O[a]>=0)&(O[b]>=0);np.add.at(C,(a[m],b[m]),1)
ordinary=np.flatnonzero(O>=0);c=C[np.ix_(ordinary,ordinary)];np.fill_diagonal(c,0)
def groupstat(o,v):return np.array([c[o[:,None]==o].sum(),c[v[:,None]==v].sum()])
obs=groupstat(O[ordinary],V[ordinary]);N=20000;z=[]
for _ in range(N):
 p=rng.permutation(24);z.append(groupstat(O[ordinary][p],V[ordinary][p]))
z=np.array(z);print('conditional label control excluding repeats: observed',obs.tolist(),'mean',z.mean(0).tolist(),'sd',z.std(0).tolist(),'lower tails',np.sum(z<=obs,axis=0).tolist(),'upper tails',np.sum(z>=obs,axis=0).tolist(),'B',N)
# For a comparison baseline, solved LP1 plaintext and solved LP2 plaintext same fixed grouping.
for name,qq in [('LP1 plaintext',[decode(s) for s in range(7)]),('LP2 solved plaintext',[decode(s) for s in [16,17]])]:
 o=sum(map(stat,qq));print(name,'same orbit/state/both/total',o.tolist())
