# Standalone localized check: reuse definitions from companion script, not previous outputs.
exec(open(str(__import__('pathlib').Path(__file__).with_name('lp1_branches_followup.py'))).read().split('T={')[0])
c=np.ones((29,29))
for i in solved:
 v=decode(i);np.add.at(c,(v[:-1],v[1:]),1)
log=np.log(c/c.sum(1,keepdims=True))
def score(v):return log[v[...,:-1],v[...,1:]].mean(-1)
s=raw(9); lens=[len(r) for _,_,r in page_arrays(9)]; base=sum(lens[:5]); st=base+45; en=st+23; p=s[st:en]; print('section offset',st+1,en,'raw score',score(p))
# Fit only to focus; evaluate adjacent 23 positions with identical shift and stream.
# Whole-section, page-reset, or line-reset streams; local F masks only, earlier F not skipped.
L=[]; K=[]; t=np.arange(len(s)); fixed=[1,13,17,23,29,41,82,174,201,205,319,464,1229]
for m in [1,-1]:
 for k in range(29): K.append(np.full(len(s),k));L.append(('affine',m,k))
# use known repeating keys in both directions, with all phases
for i in [1,5]:
 key=seq(d[i][1]['transformers'][0]['key'])
 for phase in range(len(key)):
  for sign in [-1,1]:K.append(sign*key[(t+phase)%len(key)]);L.append(('key',i,phase,sign))
# page or global position, with focal interruptions and consistent counter after them
for origin in [0,base,st]:
 for start in fixed:
  for mask in range(4):
   skip=np.array([st+j for k,j in enumerate([5,15]) if mask>>k&1],int);j=t-origin-np.searchsorted(skip,t,side='left');j=np.maximum(j,0)
   for sign in [-1,1]:
    k=sign*(ps[start-1+j]-1);k[skip]=0;K.append(k);L.append(('totient',origin,start,mask,sign))
K=np.asarray(K)%29;M=np.array([l[1] if l[0]=='affine' else 1 for l in L]); P=(M[:,None]*s+K)%29; v=P[:,st:en]; a0=score(v); b0=score(P[:,en:en+23]); sums=gp[v].sum(axis=1); b=a0.argmax(); print('candidate count',len(K),'best',L[b],a0[b],'next23',b0[b],'raw next',score(s[en:en+23]),'sum',sums[b]);print('checksum-preserving candidates',sum(sums==1229),'nonidentity',sum((sums==1229)&np.any(v!=p,axis=1)))
best_pres=np.flatnonzero((sums==1229)&np.any(v!=p,axis=1));print('best preserving',[(L[j],a0[j],b0[j]) for j in best_pres[np.argsort(a0[best_pres])[-3:]]]);
# null preserve F positions and focus composition, search all same candidates
hits=0
for _ in range(1999):
 x=p.copy(); ids=np.where(x!=0)[0];x[ids]=rng.permutation(x[ids]);hits+=score((M[:,None]*x+K[:,st:en])%29).max()>=a0[b]
print('controls',hits,'/1999'); print('focus no F sum',gp[p[p!=0]].sum());print('1229 index',sp.primepi(1229),'1033 index',sp.primepi(1033)); print('page13 punctuation spans',[(len(seq(x)),int(gp[seq(x)].sum())) for x in list(page_arrays(9))[5][1].split('.')]);print('p50 count',len(seq(d[14][1]['pages'][10]['text'])))
