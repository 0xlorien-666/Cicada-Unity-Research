from pathlib import Path
exec(Path(__file__).with_name('lp1_branches_followup.py').read_text().split('T={')[0])
# The previous shared affine rule x -> 2x+9 fixes zero-based position 14.
# Explore multiplicative orbit readouts, not another affine stride search.
center=14;n=23; rng=np.random.default_rng(196)
params=[]; K=[]
for m in [2,12]:
 for sign in [1,-1]:
  u=np.array([(center+sign*7*pow(m,j,n))%n for j in range(11)])
  v=(2*center-u)%n
  assert len(set(u)|set(v))==22
  for inter in [False,True]:
   w=np.stack([u,v],axis=1).ravel() if inter else np.r_[u,v]
   for pos in [0,11,22]:
    K.append(np.insert(w,pos,center));params.append((m,sign,inter,pos))
K=np.array(K); assert all(len(set(k))==23 for k in K)
c=np.ones((29,29));
for i in solved:
 v=decode(i);np.add.at(c,(v[:-1],v[1:]),1)
log=np.log(c/c.sum(1,keepdims=True))
def score(v):return log[v[...,:-1],v[...,1:]].mean(-1)
focus=[];hold=[];other=[];plain=[]
for i in range(18):
 for p,t,r in page_arrays(i, i in solved):
  for j,l in enumerate(t.splitlines()):
   q=seq(l)
   if len(q)!=23:continue
   if i==9 and p['filename']=='13.jpg':focus.append(q)
   elif i==9:hold.append(q)
   elif i in solved:plain.append(q)
   else:other.append(q)
V=np.array(focus); sc=score(V[:,K]);joint=sc.mean(0); j=joint.argmax(); target=sc[0].argmax();
print('cycles',[(center+7*pow(2,k,23))%23 for k in range(11)],[(center-7*pow(2,k,23))%23 for k in range(11)])
print('models',len(K),'focus raw',score(V),'joint best',params[j],sc[:,j],'target best',params[target],sc[:,target]); print('sums',gp[V].sum(1),gp[V[:,K[j]]].sum(1))
N=10000; h=0; f=0
for _ in range(N):
 W=np.array([rng.permutation(q) for q in V]); s=score(W[:,K]);h+=s.mean(0).max()>=joint[j];f+=s[0].max()>=sc[0,target]
print('null joint',h,N,'focus',f,N)
for name,lst in [('other Branches',hold),('other unsolved',other),('solved plaintext',plain)]:
 if lst:
  W=np.array(lst);print(name,'n',len(W),'raw mean',score(W).mean(),'fixed joint rule mean',score(W[:,K[j]]).mean(),'improved',sum(score(W[:,K[j]])>score(W)))
# Also check exact arithmetic; square root and halving are modular operations.
print('roots mod29 of 196', [x for x in range(29) if x*x%29==196%29]);print('roots mod29 of 49',[x for x in range(29) if x*x%29==49%29])
print('prime indices',[(x,int(sp.primepi(x))) for x in [1033,1229]])
# Separate fragment lengths 21 and 23. Strip one rune at each end of the longer
# fragment, or its two center-adjacent runes, and interleave the remaining 21 pairs.
p,t,r=list(page_arrays(9))[5]; A=r[17:38]; B=r[45:68]; G=r[38:45]; assert (len(A),len(B),len(G))==(21,23,7);assert (gp[A].sum(),gp[B].sum())==(1033,1229)
print('gap sum',int(gp[G].sum()), 'gap F',int((G==0).sum()),'whole span length',len(A)+len(B)+len(G))
K2=[];P2=[]
for ra in [False,True]:
 for rb in [False,True]:
  aa=np.arange(21)[::(-1 if ra else 1)];bb=np.arange(21,44)[::(-1 if rb else 1)];
  for trim in ['ends','middle']:
   ii=[0,22] if trim=='ends' else [10,12]; extras=bb[ii]; b=np.delete(bb,ii)
   for flip in [False,True]:
    w=np.stack([b,aa] if flip else [aa,b],1).ravel()
    for place in ['ends','middle']:
     q=np.r_[extras[0],w,extras[1]] if place=='ends' else np.insert(w,21,extras)
     K2.append(q);P2.append((ra,rb,trim,flip,place))
K2=np.array(K2);assert all(len(set(q))==44 for q in K2)
W=np.r_[A,B];sc=score(W[K2]);j=sc.argmax(); hit=0
for _ in range(N):
 q=np.r_[rng.permutation(A),rng.permutation(B)];hit+=score(q[K2]).max()>=sc[j]
print('paired weave',len(K2),'raw',score(W),'best',sc[j],P2[j],'null',hit,N)
