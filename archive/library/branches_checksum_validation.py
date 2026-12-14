from pathlib import Path
exec(Path(__file__).with_name('lp1_branches_followup.py').read_text().split('T={')[0])
T=np.array([1031,1033,1229,1259,3301,3299,809,421,2113]); rng=np.random.default_rng(20261208)
N=10000
# Search both line and punctuation boundaries. Deduplicate identical spans.
# Two nulls: shuffled all runes, or shuffle only non-F runes, within each page.
def spans(t):
 out=set()
 for pat in [r'\n+',r'\.+',r'[.\n]+']:
  st=0
  for f in re.split(pat,t):
   n=len(seq(f));
   if n:out.add((st,st+n))
   st+=n
 return np.array(sorted(out))
blocks=[]
for i in range(7,16):
 for p,t,r in page_arrays(i):
  if len(r):blocks.append((p['filename'],r,spans(t)))
for fixed in [False,True]:
 anypair=np.zeros(N,bool); exact=np.zeros(N,bool); on13=np.zeros(N,bool); maxhits=np.zeros(N,int); observed=[]
 for name,r,ab in blocks:
  v=gp[r]; start,end=ab.T; lengths=end-start
  pre=np.r_[0,v.cumsum()]; ss=pre[end]-pre[start]; good=np.isin(ss,T)
  if fixed==False and good.any():observed.append((name,[(int(a+1),int(b),int(s)) for a,b,s in zip(start[good],end[good],ss[good])]))
  ids=np.flatnonzero(r!=0) if fixed else np.arange(len(r))
  # random ranks generate independent uniform permutations
  x=np.broadcast_to(v,(N,len(v))).copy(); x[:,ids]=v[ids][np.argsort(rng.random((N,len(ids))),axis=1)]
  pre=np.pad(x.cumsum(axis=1),((0,0),(1,0))); ss=pre[:,end]-pre[:,start]
  # two distinct targets on disjoint fragments; compare all eligible pairs
  aa,bb=np.where(end[:,None]<=start[None,:]); h=np.isin(ss,T); match=(h[:,aa]&h[:,bb]&(ss[:,aa]!=ss[:,bb])).any(axis=1)
  anypair|=match
  q=((ss==1033)&(lengths==21)).any(axis=1)&((ss==1229)&(lengths==23)).any(axis=1)
  exact|=q
  if name=='13.jpg':on13=q
 print('NULL', 'fixedF' if fixed else 'all', 'any distinct disjoint pair',anypair.sum(),'exact lengths and targets any page',exact.sum(),'exact on page13',on13.sum(), 'of',N,flush=True)
 if not fixed:print('OBSERVED',observed,flush=True)
# Affine permutation of the 23 positions, preserving the sum by construction.
p,t,r=list(page_arrays(9))[5]; lines=[seq(f) for f in t.splitlines() if len(seq(f))==23]; print('23-rune line sums',[int(gp[v].sum()) for v in lines]); assert len(lines)==3
c=np.ones((29,29))
for i in solved:
 v=decode(i);np.add.at(c,(v[:-1],v[1:]),1)
log=np.log(c/c.sum(1,keepdims=True))
def score(v):return log[v[...,:-1],v[...,1:]].mean(-1)
params=[(a,b) for a in range(1,23) for b in range(23)]; K=np.array([(a*np.arange(23)+b)%23 for a,b in params]); V=np.array(lines); sc=score(V[:,K]); best=sc[0].argmax(); joint=sc.mean(0); j=joint.argmax()
print('TRANSPOSE raw',score(V),'focus best',params[best],sc[:,best],'joint best',params[j],sc[:,j],flush=True)
# Same search on shuffled lines preserving their composition. Predeclare the two objectives.
R=5000; fh=jh=0
for _ in range(R):
 x=np.array([rng.permutation(v) for v in V]); s=score(x[:,K]);fh+=s[0].max()>=sc[0,best];jh+=s.mean(0).max()>=joint[j]
print('TRANSPOSE null',fh,jh,'of',R,flush=True)
