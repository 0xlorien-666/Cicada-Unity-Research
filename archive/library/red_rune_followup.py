from pathlib import Path
exec(Path(__file__).with_name('red_rune_grid_audit.py').read_text().split('# Test all dihedral')[0])
from itertools import combinations
# exact conditional random heading selection, fixed number by book and solved status
pools=[]
for b,sol,n in [(1,True,10),(2,False,13),(2,True,2)]:
 h=[]
 for (bb,p),(i,t,r,u,v) in P.items():
  if bb!=b or (i in solved)!=sol:continue
  for m in re.finditer(r'<[^>]*>',t):
   v=seq(m.group());
   if len(v):h.append(v[0])
 z=np.array(list(combinations(h,n))); z=np.stack([gp[z].sum(1),(z+1).sum(1)],1);pools.append(collections.Counter(map(tuple,z)));print('pool',b,sol,len(h),n,len(z))
fixed=next(iter(pools[2])); counts=collections.Counter()
for (s,t),v in pools[0].items():
 for (u,w),z in pools[1].items():counts[s+u+fixed[0],t+w+fixed[1]]+=v*z
N=sum(counts.values());print('total choices',N,'sum1440',sum(v for (s,t),v in counts.items() if s==1440),'index409',sum(v for (s,t),v in counts.items() if t==409),'both',counts[1440,409])
# Isolate p6–7 span, fixed 2013 target (from supplied report).
r=P[2,6][2]; q=P[2,7][2]; pos=71; print('p6 tail',len(r[pos:]),gp[r[pos:]].sum(),'p7',len(q),gp[q].sum(),'total',gp[r[pos:]].sum()+gp[q].sum()); print('file size delta',4010732-3992970)
N=49999; k=0; ids=np.flatnonzero(r!=0); sums=[]
for _ in range(N):
 x=r.copy();x[ids]=rng.permutation(r[ids]);s=int(gp[x[pos:]].sum()+gp[q].sum());sums.append(s);k+=s==17762
print('F-fixed page6 shuffle',k,N,'mean',np.mean(sums),'sd',np.std(sums))
# all windows length333 inside LP2 unsolved contiguous stream
x=gp[np.concatenate([raw(i) for i in range(7,16)])]; S=np.r_[0,np.cumsum(x)]; w=S[333:]-S[:-333];print('length333 windows',len(w),'hits',np.sum(w==17762),'starts1',(np.flatnonzero(w==17762)+1).tolist())
# exact natural header-delimited blocks across all LP2 headings (not just oversize)
flat=np.concatenate([raw(i) for i in range(7,16)]); off=0; h=[]
for (b,p),(i,t,r,u,v) in P.items():
 if b!=2 or p>=56:continue
 for m in re.finditer(r'<[^>]*>',t):
  if len(seq(m.group())):h.append((p,off+len(seq(t[:m.start()])),m.group()))
 off+=len(r)
print('all heading spans',[(p,en-st,int(gp[flat[st:en]].sum())) for (p,st,_),en in zip(h,[x[1] for x in h[1:]]+[len(flat)])])
