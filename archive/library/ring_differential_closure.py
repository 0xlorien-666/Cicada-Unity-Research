from pathlib import Path
import numpy as np
exec((Path(__file__).parent/'hollow_instruction_audit.py').read_text().split('# Train on solved')[0])
H=seq(text(15)); G=np.arange(308).reshape(14,22); ix=G[:,::-1].ravel(); pages={p['number']:seq(p['text']) for s in range(7,18) for p in D[s]['pages']}; A=np.r_[pages[6][82:],pages[7][:194]]; assert len(A)==len(H)==308
rings=[np.r_[G[k,k:22-k],G[k+1:14-k,21-k],G[13-k,k:21-k][::-1],G[k+1:13-k,k][::-1]] for k in range(7)]
# True written-order predecessors for both registers. Hollow heading starts section; unknown predecessor excluded (position 0); Spirals previous rune known.
# Compare internal positions only, with no assumed IV. On source reflected path also exclude source index 0.
valid=(G.ravel()!=0)&(ix!=0)
def d(x):return np.diff(x,axis=-1,prepend=x[..., :1])%29
# Geometric closure is exactly zero for ANY sequence; sum original written differences over ring not automatically zero.
print('ring size, geometric sum H, written H, written A reflected, difference H-A, sum H+A, GP H mod29')
for k,r in enumerate(rings):
 q=r[valid[r]];print(k+1,len(r),int(np.diff(H[np.r_[r,r[0]]]).sum()%29),int(d(H)[q].sum()%29),int(d(A)[ix[q]].sum()%29),int((d(H)[q]-d(A)[ix[q]]).sum()%29),int((d(H)[q]+d(A)[ix[q]]).sum()%29),int(gp[H[r]].sum()%29))
# Closure of difference using independent written-order increments; restrict to 6 full rings (outer has unknown IV).
# Compare net rotations H and A with both signs, and H zero; family statistic max count.
rr=rings[1:]
def stat(z):
 dh=d(z); da=d(A)[ix]; hs=np.stack([dh[...,r].sum(-1)%29 for r in rr],-1); aa=np.array([da[r].sum()%29 for r in rr]);return np.stack([(hs==0).sum(-1),(hs==aa).sum(-1),((hs+aa)%29==0).sum(-1)],-1)
obs=stat(H); print('six complete rings: closure H, equality H A, negative H A',obs)
# non-anchor gradient matches: independent of known equality anchors; use pair endpoints both unmatched.
B=A[ix]; m=B==H
u=np.concatenate(rings);v=np.concatenate([np.roll(r,-1) for r in rings]);
def edge_stat(z):
 match=z==B; same=(z[...,v]-z[...,u]-B[v]+B[u])%29==0
 # report anchor edges and exclusively nonmatching edges separately
 un=(~match[...,u])&(~match[...,v]);return np.stack([same.sum(-1),(same&un).sum(-1),un.sum(-1)],-1)
e=edge_stat(H);print('geometric ring edges total matches, matches with neither endpoint anchor, eligible',e)
rng=np.random.default_rng(3301);N=20000; n=[]; es=[]
for k in range(N//200):
 z=np.concatenate([H[(np.arange(l)[None,:]+rng.integers(l,size=(200,1)))%l+o] for l,o in [(232,0),(76,232)]],axis=1)
 n.append(stat(z));es.append(edge_stat(z))
n=np.concatenate(n);es=np.concatenate(es);print('closure controls mean',n.mean(0),'p',(1+(n>=obs).sum(0))/(N+1),'family p',(1+(n.max(1)>=obs.max()).sum())/(N+1));print('edge controls mean',es.mean(0),'p total',(1+(es[:,0]>=e[0]).sum())/(N+1),'p nonanchor rate',(1+(es[:,1]/es[:,2]>=e[1]/e[2]).sum())/(N+1))
# Four-page anagram: do the exact identity/reversal extend symmetrically beyond the selected word? Compare 12 flank positions each side.
# Pages and positions fixed by earlier discovery. Use written order, reversal for p26; rotation p46 not assumed to apply to flanks.
pairs=[(17,88,37,60,False),(17,88,26,251,True),(37,60,26,251,True)]
for p,i,q,j,rev in pairs:
 x=pages[p];y=pages[q]; i-=1;j-=1
 off=np.r_[np.arange(-12,0),np.arange(3,15)]; yi=j+(2-off if rev else off); xi=i+off; mask=(xi>=0)&(xi<len(x))&(yi>=0)&(yi<len(y));xi=xi[mask];yi=yi[mask]
 # Compare raw values and directed edge increments only when both endpoints outside word.
 a=x[xi];b=y[yi];valid2=np.diff(xi)==1; ds=np.diff(a)%29;dt=np.diff(b)%29
 print('flanks',p,q,'reversed',rev,'raw',sum(a==b),len(a),'gradient',sum((ds==dt)&valid2),sum(valid2))
# Sensitivity to page boundary conventions and rectangular dimensions.
print('H-only outer net excluding only unknown first predecessor',int(d(H)[rings[0][rings[0]!=0]].sum()%29))
print('p55 start difference',int(d(H)[232]),'ring',next(k+1 for k,r in enumerate(rings) if 232 in r))
for shape in [(7,44),(14,22),(22,14),(44,7)]:
 g=np.arange(308).reshape(shape);a,b=shape; r2=[np.r_[g[k,k:b-k],g[k+1:a-k,b-1-k],g[a-1-k,k:b-1-k][::-1],g[k+1:a-1-k,k][::-1]] for k in range(min(a,b)//2)]
 print('shape',shape,'complete ring written nets H',[int(d(H)[r].sum()%29) for r in r2[1:]],'A original',[int(d(A)[r].sum()%29) for r in r2[1:]])
# Exhaust all independent cyclic shifts of the two physical pages (232*76) for fixed H closure.
ex=[]
for i in range(232):
 z=np.concatenate([np.broadcast_to(np.roll(H[:232],i),(76,232)),H[232+(np.arange(76)[None,:]+np.arange(76)[:,None])%76]],axis=1);ex.append(stat(z))
ex=np.concatenate(ex);print('exhaustive shifts',len(ex),'closure count >=2',sum(ex[:,0]>=2),'proportion',np.mean(ex[:,0]>=2),'family >=2',np.mean(ex.max(1)>=2))
# Exploratory 80-register from two closed rings: test fixed U15 lag 28 and offset 24, both ring orders and clockwise/counterclockwise directions (fixed top-left starts).
from itertools import product
paths=[]
for order in [(1,6),(6,1)]:
 for dirs in product([1,-1],repeat=2):
  paths.append(np.concatenate([rings[k][(np.arange(len(rings[k]))*di)%len(rings[k])] for k,di in zip(order,dirs)]))
paths=np.array(paths)
def delay_stat(z):
 a=d(z)[...,paths];return ((a[...,28:]-a[...,:-28])%29==24).sum(-1)
v=delay_stat(H); print('80 register lag28 shift24 scores (8 paths)',v,'best',max(v),'out of',52)
# Conditional controls: preserve each ring net exactly by permuting already-computed written differences within each selected ring.
q=np.broadcast_to(d(H),(N,308)).copy()
for r in [rings[1],rings[6]]:
 q[:,r]=q[:,r][np.arange(N)[:,None],np.argsort(rng.random((N,len(r))),axis=1)]
a=q[:,paths];vnull=((a[...,28:]-a[...,:-28])%29==24).sum(-1).max(-1);print('80 register conditional controls max mean',vnull.mean(),'p',(1+(vnull>=max(v)).sum())/(N+1))
