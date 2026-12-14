from pathlib import Path
exec(Path(__file__).with_name('lp1_branches_followup.py').read_text().split('T={')[0])
P={p['number']:(t,r) for i in range(7,18) for p,t,r in page_arrays(i)}
X=np.r_[P[6][1],P[7][1]];Y=np.r_[P[21][1],P[22][1]]
for name,r in [('X',X),('Y',Y)]:
 print(name,'len',len(r),'sum',gp[r].sum(),'index',r.sum()+len(r),'F',np.flatnonzero(r==0)+1)
 for a0,b0 in [(0,71),(390,404),(0,196),(196,404),(0,273),(273,404),(0,131),(131,404),(0,208),(208,404),(0,202),(202,404),(71,390),(71,404),(0,85),(319,404),(333,404),(196,273),(131,208),(0,77),(327,404)]:
  s=int(gp[r[a0:b0]].sum());print('span',a0+1,b0,b0-a0,s,int(sp.totient(s)))
 # all same-phi complements using fixed 14 suffix and natural word/line boundaries
 t=''.join(P[k][0] for k in ([6,7] if name=='X' else [21,22]));bounds={len(seq(t[:m.end()])) for m in re.finditer(r'[-.\n<>]+',t)}
 # include page boundary explicitly
 bounds.add(196 if name=='X' else 273)
 pre=np.r_[0,np.cumsum(gp[r])]; S=int(pre[-1]-pre[-15]); print('same totient prefix+suffix14',[(j,int(pre[j]),int(sp.totient(int(pre[j])))) for j in sorted(bounds) if 0<j<390 and sp.totient(int(pre[j]))==sp.totient(int(pre[j])+S)])
 for h in [2,4,101,202]:
  g=gp[r].reshape(h,-1);print('grid',g.shape,'row sums',g.sum(1).tolist() if h<10 else '','column sums',g.sum(0).tolist() if g.shape[1]<10 else '', 'target hits',[(k+1,int(s)) for k,s in enumerate(g.sum(0)) if s in [91,809,101,404,1033,3301,279,421,308,1229]],'row targets',[(k+1,int(s)) for k,s in enumerate(g.sum(1)) if s in [91,809,101,404,1033,3301,279,421,308,1229]])
print('pair full checksum difference',int(gp[X].sum()-gp[Y].sum()),sp.factorint(int(gp[X].sum()-gp[Y].sum())))
print('page sums',[(k,len(P[k][1]),int(gp[P[k][1]].sum())) for k in [6,7,21,22]])
# fixed comparisons, cyclic correlation and alphabet affine transforms, score against null including model search
shifts=np.array([np.roll(Y,j) for j in range(404)]+[np.roll(Y[::-1],j) for j in range(404)])
print('direct',sum(X==Y),'reverse',sum(X==Y[::-1]),'max cyclic',np.max((shifts==X).sum(1)))
# evaluate all shifts and affine transforms via histogram of (X-aY) modulo29, vectorized
weights=np.arange(808)[:,None]*29
# search direct and reflected all offsets, simple shifts only and affine with subset fixed offsets (0,77,202,-77)
def metric(x,y):
 ys=np.array([np.roll(v,j) for v in [y,y[::-1]] for j in range(404)])
 exact=(ys==x).sum(1)
 shiftcounts=np.bincount((weights+(x-ys)%29).ravel(),minlength=808*29).reshape(808,29)
 return int(exact.max()),int(shiftcounts.max()),int(np.argmax(exact)),tuple(map(int,np.unravel_index(shiftcounts.argmax(),shiftcounts.shape)))
obs=metric(X,Y);print('correlation',obs)
# 499 shuffles, preserve page counts and F positions
rng=np.random.default_rng(809);C=[]; fx=np.flatnonzero(X!=0); fy=np.flatnonzero(Y!=0)
for i in range(499):
 u=X.copy();v=Y.copy()
 for w,split in [(u,196),(v,273)]:
  for lo,hi in [(0,split),(split,404)]:
   ix=np.flatnonzero(w[lo:hi]!=0)+lo;w[ix]=rng.permutation(w[ix])
 C.append(metric(u,v)[:2])
print('null match/shift',np.sum(np.array(C)>=np.array(obs[:2]),axis=0),'/499')
# Compare full paired grids in 4*101: rotations/reflections of axes, each of two orientations, affine shifts
for h in [4,101]:
 u=X.reshape(h,-1);v=Y.reshape(h,-1)
 print('grid direct/rev comparisons',h,[(label,int(np.sum(u==w)),int(np.sum((u+w)%29==28))) for label,w in [('normal',v),('horizontal',v[:,::-1]),('vertical',v[::-1]),('both',v[::-1,::-1])]])
# test central mask 3301 odd cells applied to 25 reds (8 orientations)
B=np.array([[434,1311,312,278,966],[204,812,934,280,1071],[626,620,809,620,626],[1071,280,934,812,204],[966,278,312,1311,434]])
R=np.array([11,3,61,19,19,5,53,97,97,97,53,73,43,97,47,73,3,71,89,79,107,2,97,101,43]).reshape(5,5)
for j in range(8):
 mask=np.rot90(B if j<4 else B[:,::-1],j%4)%2==1; w=R[mask]; print('red mask',j,w.tolist(),int(w.sum()),int(sum(np.searchsorted(gp,w)+1)), 'complement',int(R.sum()-w.sum()))
