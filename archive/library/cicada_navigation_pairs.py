from pathlib import Path
import numpy as np
from numpy.lib.stride_tricks import sliding_window_view
# Load shared definitions without re-running the first sweep.
D=Path(__file__).parent
src=(D/'cicada_navigation_audit.py').read_text();exec(src.split('for name,M in')[0])

def evaluate_pairs(M,N):
 # paired at each coordinate; test all eight relative orientations, not arbitrary cell mixing
 best=(-1,None); train_best=(-1,-1,None); tested=0; supports=[]
 for flip in [False,True]:
  for rot in range(4):
   W=np.rot90(N,rot);W=W[:,::-1] if flip else W
   v=M.ravel();w=W.ravel(); pairs=len(set(zip(v,w)))
   for label,k in [('sum',v+w),('difference',v-w),('xor',v^w),('product',v*w)]:
    support=len(set(k%29));supports.append((support,pairs,flip,rot,label))
    for sign in [1,-1]:
     z=(sign*k)%29
     for route,idx in paths(len(M)):
      q=z[idx]; ext=np.resize(q,len(q)+83); wins=sliding_window_view(ext,84); hits=wins==target
      totals=hits.sum(1);first=hits[:,:42].sum(1);last=hits[:,42:].sum(1);j=int(totals.argmax());i=int(first.argmax());tested+=len(q)
      if totals[j]>best[0]:best=(int(totals[j]),(flip,rot,label,sign,route,j))
      if first[i]>train_best[0]:train_best=(int(first[i]),int(last[i]),(flip,rot,label,sign,route,i))
 return tested,best,train_best,max(supports),sum(x[0]==29 for x in supports),len(supports)
for n in [5,9,17,33]:
 M,N=(A,B) if n==5 else [np.loadtxt(D/f'cicada_{k}_{n}x{n}.csv',delimiter=',',dtype=int) for k in (1033,3301)]
 print(n,'aligned pairs',len(set(zip(M.ravel(),N.ravel()))),'results',evaluate_pairs(M,N),flush=True)
# A path visiting all cells can carry the known prime clock independently of cell value.
# A local flat address is different: test its prime-index stream on a 9x9 (wrap), 13x13,17x17.
for n in [9,13,17]:
 out=[]
 for route,idx in paths(n):
  q=(p[idx]-1)%29
  ext=np.resize(q,len(q)+83); scores=(sliding_window_view(ext,84)==target).sum(1)
  out.append((int(scores.max()),route,int(scores.argmax())))
 print('static address',n,'max',max(x[0] for x in out),'exact paths',[x for x in out if x[0]==84])
