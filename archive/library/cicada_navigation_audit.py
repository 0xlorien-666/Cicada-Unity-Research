from pathlib import Path
import numpy as np, sympy as s
from itertools import permutations
from numpy.lib.stride_tricks import sliding_window_view
D=Path(__file__).parent
A=np.array([[272,138,341,131,151],[366,199,130,320,18],[226,245,91,245,226],[18,320,130,199,366],[151,131,341,138,272]])
B=np.array([[434,1311,312,278,966],[204,812,934,280,1071],[626,620,809,620,626],[1071,280,934,812,204],[966,278,312,1311,434]])
C=np.array([[7,375,236,190,27,17,181],[351,223,14,47,293,98,7],[456,232,121,114,72,23,15],[16,65,270,331,270,65,16],[15,23,72,114,121,232,456],[7,98,293,47,14,223,351],[181,17,27,190,236,375,7]])
G=np.array([[3258,3222,3152,3038],[3278,3299,3298,2838],[3288,3294,3296,2472],[4516,1206,708,1820]])
p=np.array(list(s.primerange(2,60000))); target=(p[:84]-1)%29
# Only the 84 active shifts of the known 85-rune page 56; the interrupted F is omitted.
print('target residues',sorted(set(target)), 'distinct',len(set(target)))

def paths(n):
 g=np.arange(n*n).reshape(n,n); seen={}
 # read in row-major, serpentine, diagonals, outer-to-inner spiral
 diag=np.array(sorted(range(n*n),key=lambda k:(k//n+k%n,k//n)))
 spiral=[]; lo=0;hi=n-1
 while lo<=hi:
  if lo==hi:spiral.append(g[lo,lo]);break
  spiral+=list(g[lo,lo:hi])+list(g[lo:hi,hi])+list(g[hi,hi:lo:-1])+list(g[hi:lo:-1,lo]);lo+=1;hi-=1
 snake=g.copy();snake[1::2]=snake[1::2,::-1]
 for label,idx in [('raster',g.ravel()),('snake',snake.ravel()),('diagonal',diag),('spiral',np.array(spiral))]:
  for flip in [False,True]:
   for rot in range(4):
    h=np.rot90(g,rot);h=h[:,::-1] if flip else h
    a=h.ravel()[idx]
    for rev in [False,True]:
     q=a[::-1] if rev else a;seen.setdefault(tuple(q),(label,flip,rot,rev))
 return [(name,np.array(q)) for q,name in seen.items()]

def transforms(M):
 v=M.ravel(); U=np.unique(v); look={int(x):int(s.totient(int(x))) for x in U};ph=np.array([look[int(x)] for x in v]);pi=np.searchsorted(p,v,side='right')
 return {'value':v,'totient':ph,'prime count':pi,'quotient':v//29,'prime at value minus 1':p[v-1]-1,'rank':np.searchsorted(U,v),'xor q/r':(v//29)^(v%29)}

def evaluate(M):
 best=(-1,None);tested=0; bound=0; max_support=0; Ps=paths(len(M))
 for name,v in transforms(M).items():
  for sign in [1,-1]:
   w=(sign*v)%29; supp=set(w);max_support=max(max_support,len(supp));bound=max(bound,sum(x in supp for x in target))
   for route,idx in Ps:
    seq=w[idx]; ext=np.resize(seq,len(seq)+len(target)-1); windows=sliding_window_view(ext,len(target));scores=(windows==target).sum(1);j=int(scores.argmax());tested+=len(scores)
    if scores[j]>best[0]:best=(int(scores[j]),(name,sign,route,j))
 return tested,best,bound,max_support,len(Ps)
for name,M in [('Wisdom 5',A),('Audio 7',C),('Instruction 5',B),('LP2 grid',G)]+[(f.stem,np.loadtxt(f,delimiter=',',dtype=int)) for f in sorted(D.glob('cicada_*x*.csv'))]:
 if M.shape[0]!=M.shape[1]:continue
 print(name,'size',M.shape[0],'unique',len(np.unique(M)),'test',evaluate(M))
# Independent check of strict value-only limitation, and direct known stream positive control.
print('positive control',sum(((p[:84]-1)%29)==target))
# address-space alternative: 84 active shifts and 9x9 only 81 cells; 13x13 can fit.
# 84 active addresses at cyclic prime traversal if index itself is the clock, not square cell value.
print('first 84 prime-index totient positive control; not evidence for grid')
# Fold geometry: 5x5 and 7x7 source squares share a canonical anti-diagonal constraint.
# Audited 9x9,17x17,33x33 and audio CSVs: exact support and magic checks.
for f in sorted(D.glob('cicada_*x*.csv')):
 M=np.loadtxt(f,delimiter=',',dtype=int);K=int(M.sum(0)[0]);assert np.all(M.sum(0)==K) and np.all(M.sum(1)==K) and np.trace(M)==K and np.trace(M[:,::-1])==K and np.array_equal(M,M[::-1,::-1]);print('verified',f.name,K)
