import numpy as np, sympy as s, itertools as it
A=np.array([[272,138,341,131,151],[366,199,130,320,18],[226,245,91,245,226],[18,320,130,199,366],[151,131,341,138,272]])
B=np.array([[434,1311,312,278,966],[204,812,934,280,1071],[626,620,809,620,626],[1071,280,934,812,204],[966,278,312,1311,434]])
C=np.array([[7,375,236,190,27,17,181],[351,223,14,47,293,98,7],[456,232,121,114,72,23,15],[16,65,270,331,270,65,16],[15,23,72,114,121,232,456],[7,98,293,47,14,223,351],[181,17,27,190,236,375,7]])
G=np.array([[3258,3222,3152,3038],[3278,3299,3298,2838],[3288,3294,3296,2472],[4516,1206,708,1820]])
def make(a,b,c):return np.array([[2*a+2*b+3*c-78,100-a-2*b-2*c,203-a-c],[360-2*a-b-2*c,38+a+b+2*c,a],[110-b-c,b,c]])
def valid(M,K):return np.all(M.sum(0)==K) and np.all(M.sum(1)==K) and np.trace(M)==K and np.trace(np.fliplr(M))==K
for M,K in [(A,1033),(B,3301),(C,1033)]:assert valid(M,K) and np.array_equal(M,M[::-1,::-1])
assert np.array_equal(make(7,23,15),C[:3,4:])
# enumerate positive integer completions, no additional inventory constraint
count=0; examples=[]
for b in range(1,110):
 for c in range(1,110-b):
  for a in range(1, min(203-c,100-2*b-2*c, (359-b-2*c)//2+1)):
   X=make(a,b,c)
   if X.min()>0:
    count+=1
    if len(examples)<2: examples.append((a,b,c,X.tolist()))
print('positive integer completions',count,'examples',examples)
# direct known inventory
vals=C[:3,4:].ravel();counts=[0,0,0]
for t in it.permutations(vals.tolist()):
 if (sum(t[:3]),sum(t[3:6]),sum(t[6:]))!=(225,398,110):continue
 counts[0]+=1
 M=np.array(t).reshape(3,3)
 if not np.array_equal(M.sum(0),C[:3,4:].sum(0)):continue
 counts[1]+=1
 if np.trace(np.fliplr(M))!=351:continue
 counts[2]+=1
print('inventory stage counts',counts)
# parameter search on both folded 3x3 seeds: apply same operation to all cells, use same three positions.
def orientations(M):return [np.rot90(X,k) for X in [M,np.fliplr(M)] for k in range(4)]
# distinct orientations of complete 5x5; then retain upper-left 3x3
As=[X[:3,:3] for X in orientations(A)];Bs=[X[:3,:3] for X in orientations(B)]
As=list({tuple(x.ravel()):x for x in As}.values());Bs=list({tuple(x.ravel()):x for x in Bs}.values())
phi=np.vectorize(lambda n:int(s.totient(abs(int(n)))) if n else 0);pi=np.vectorize(lambda n:int(s.primepi(abs(int(n))))); target=np.array([7,23,15]);idx=([1,2,2],[2,1,2]);
ops={'raw':lambda X:X,'mod29':lambda X:X%29,'phi_mod29':lambda X:phi(X)%29,'pi_mod29':lambda X:pi(X)%29}
records=[]
for name,mat in [('A',As),('B',Bs)]:
 for i,X in enumerate(mat):
  for op,f in ops.items():records.append((name,i,None,op,f(X)[idx]))
for i,X in enumerate(As):
 for j,Y in enumerate(Bs):
  for name,Z in [('sum',X+Y),('B-A',Y-X),('A-B',X-Y),('xor',X^Y)]:
   for op,f in ops.items():records.append((name,i,j,op,f(Z)[idx]))
print('tests',len(records),'distinct triples',len({tuple(r[-1]) for r in records}),'matches by coordinate',[sum(np.sum(r[-1]==target)==k for r in records) for k in range(4)])
print('best',[(r[:-1],r[-1].tolist()) for r in records if np.sum(r[-1]==target)>=2])
# test known missing quadrant versus LP2 grid: use 4x4 as linear 9x9 missing tile with constraints
print('corner residuals',[(K,[(int(M[0,0]),K-int(M[0,0])),(int(M[0,-1]),K-int(M[0,-1]))]) for M,K in [(A,1033),(B,3301)]])
print('grid sums',G.sum(0),G.sum(1),np.trace(G),np.trace(np.fliplr(G)))
# LP2 grid Fibonacci sequence check
spiral=[(1,1),(1,2),(2,2),(2,1),(2,0),(1,0),(0,0),(0,1),(0,2),(0,3),(1,3),(2,3),(3,3),(3,2),(3,1),(3,0)]
F=[0,1,2]
while len(F)<16:F.append(F[-1]+F[-2])
print('fib indices',F,'exact grid',all(G[i,j]==abs(3301-int(s.prime(f+1))) for (i,j),f in zip(spiral,F)))
print('321 etc',int(s.primepi(761)), 321^312, 226%29, 131%29)
# Historical portrait clue independently records left edge in reverse; its final three
# entries in the displayed matrix are equivalent to the top-right edge by rotation.
portrait=np.array([181,7,15,16,456,351,7]); assert np.array_equal(portrait,C[:,0][::-1]); assert np.array_equal(portrait,C[:,-1]);
remaining=[b for b in range(1,111) if make(7,b,15).min()>0]
print('portrait fixes a,c; positive b options',remaining)
print('5x5 boundary residues', [(int(v),int(v)%29) for v in [341,130,226,245,91,312,934,626,620,809]])
print('distinct b candidates from boundaries',sorted({int(v)%29 for v in [341,130,226,245,91,312,934,626,620,809]}&set(remaining)))
# The last entry has a sign ambiguity if only its magnitude is used. Use the independently
# documented Fibonacci order, not abs(3301-G) as a prime inverse.
Q=np.zeros((4,4),int)
for (i,j),f in zip(spiral,F):Q[i,j]=int(s.prime(f+1))
print('signed prime recovery',Q.tolist())
print('grid sign exception',[(i,j,int(Q[i,j])) for i,j in spiral if Q[i,j]!=3301-G[i,j]])
for name,T in [('grid',G),('prime_corrected',Q),('index',pi(Q)),('totient',phi(Q)),('folded7',C[:4,:4])]:
 print('corrected tile',name,'rows',T.sum(1).tolist(),'columns',T.sum(0).tolist(),'rowmod29',(T.sum(1)%29).tolist(),'colmod29',(T.sum(0)%29).tolist())
# Recheck count using independent vectorized domain, row sums bound positive a,b,c.
AA,BB,CC=np.meshgrid(np.arange(1,399),np.arange(1,111),np.arange(1,111),indexing='ij'); mask=(2*AA+2*BB+3*CC-78>0)&(100-AA-2*BB-2*CC>0)&(203-AA-CC>0)&(360-2*AA-BB-2*CC>0)&(110-BB-CC>0)
print('independent count',int(mask.sum()));assert mask.sum()==count
