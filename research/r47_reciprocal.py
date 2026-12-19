import numpy as np, math, hashlib
from collections import Counter
from numpy.lib.stride_tricks import sliding_window_view
from pathlib import Path
import sys, hashlib
source=Path(sys.argv[1]).read_bytes()
assert hashlib.sha1(f"blob {len(source)}\0".encode()+source).hexdigest()=="4ba23d8d01a8fefbc2c66fb8330404789214d8c2"
runes='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
gp=np.array([2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109]);
s=source.decode(); pages=[np.array([runes.index(c) for c in p if c in runes],dtype=np.int64) for p in s.split('%')[15:]]; assert len(pages)==58 and sum(map(len,pages))==13136
print('pages',len(pages),'unsolved runes',sum(map(len,pages[:56])))
# Original source SHA-1 verified above.
def binom(n,k):
    return math.prod(n-j for j in range(k))//math.factorial(k)
def moments(w, exps): return tuple(int(sum(x*binom(n,k) for x,n in zip(w,exps))) for k in range(4))
X=[]; loc=[]
for p,arr in enumerate(pages[:56]):
    if len(arr)>=7:
        X.append(sliding_window_view(arr,7));loc.extend((p,j+1) for j in range(len(arr)-6))
X=np.concatenate(X); loc=np.array(loc); print('windows',len(X));
exps=[np.arange(7),-np.arange(7),np.arange(7)-3,3-np.arange(7)]
mask=[]
for e in exps:
    w=np.array([[binom(int(x),i) for i in (2,3)] for x in e]); k=(X@w%91==0).all(axis=1); mask.append(k); print('e',e.tolist(),'matches',loc[k].tolist())
print('intersection of reciprocal modes',int((mask[0]&mask[1]).sum()),int((mask[2]&mask[3]).sum()))
A=X[:,[0,3,6]].sum(axis=1); B=X[:,[1,4]].sum(axis=1); C=X[:,[2,5]].sum(axis=1)
pos=(A+9*B+81*C)%91; neg=(A+81*B+9*C)%91; both=(pos==0)&(neg==0); assert np.array_equal(both,(A==B)&(B==C))
print('selected Taylor hits')
for p,j in [(0,0),(38,99),(39,156),(1,115)]:
    if (p,j)==(0,0): continue
    k=np.where((loc[:,0]==p)&(loc[:,1]==j))[0][0]; print('loc',loc[k].tolist(),'runes',X[k].tolist(),'moments+',moments(X[k],exps[0]),'moments-',moments(X[k],exps[1]),'centered+',moments(X[k],exps[2]),'ABC',A[k],B[k],C[k],'P(9),P(81)',pos[k],neg[k])
for label,m in [('early',loc[:,0]<28),('late',loc[:,0]>=28),('all',np.ones(len(X),bool))]:
    print(label,'n',m.sum(),'pos0',((pos==0)&m).sum(),'neg0',((neg==0)&m).sum(),'both',(both&m).sum(),'same',((pos==neg)&m).sum(),'Taylor+ overlap',(both&m&mask[0]).sum())
print('both addresses',loc[both].tolist()); print('both ABC',np.stack([A[both],B[both],C[both]],axis=1).tolist())
# control on labels, with F fixed, preserve all repeats and words, compare absolute counts and independent halves descriptively.
rng=np.random.default_rng(3301); counts=np.zeros((4000,3),int); early=loc[:,0]<28
for k in range(len(counts)):
    perm=np.r_[0,rng.permutation(np.arange(1,29))]; Y=perm[X]; aa=Y[:,0]+Y[:,3]+Y[:,6];bb=Y[:,1]+Y[:,4];cc=Y[:,2]+Y[:,5];hit=(aa==bb)&(bb==cc);counts[k]=[hit.sum(),(hit&early).sum(),(hit&~early).sum()]
obs=np.array([both.sum(),(both&early).sum(),(both&~early).sum()]);print('null n4000 mean',counts.mean(axis=0),'obs',obs,'tails >=',((counts>=obs).sum(axis=0)+1)/4001,'<=',((counts<=obs).sum(axis=0)+1)/4001)
# all candidates given fixed constraints, choose last3 and T2/T3 target; invert upper triangle from T3,T2,T1,T0
last=np.indices((29,29,29)).reshape(3,-1).T; inds=np.arange(4,7);
r=last@np.array([[binom(int(i),k) for k in range(4)] for i in inds]); cand=[]
for t2 in range(0,981,91):
    for t3 in range(0,981,91):
        a3=t3-r[:,3];a2=t2-r[:,2]-3*a3;a1=345-r[:,1]-2*a2-3*a3;a0=111-r[:,0]-a1-a2-a3;y=np.column_stack([a0,a1,a2,a3,last]); y=y[((y>=0)&(y<29)).all(axis=1)];y=y[gp[y].sum(axis=1)==419];cand.extend((tuple(row),t2,t3) for row in y)
assert len(cand)==7; print('candidates:')
for w,t2,t3 in sorted(cand):
    a=np.array(w); tplus=(a*(a+1)//2).sum();tminus=(a*(a-1)//2).sum();print(tuple(map(int,w)),'T2/3',t2,t3,'value triangular sums',tplus,tminus,'mod29',int(tplus%29),int(tminus%29),'square sum',int((a*a).sum()))
print('triangular lane fibers',sorted(Counter((n*(n+1)//2)%29 for n in range(29)).items()))
for x in range(29):assert ((x*(x+1)//2)-(x*(x-1)//2))%29==x
