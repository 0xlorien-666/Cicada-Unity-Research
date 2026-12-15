"""Which simple combinations of the blocks give orders 28/14 (2x2, 3x3) or a Singer cycle (3x3, projective order 871)?
And how often does the SAME menu of combinations hit those targets for random 180°-symmetric magic squares?"""
import numpy as np, sympy
from blocks import blocks, proj_order, random_sym_magic, p
txt=open('magicsquares.txt').read().strip().split('\n\n')
A,B,C=[np.array([[int(x) for x in l.split()] for l in b.strip().splitlines()]) for b in txt]
def inv(M): return np.array(sympy.Matrix(M.tolist()).inv_mod(p).tolist(),dtype=np.int64)
def det(M): return int(sympy.Matrix(M.tolist()).det())%p
def lin_order(M,maxo=30000):
    X=M.copy(); I=np.eye(len(M),dtype=np.int64)
    for k in range(1,maxo):
        if np.array_equal(X%p,I): return k
        X=(X@M)%p
def menu(X,Y):
    out={'X':X,'Y':Y,'X+Y':(X+Y)%p,'X-Y':(X-Y)%p,'XY':(X@Y)%p,'YX':(Y@X)%p}
    if det(Y): out['X Y^-1']=(X@inv(Y))%p; out['Y^-1 X']=(inv(Y)@X)%p
    if det(X): out['X^-1 Y']=(inv(X)@Y)%p
    return out
def report(lbl,X,Y):
    res={}
    for k,M in menu(X,Y).items():
        if det(M): res[k]=(lin_order(M),proj_order(M))
    print(lbl,{k:v for k,v in res.items()}); return res
EA,OA=blocks(A); EB,OB=blocks(B); EC,OC=blocks(C)
r1=report('A-odd(X),C-odd(Y) 2x2  (linear order, projective order):',OA,OC)
r2=report('A-even(X),C-even(Y) 3x3:',EA,EC)
# 7x7: only one 3x3 block (odd) and one 4x4 (even). Pair the 3x3 odd block with the 3x3 'even minus centre' block
EB3=EB[:3,:3]; r3=report('B-odd 3x3 (X) with B-even leading 3x3 (Y):',OB,EB3)
# controls: same menus on random squares
rng=np.random.default_rng(7); N=150; h28=0; h871=0
for t in range(N):
    a=random_sym_magic(5,rng); c=random_sym_magic(5,rng); b=random_sym_magic(7,rng)
    _,oa=blocks(a); _,oc=blocks(c); ea,_=blocks(a); ec,_=blocks(c); eb,ob=blocks(b)
    os=[proj_order(M) for k,M in {**menu(oa,oc),**menu(ea,ec)}.items() if det(M)]
    if 28 in os and 14 in os: h28+=1
    if any(proj_order(M)==871 for k,M in menu(ob,eb[:3,:3]).items() if det(M)): h871+=1
print(f'CONTROLS {N}: menu contains both projective orders 28 and 14: {h28}/{N} | menu contains a Singer 871 cycle: {h871}/{N}')
