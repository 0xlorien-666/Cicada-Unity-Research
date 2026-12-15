"""Independent check of the 'folding / finite geometry' post (13 Dec 2026) against the 2014 stage-7 magic squares
(scream314/cicada3301 assets/2014/stage07/magicsquares.txt)."""
import numpy as np, sympy, itertools
txt=open('magicsquares.txt').read().strip().split('\n\n')
Q=[np.array([[int(x) for x in l.split()] for l in b.strip().splitlines()]) for b in txt]
names=['A (5x5, centre 809)','B (7x7, centre 331)','C (5x5, centre 91)']
for nm,M in zip(names,Q):
    n=len(M); rs=M.sum(1); cs=M.sum(0); d1=np.trace(M); d2=np.trace(M[:,::-1])
    print(f'{nm}: rows {sorted(set(rs))} cols {sorted(set(cs))} diags {d1},{d2} | 180-sym {np.array_equal(M,M[::-1,::-1])} '
          f'| L-R mirror {np.array_equal(M,M[:,::-1])} | U-D mirror {np.array_equal(M,M[::-1])} | transpose-sym {np.array_equal(M,M.T)} | anti-transpose {np.array_equal(M,M[::-1,::-1].T)}')
    print('   entries prime:',sum(sympy.isprime(int(x)) for x in M.ravel()),'/',M.size,'| centre',M[n//2,n//2],'| sum mod 29',[int(s)%29 for s in set(rs)])
# --- fold reconstruction: unknowns = 180-orbits not touched by the quadrant; equations = all line sums = S
def fold_rank(n):
    h=n//2+1; cells=[(i,j) for i in range(n) for j in range(n)]
    orb={}; reps=[]
    for c in cells:
        k=min(c,(n-1-c[0],n-1-c[1]))
        if k not in orb: orb[k]=len(orb)
    known={orb[min((i,j),(n-1-i,n-1-j))] for i in range(h) for j in range(h)}
    unk=[o for o in range(len(orb)) if o not in known]; col={o:k for k,o in enumerate(unk)}
    lines=[[(i,j) for j in range(n)] for i in range(n)]+[[(i,j) for i in range(n)] for j in range(n)]+[[(i,i) for i in range(n)],[(i,n-1-i) for i in range(n)]]
    A=[]
    for L in lines:
        r=np.zeros(len(unk))
        for c in L:
            o=orb[min(c,(n-1-c[0],n-1-c[1]))]
            if o in col: r[col[o]]+=1
        A.append(r)
    A=np.array(A); rk=np.linalg.matrix_rank(A)
    return len(orb),len(known),len(unk),rk
for n in (5,7):
    o,k,u,r=fold_rank(n); print(f'{n}x{n}: {o} independent cells under 180° symmetry; quadrant fixes {k}; {u} unknown; magic lines give rank {r} -> {u-r} free parameter(s) left')
# boundary/interior count of the folded quadrants (outer edge of the ORIGINAL square)
cnt=lambda n:(sum(1 for i in range(n//2+1) for j in range(n//2+1) if i==0 or j==0),sum(1 for i in range(n//2+1) for j in range(n//2+1) if i>0 and j>0))
b=[cnt(5),cnt(7),cnt(5)]; print('quadrant boundary/interior:',b,'total',sum(x for x,_ in b),'/',sum(y for _,y in b))
