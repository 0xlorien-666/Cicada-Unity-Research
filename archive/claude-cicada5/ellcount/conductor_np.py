"""Vectorised version of conductor.py: larger coefficient box. Sanity controls: conductor 11 and 37 must be found."""
import numpy as np, itertools, sys
R=int(sys.argv[1]); qs=[11,37,1033,3301]
a4,a6=np.meshgrid(np.arange(-R,R+1,dtype=np.int64),np.arange(-R,R+1,dtype=np.int64)); a4=a4.ravel(); a6=a6.ravel()
found={q:[] for q in qs}
for a1,a3,a2 in itertools.product((0,1),(0,1),(-1,0,1)):
    b2=a1*a1+4*a2; b4=2*a4+a1*a3; b6=a3*a3+4*a6; b8=a1*a1*a6+4*a2*a6-a1*a3*a4+a2*a3*a3-a4*a4
    D=-b2*b2*b8-8*b4**3-27*b6*b6+9*b2*b4*b6; c4=b2*b2-24*b4
    for q in qs:
        pw=[q**k for k in range(1,12) if q**k<2**62]
        idx=np.where(np.isin(np.abs(D),pw)&(c4%q!=0))[0]
        for i in idx: found[q].append(((a1,a2,a3,int(a4[i]),int(a6[i])),int(D[i]),0))
for q,v in found.items():
    print(f"conductor {q}: {len(v)} equations (|a4|,|a6|<={R})", [ (list(e[0]),e[1]) for e in v[:4]])
