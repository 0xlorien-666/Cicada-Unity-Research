"""Vectorised quadgram scoring (numpy)."""
import numpy as np
from gp import quad_model
q,fl=quad_model()
T=np.full(29**4,fl,dtype=np.float32)
for (a,b,c,d),v in q.items(): T[((a*29+b)*29+c)*29+d]=v
def qs(P):
    """P: 2D int array (candidates x length). returns per-row mean quad score and best 48-window."""
    P=np.asarray(P)%29
    idx=((P[:,:-3]*29+P[:,1:-2])*29+P[:,2:-1])*29+P[:,3:]
    s=T[idx]
    full=s.mean(1)
    w=45
    if s.shape[1]>w:
        cs=np.cumsum(s,1); win=(cs[:,w:]-cs[:,:-w])/w; best=win.max(1)
    else: best=full
    return full,best
