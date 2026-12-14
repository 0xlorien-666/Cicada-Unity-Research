"""How unusual is it that 5 dots give an ELLIPSE whose axis is level to within 0.3 degrees?
Null: 5 random points in the same-size box (800 x 330 px) - and jittered versions of the real dots."""
import numpy as np
rng=np.random.default_rng(5); N=200000; ell=0; level=0
for _ in range(N):
    P=rng.random((5,2))*[800,330]; x,y=P[:,0],P[:,1]
    A,B,C,D,E,F=np.linalg.svd(np.c_[x*x,x*y,y*y,x,y,np.ones(5)])[2][-1]
    if B*B-4*A*C<0:
        ell+=1; t=0.5*np.degrees(np.arctan2(B,A-C))
        if min(abs(t),abs(abs(t)-90))<0.3: level+=1
print(f"random 5-point sets: ellipse {ell/N:.3f}; ellipse AND axis level within 0.3 deg: {level/N:.4f}  (~1 in {N/max(level,1):.0f})")
