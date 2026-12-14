"""Five points fix exactly one conic. Which conic do the five dots (page 7) define - an ellipse?
Report centre, semi-axes, tilt, eccentricity in page pixels and as fractions of the page (2400x3600)."""
import sys,numpy as np; sys.path.insert(0,'../fold')
from dots import dots
for n in (7,23,56):
    P=dots(n); x,y=P[:,0],P[:,1]
    M=np.c_[x*x,x*y,y*y,x,y,np.ones(5)]
    A,B,C,D,E,F=np.linalg.svd(M)[2][-1]
    disc=B*B-4*A*C
    kind="ELLIPSE" if disc<0 else ("hyperbola" if disc>0 else "parabola")
    Q=np.array([[A,B/2],[B/2,C]]); c=np.linalg.solve(2*Q,[-D,-E])
    Fc=F+0.5*(D*c[0]+E*c[1]); ev,evec=np.linalg.eigh(Q); ax=np.sqrt(-Fc/ev)
    tilt=np.degrees(np.arctan2(evec[1,np.argmin(ax)],evec[0,np.argmin(ax)]))
    a,b=max(ax),min(ax); e=np.sqrt(1-(b/a)**2)
    print(f"page {n}: {kind}  centre=({c[0]:.0f},{c[1]:.0f}) = ({c[0]/2400:.3f}W,{c[1]/3600:.3f}H)  semi-axes {a:.0f},{b:.0f}  ratio {a/b:.3f}  ecc {e:.3f}  minor-axis tilt {tilt:.1f} deg")
    res=M@np.array([A,B,C,D,E,F]); print("   residual on the 5 dots (should be ~0):",np.abs(res).max().round(6))
