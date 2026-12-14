from pathlib import Path
import numpy as np,json
from itertools import product
from scipy.optimize import milp,Bounds,LinearConstraint
from scipy.sparse import csc_matrix
R=Path(__file__).parent
exec((R/'cicada_two_leads_audit.py').read_text().split('for name,v in')[0])
D=json.loads((R/'cicada_plane_inputs.json').read_text());raw={int(k):np.array(v['indices']) for k,v in D.items()}
k=np.array([A.index(c) for c in 'ᚠᛁᚱᚠᚢᛗᚠᛖᚱᛖᚾᚠᛖ']);dec={**raw,1:28-raw[1],8:(31-raw[8])%29,14:(raw[14]-k[(np.arange(len(raw[14]))+D['14']['previous_len']-2)%len(k)])%29}
sel=[1,8,12,14,15];t=np.bincount(x,minlength=29)
print('three least frequent LP2',sorted(enumerate(t),key=lambda v:v[1])[:3]);print('identity missing LP2 counts',t[[12,22,25]].tolist())
# Exact inventory optimization. For each plate choose shift or Atbash+shift. Penalize excess count per target rune.
pars=list(product([1,28],range(29)));N=5*len(pars); M=np.zeros((34,N+29));M[5:,N:]=-np.eye(29)
lo=np.r_[np.ones(5),np.full(29,-np.inf)];hi=np.r_[np.ones(5),t];c=np.r_[np.zeros(N),np.ones(29)];integ=np.r_[np.ones(N),np.zeros(29)];b=Bounds(np.zeros(N+29),np.r_[np.ones(N),np.full(29,np.inf)])
for mode,d in [('raw',raw),('decoded',dec)]:
 for j,plate in enumerate(sel):
  for m,(a,s) in enumerate(pars):
   i=j*len(pars)+m;M[j,i]=1;M[5:,i]=np.bincount((a*d[plate]+s)%29,minlength=29)
 res=milp(c,integrality=integ,bounds=b,constraints=LinearConstraint(csc_matrix(M),lo,hi),options={'time_limit':8.0});print(mode,'status',res.status,'objective',res.fun,'lower bound',getattr(res,'mip_dual_bound',None),'gap',getattr(res,'mip_gap',None))
 if res.x is not None:
  choice=np.argmax(res.x[:N].reshape(5,-1),1);h=M[5:,:N]@np.rint(res.x[:N]);print('plate maps',[(p,pars[i]) for p,i in zip(sel,choice)],'excess',np.maximum(h-t,0).sum(),'missing',np.maximum(t-h,0).sum(),'mismatch bins',[(i,int(v)) for i,v in enumerate(h-t) if v>0])
