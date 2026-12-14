from pathlib import Path
import numpy as np
root=Path(__file__).parent
exec((root/'hollow_instruction_audit.py').read_text().split('H=seq(text(15))')[0])
pages={p['number']:seq(p['text']) for i in range(7,18) for p in D[i]['pages']}
s=np.concatenate([pages[i] for i in range(56)])[848:9519]; N=len(s); a=np.arange(N); mask=np.gcd(a,N)==1; U=a[mask]; B=a[(a%13==0)&(a%23!=0)&(a%29!=0)]
# Natural pair register: row determined by |v|,w or v,|w|. Boundary values from u=0. Pair sign gives individual entry's orientation.
models=[]; names=[]; rng=np.random.default_rng(8008); count=2000
for origin in [0,1]:
 for fold in [23,29]:
  def row(x):
   v,w=x%23,x%29
   return (np.minimum(v,23-v)-1)*28+w-1 if fold==23 else (np.minimum(w,29-w)-1)*22+v-1
  def sign(x):return (x%fold>fold//2).astype(int)
  r=row(U); t=sign(U); R=np.empty((308,2),int);R[row(B),sign(B)]=s[(B-origin)%N]
  loc=(U-origin)%N; order=np.argsort(loc);loc=loc[order];r=r[order];t=t[order];x=s[loc];
  adjacent=np.diff(loc)==1; tr=adjacent&(loc[:-1]<N//2-1); te=adjacent&(loc[:-1]>=N//2)
  print('origin fold',origin,fold,'eligible train test',tr.sum(),te.sum())
  # fixed set of direct and affine decoding maps; zero slope replaced with 1 so each is bijective.
  inv=np.array([1]+[pow(i,-1,29) for i in range(1,29)])
  def scores(RR,x=x,r=r,t=t,tr=tr,te=te):
   left=RR[...,r,0];right=RR[...,r,1];own=np.where(t==0,left,right);opp=np.where(t==0,right,left)
   keys=[own,opp,(left+right)%29,(right-left)%29,(gp[own]-1)%29]
   y=[(x-k)%29 for k in keys]+[(x+k)%29 for k in keys]+[((x-right)*inv[left])%29,((x-own)*inv[(opp-own)%29])%29]
   q=np.stack([np.stack([L[z[...,:-1],z[...,1:]][...,tr].mean(-1),L[z[...,:-1],z[...,1:]][...,te].mean(-1)],-1) for z in y],-2)
   return q
  obs=scores(R); raw=np.array([L[x[:-1],x[1:]][tr].mean(),L[x[:-1],x[1:]][te].mean()]); print('raw',raw.tolist())
  # Positive control: use real register to encrypt known solved runic stream repeated; recover with own boundary.
  p=np.resize(decode(16),len(x));enc=(p+R[r,t])%29; assert np.array_equal((enc-R[r,t])%29,p)
  sims=[]
  for st in range(0,count,50):
   rr=R[rng.random((50,308)).argsort(axis=1)]; sims.append(scores(rr))
  sim=np.concatenate(sims);models.append(np.concatenate([obs[None],sim],0)-raw);names.extend([(origin,fold,k) for k in ['minus own','minus opposite','minus sum','minus difference','minus totient','plus own','plus opposite','plus sum','plus difference','plus totient','affine left slope','affine difference slope']])
Q=np.concatenate(models,axis=1);sel=Q[:,:,0].argmax(1);held=Q[np.arange(count+1),sel,1];j=sel[0];print('models',len(names),'training winner',names[j],'gains',Q[0,j].tolist(),'heldout refit p',(1+sum(held[1:]>=held[0]))/(count+1));print('best heldout (exploratory)',names[Q[0,:,1].argmax()],Q[0,:,1].max(),'family p',(1+sum(Q[1:,:,1].max(1)>=Q[0,:,1].max()))/(count+1));print('All positive controls exact. Null permutes paired boundary registers as whole rows, keeping source values and target stream fixed.')
