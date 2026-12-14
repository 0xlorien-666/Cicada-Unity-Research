import numpy as np
from pathlib import Path
from scipy.optimize import minimize
root=Path(__file__).parent
exec((root/'counter_family_zoom.py').read_text().split("print('RADIX")[0])
# fixed published phases, no search. Split chronologically, exclude pairs straddling midpoint and unknown d0.
spec=[('Mobius',10,0,1903,9,24),('Cuneiform',13,91,1559,8,15),('Hollow',15,0,308,9,12)]
I=np.array([-1]+[(i*i+pow(i,-2,29))%29 for i in range(1,29)])
R=np.flatnonzero(~np.isin(np.arange(29),[0,1,12,17,28])); rng=np.random.default_rng(3301421); B=10000
# Random group assignment preserves parity and known shifts/differences/exact equality.
T=np.tile(I,(B+1,1))
for b in [0,1]:
 r=R[R%2==b]; T[1:,r]=I[r][np.argsort(rng.random((B,len(r))),axis=1)]
N=[]; desc=[]; pairs=[]
for name,s,a,b,h,shift in spec:
 x=seq(text(s))[a:b];d=np.r_[-1,np.diff(x)%29]; n=len(x)
 if name=='Mobius':
  t=np.arange(n);t=t[(t%80>=8)&(t%80<36)&(t>=h+28)];e=np.c_[t-28,t]
 elif name=='Cuneiform':e=edges(n,h,80,79,28,1)
 else:e=edges(n,h,50,11,25,0)
 # Use disjoint endpoints; Hollow mirrors at width 25 can share an endpoint.
 seen=set();keep=[]
 for l,r in e:
  if l not in seen and r not in seen:keep.append((l,r));seen.update((l,r))
 e=np.array(keep);l,r=e.T;u=d[l];v=d[r];w=(v-shift)%29
 ok=(u!=w)&np.isin(u,R)&np.isin(w,R)
 ct=np.zeros((29,29),int);np.add.at(ct,(u[ok],w[ok]),1)
 mask=(T[:,:,None]==T[:,None,:]);nn=np.einsum('bij,ij->b',mask,ct);N.append(nn);desc.append((name,len(e),ok.sum()))
 pairs.append((name,u,v,e,n,shift))
N=np.array(N).T;Z=(N-N[1:].mean(0))/N[1:].std(0);mx=np.max(abs(Z[1:]),axis=1)
print('Shift-corrected differential invariant, excluding equality and exceptional states. Parity-preserving class randomization. Three-model correction.')
for j,ds in enumerate(desc):print(*ds,'matches',N[0,j],'null',round(N[1:,j].mean(),3),'family p',round((1+sum(mx>=abs(Z[0,j])))/(B+1),5))
# Conditional distributions of d_left given observed delta=d_right-d_left.
# Model latent shared uniform X and iid GP residues. Under additive reuse the conditional is uniform,
# given delta and neither observed movement zero. Alternative maps on X: -X, inverse(X), -inverse(X).
# Treat inv(0)=0 for a full permutation (explicit convention). After subtracting known shift from key right.
def model_tables(shift,wt):
 f=np.bincount(G,weights=wt,minlength=29);x=np.arange(29); inv=np.array([0]+[pow(i,-1,29) for i in range(1,29)])
 # array indexed by delta, left movement, model
 mats=[]
 for fun in [x,(-x)%29,inv,(-inv)%29]:
  L=f[(x[:,None]-x[None,:])%29]; R=f[(x[:,None]-fun[None,:]-shift)%29]; J=L@R.T/29
  mats.append(J[x[None,:],(x[:,None]+x[None,:])%29])
 A=np.stack(mats,axis=-1); A[:,0,:]=0; A[(x[:,None]+x[None,:])%29==0,:]=0; A/=A.sum(1,keepdims=True)
 return A
# Conditional likelihood fit: additive baseline, nonadditive mixture. Conditional model intentionally discards all signal in delta.
def fit(L):
 k=L.shape[-1]; w=np.ones(k)/k
 for _ in range(2000):
  ww=(L*w/(L@w)[:,None]).mean(0)
  if np.max(abs(ww-w))<1e-8:break
  w=ww
 return w
for wtname,wt in [('uniform GP letters',np.ones(29)/29),('solved LP1 frequencies',weights)]:
 print('\n',wtname)
 for name,u,v,e,n,shift in pairs:
  # Exclude observed zero movements to condition away doublet suppression.
  valid=(u!=0)&(v!=0);delta=(v-u)%29; A=model_tables(shift,wt); LL=A[delta,u]; print(name,'offset',shift,'pairs',len(u),'nonzero',sum(valid))
  for tr in [0,1]:
   a=valid&(e[:,1]<n//2);b=valid&(e[:,0]>=n//2);train,test=(a,b) if tr==0 else (b,a)
   w=fit(LL[train]);test_d=delta[test];test_u=u[test];S=np.log((A[test_d,test_u]@w)/A[test_d,test_u,0]).sum()
   # Under additive model, sample left movement conditional on observed delta; score frozen model.
   Q=A[test_d]@w; base=A[test_d,:,0]; ratio=np.divide(Q,base,out=np.ones_like(Q),where=base>0); score=np.log(ratio); cdf=np.cumsum(base,axis=1); cdf[:,-1]=1
   uu=(rng.random((B,len(test_d),1))>cdf[None,:,:]).sum(-1); z=score[np.arange(len(test_d))[None,:],uu].sum(1);p=(1+sum(z>=S-1e-12))/(B+1)
   print(' train half',tr,'N',sum(train),sum(test),'weights add neg inv neginv',w.round(4),'heldout gain bits',round(S/np.log(2),5),'conditional p',round(p,5))
print('Conditional null assumes iid plaintext residues and uniform shared key; conditioning on delta and nonzero movements does not preserve higher-order word correlations. Reverse split is sensitivity check, not independent confirmation.')
# Oracle power: even knowing the correct nonlinear map, can the conditional likelihood distinguish it?
# Uses same heldout delta pattern; 3000 samples per model; not a test of real ciphertext.
B2=3000
print('\nOracle synthetic power at nominal 5% (correct alternative known, LP1 frequencies)')
for name,u,v,e,n,shift in pairs:
 m=(u!=0)&(v!=0)&(e[:,0]>=n//2); dd=(v-u)[m]%29; A=model_tables(shift,weights)[dd]; base=A[:,:,0]; out=[]
 def sample(q):
  c=np.cumsum(q,axis=1);c[:,-1]=1;return (rng.random((B2,len(dd),1))>c[None,:,:]).sum(-1)
 uu=sample(base)
 for j in [1,2,3]:
  q=A[:,:,j]; log=np.log(np.divide(q,base,out=np.ones_like(q),where=base>0)); ix=np.arange(len(dd))[None,:];z=log[ix,uu].sum(1);threshold=np.quantile(z,.95);v2=sample(q);s=log[ix,v2].sum(1);out.append(round(100*np.mean(s>threshold),2))
 print(name,'pairs',len(dd),'negation/inversion/negative inversion power %',out)
