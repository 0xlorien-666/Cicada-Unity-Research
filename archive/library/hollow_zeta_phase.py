from pathlib import Path
exec((Path(__file__).parent/'hollow_instruction_audit.py').read_text().split('I=[];K=[];labs=[]')[0])
import mpmath as mp
# First seven nontrivial zero ordinates, used only as pre-specified frequencies, not as evidence that a finite sum is zeta.
t=np.array([float(mp.im(mp.zetazero(j))) for j in range(1,8)])
ids=G[3:-3,3:-3].ravel();x=H[ids];R=np.random.default_rng(3301);B=20000;z=np.tile(x,(B+1,1))
for pg in [ids<232,ids>=232]:
 for r in rings[3:]:
  j=np.flatnonzero(pg & np.isin(ids,r) & (x!=0));z[1:,j]=R.permuted(z[1:,j],axis=1)
# phase locking of log ratios over fixed lag64, magnitude; no fitting t, no arbitrary phase.
log=np.log(gp[z]);diff=log[:,64:]-log[:,:64];v=np.abs(np.exp(1j*diff[:,:,None]*t[None,None,:]).mean(1));print('t',t.tolist());print('observed',v[0].tolist());print('means',v[1:].mean(0).tolist());print('tails',(v[1:]>=v[0]).sum(0).tolist());mu=v[1:5001].mean(0);sd=v[1:5001].std(0);w=(v-mu)/sd;print('adjusted',int((w[5001:].max(1)>=w[0].max()).sum()),15000)
