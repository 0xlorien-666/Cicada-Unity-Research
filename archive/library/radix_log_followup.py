from pathlib import Path
# reuse only definitions, not prior experiment loops
exec((Path(__file__).parent/'radix_frame_zoom.py').read_text().split('# exact positive control')[0])
logs=np.zeros(29,dtype=int)
for i in range(28):logs[pow(27,i,29)]=i
for s,m,phase in [(10,80,8),(15,50,36),(12,28,0)]:
 d=np.diff(seq(text(s)))%29
 for mode in ['clean','compact']:
  if mode=='clean':
   starts=np.arange(phase if phase else m,len(d)-m+2,m);x=d[starts[:,None]+np.arange(m)-1];x=x[(x!=0).all(1)]
  else:
   x=d[d!=0][phase:];x=x[:len(x)//m*m].reshape(-1,m)
  x=logs[x]; q=rng.permuted(np.tile(x,(2000,1,1)),axis=-1)
  def f(x):return legal(np.stack([x,x[...,::-1],27-x,27-x[...,::-1]],axis=-3),m).sum(-1)
  obs=f(x);sim=f(q);print('log digits',s,m,mode,'blocks',len(x),'valid',obs.tolist(),'family p',(1+sum(sim.max(1)>=obs.max()))/2001)
# Information capacity of the sparse zero locations, if they alone encode a missing-run-length vector.
from math import lgamma,log
N=12901;Z=86;K=374
lc=lambda n,k:(lgamma(n+1)-lgamma(k+1)-lgamma(n-k+1))/log(2)
print('exception position capacity bits',lc(N,Z),'arbitrary missing multiplicities capacity bits',lc(N+K-1,K))
