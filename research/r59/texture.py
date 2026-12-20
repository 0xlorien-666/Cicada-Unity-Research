import numpy as np
m=np.load('r59/m.npy')
rng=np.random.default_rng(3301)
for s in [8,12]:
 for area in ['wing','whole']:
  a=m[:262//s*s,:230//s*s];h,w=a.shape
  z=a.reshape(h//s,s,w//s,s).transpose(0,2,1,3).reshape(-1,s*s)
  y,x=np.indices((h//s,w//s));x=x.ravel()*s;y=y.ravel()*s
  if area=='wing':z=z[(y+s<=116)&((x+s<=98)|(x>=130))]
  z=z[z.sum(1)>=2]
  def count(z):
   b=z.reshape(-1,len(z[0]),s,s)
   return np.stack([p.sum((1,2,3)) for p in [b[:,:,:,:-1]&b[:,:,:,1:],b[:,:,:-1,:]&b[:,:,1:,:],b[:,:,:-1,:-1]&b[:,:,1:,1:],b[:,:,:-1,1:]&b[:,:,1:,:-1],b[:,:,:,:-2]&b[:,:,:,2:],b[:,:,:-2,:]&b[:,:,2:,:]]],1)
  obs=count(z[None])[0];null=np.concatenate([count(rng.permuted(np.broadcast_to(z,(50,*z.shape)),axis=2)) for i in range(100)])
  print(s,area,'tiles',len(z),'obs',obs,'expected',null.mean(0).round(2),'lower counts',(null<=obs).sum(0),'upper counts',(null>=obs).sum(0))
