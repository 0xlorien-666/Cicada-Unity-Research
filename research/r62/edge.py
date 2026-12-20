from PIL import Image
import numpy as np
import hashlib
def edge(p):return np.asarray(Image.open(f'r56/p{p}.jpg').convert('RGB').crop((1824,0,2400,3600)))
a,b=edge(54),edge(55)
y,x=np.where(np.any(a!=b,axis=2))
print(len(x),1824+x.min(),1824+x.max(),y.min(),y.max())
for t in [a,b]:print(hashlib.sha256(t[:,8:].tobytes()).hexdigest())
print('under 128',np.sum((a[:,:,0]<128)!=(b[:,:,0]<128)))
