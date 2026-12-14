import itertools as it, numpy as np
P=np.array([2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109]); a=np.array([26,3,1,4,19,10,9,23]); b=np.array([4,18,24,20,10,16,26]); m=np.array([[434,1311,312,278,966],[204,812,934,280,1071],[626,620,809,620,626],[1071,280,934,812,204],[966,278,312,1311,434]])
ops={'add':np.add,'sub':np.subtract,'xor':np.bitwise_xor,'mul':np.multiply}; keys={'zero':np.zeros(7,dtype=int),'centre':np.full(7,809),'sum':np.full(7,3301)}
for name,k in [('inner',np.array([812,934,280,620,812,934,280,620])),('outer',np.array([434,1311,312,278,966,1071,626,204,434,1311,312,278,966,1071,626,204])),('flat',m.ravel())]:
 for rev in [False,True]:
  for j in range(len(k)):keys[f'{name}:{rev}:{j}']=np.roll(k[::-1] if rev else k,j)[:7]
outputs={}; count=0
for swap,ra,rb,inter,rev,prime in it.product([0,1],repeat=6):
 x,y=a[:4],a[4:];x,y=(y,x) if swap else (x,y);x=x[::-1] if ra else x;y=y[::-1] if rb else y;v=np.stack([x,y],axis=1).ravel() if inter else np.r_[x,y];v=v[::-1] if rev else v;v=P[v] if prime else v
 for op,f in ops.items():
  w=f(v[:-1],v[1:])
  for kn,k in keys.items():
   for on,g in ops.items():
    q=tuple(g(w,k)%29);count+=1;outputs.setdefault(q,(swap,ra,rb,inter,rev,prime,op,kn,on))
arr=np.array(list(outputs)); hits=(arr==b).sum(1); print('configs',count,'unique',len(arr),'max',hits.max(),'exact',sum(hits==7));
for i in np.argsort(hits)[-3:][::-1]:print(hits[i],arr[i],outputs[tuple(arr[i])]);
rng=np.random.default_rng(3301); print('random targets >= observed',sum(((arr==rng.integers(0,29,7)).sum(1).max()>=hits.max()) for _ in range(100)))
print('ring mod29',m%29)
