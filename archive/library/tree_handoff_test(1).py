import numpy as np,itertools as it
m=np.array([[434,1311,312,278,966],[204,812,934,280,1071],[626,620,809,620,626],[1071,280,934,812,204],[966,278,312,1311,434]])
a=np.array([4,3,1,26]); b=np.array([23,9,10,19]); target=np.array([26,16,10,20,24,18,4]); ops=[np.add,np.subtract,np.bitwise_xor,np.multiply]; out=set(); count=0
# Eight branch leaves, seven internal nodes of a complete binary tree, bottom-up.
for x,y in it.product([a,a[::-1]],[b,b[::-1]]):
 for leaves in [np.r_[x,y],np.r_[y,x],np.stack([x,y],1).ravel(),np.stack([y,x],1).ravel()]:
  for fs in it.product(ops,repeat=3):
   for k in [0,809,3301,812]:
    levels=[]; v=leaves
    for f in fs:
     v=(f(v[::2],v[1::2])+k)%29;levels.append(v)
    for order in [levels,levels[::-1]]:
     q=np.concatenate(order)
     for rev in [q,q[::-1]]:
      for shift in range(7):out.add(tuple(np.roll(rev,shift)));count+=1
arr=np.array(list(out));hits=(arr==target).sum(1);print(count,len(out),hits.max(),sum(hits==7));rng=np.random.default_rng(3301);print(sum(((arr==rng.integers(0,29,7)).sum(1).max()>=hits.max()) for _ in range(100)));print(arr[hits.argmax()])
