from pathlib import Path
exec((Path(__file__).parent/'hollow_instruction_audit.py').read_text().split('I=[];K=[];labs=[]')[0])
from itertools import permutations,product
x=H[232:]; x=x[x!=20]; q=x.reshape(3,25)
a=np.arange(25).reshape(5,5);outer=np.r_[a[0,:],a[1:,4],a[4,3::-1],a[3:0:-1,0]]; inner=np.r_[a[1,1:4],a[2:4,3],a[3,2:0:-1],a[2,1]];center=np.array([12]); masks=[outer,inner,center]
for name,m in zip(['outer','inner','center'],masks):
 v=q[:,m];print(name,'indices',v.tolist(),'GP',gp[v].sum(1),'index',v.sum(1),'total',gp[v].sum(),v.sum(),'unique',len(np.unique(v)),'exception count',np.isin(v,E).sum())
print('3D core',gp[q[1].reshape(5,5)[1:4,1:4]].sum())
B=np.array([[434,1311,312,278,966],[204,812,934,280,1071],[626,620,809,620,626],[1071,280,934,812,204],[966,278,312,1311,434]])
pi=np.vectorize(lambda n:int(primepi(int(n))));phi=np.vectorize(lambda n:int(totient(int(n))))
keys=[np.zeros((5,5),int),pi(B)+phi(B),pi(B)-phi(B),pi(phi(B)),phi(pi(B)),pi(phi(B))-phi(pi(B))]
O=np.array([np.rot90(a,k)[:,::(-1 if f else 1)].ravel() for k in range(4) for f in range(2)])
K=np.unique(np.array([s*k.ravel()%29 for k in keys for s in [-1,1]]),axis=0)
I=[];KK=[]
for m in O[:,inner]:
 for order in permutations(range(3)):
  for inter in [False,True]:
   j=np.array(order)[:,None]*25+m;j=j.T.ravel() if inter else j.ravel()
   for k in K:
    v=np.tile(k[m],(3,1));v=v.T.ravel() if inter else v.ravel();I.append(j);KK.append(v)
I=np.array(I);KK=np.array(KK)
def stat(z):return score((z[:,I]+KK)%29).max(1)
obs=stat(x[None])[0];print('24 paths',len(I),'best score',obs,'decoded56',score(decode(16)))
# combined layers, one fixed first orientation, independent orientation of remaining layers, all sign choices, no shift or two functions combined
pairs=np.array(list(product(range(8),repeat=2)));signs=np.array(list(product([-1,1],repeat=3))); paths=[a.ravel(),np.r_[outer,inner,center],np.r_[center,inner[::-1],outer[::-1]]]
def collapse(z):
 z=z.reshape(-1,3,25);v=(z[:,0,None,None,:]*signs[None,:,0,None,None]+z[:,1,O[pairs[:,0]]][:,None]*signs[None,:,1,None,None]+z[:,2,O[pairs[:,1]]][:,None]*signs[None,:,2,None,None])%29; v=v.reshape(len(z),-1,25);y=(v[:,:,None,:]+K[None,None,:,:])%29
 return np.max(np.stack([score(y[...,p]).max((1,2)) for p in paths]),axis=0)
obc=collapse(x[None])[0];print('25 collapse models',len(pairs)*len(signs)*len(K)*len(paths),'best',obc)
rng=np.random.default_rng(550024);groups=[m[q[j,m]!=0]+25*j for j in range(3) for m in masks]; hits=np.zeros(2,int);N=200
for _ in range(N//10):
 z=np.tile(x,(10,1))
 for g in groups:z[:,g]=rng.permuted(z[:,g],axis=1)
 hits += [(stat(z)>=obs).sum(),(collapse(z)>=obc).sum()]
print('null hits',hits,N)
# exact inventory and same-index correspondence
v=q[:,inner].ravel();print('missing ordinary',np.setdiff1d(np.setdiff1d(np.arange(29),E),v).tolist(),'exceptions',v[np.isin(v,E)].tolist())
