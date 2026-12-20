import json,numpy as np
from PIL import Image
from scipy.spatial.distance import cdist
D={p['number']:p for u in json.load(open('mobius/unsolved.json')).values() for p in u['data']['pages']}
A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
def runs(v):
 z=np.flatnonzero(np.diff(np.r_[0,v.astype(int),0]));return list(zip(z[::2],z[1::2]))
def norm(m):
 yy,xx=np.where(m);a=m[yy.min():yy.max()+1,xx.min():xx.max()+1]
 h,w=a.shape;w=int(round(w*100/h));b=np.array(Image.fromarray(a).resize((w,100),Image.Resampling.NEAREST));o=np.zeros((128,128),bool);o[14:114,(128-w)//2:(128-w)//2+w]=b;return o
def load(p):
 m=np.array(Image.open(f'r56/p{p}.jpg').convert('L'))[:,598:1802]<140
 r=[(y,z) for y,z in runs(m.sum(1)>10) if 100<=z-y<=130]
 ls=D[p]['text'].splitlines();assert len(r)==len(ls)
 masks=[];coords=[];v=[];row=[]
 for j,((y,z),t) in enumerate(zip(r,ls)):
  seq=[A.index(c) for c in t if c in A];cols=[(a,b) for a,b in runs(m[y:z].sum(0)>2) if np.ptp(np.where(m[y:z,a:b])[0])>=80]
  if len(cols)!=len(seq) or any(c.isdigit() for c in t):continue
  for (a,b),q in zip(cols,seq):
   masks.append(norm(m[y:z,a:b]));coords.append((598+(a+b-1)/2,(y+z-1)/2));v.append(q);row.append(j)
 return np.array(masks),np.array(coords),np.array(v),np.array(row)
p={k:load(k) for k in [1,4,5,11,55]}
def templates(ps):
 x=np.concatenate([p[k][0] for k in ps]);v=np.concatenate([p[k][2] for k in ps]);print('templates counts',np.bincount(v,minlength=29).tolist());assert len(np.unique(v))==29
 return np.array([x[v==i].mean(0)>=.5 for i in range(29)])
T=templates([1,4]);H=templates([5,11])
def sim(a,b):
 a=a.reshape(len(a),-1).astype(np.float32);b=b.reshape(len(b),-1).astype(np.float32);inter=a@b.T;return inter/(a.sum(1)[:,None]+b.sum(1)-inter)
for k in [5,11,55]:
 m,c,v,r=p[k];s=sim(m,T);print('recognition',k,len(v),int((s.argmax(1)==v).sum()),'median IoU correct',np.median(s[np.arange(len(v)),v]))
ops=[lambda a:a[:,:,::-1],lambda a:a[:,::-1,:],lambda a:a[:,::-1,::-1],lambda a:np.rot90(a,1,axes=(1,2))]
names=['H','V','R180','R90']
def mapop(t,f):
 s=sim(f(t),T);best=s.argmax(1);v=s.max(1);gap=v-np.sort(s,axis=1)[:,-2];return best,v,gap
maps={}
for name,f in zip(names,ops):
 b,v,g=mapop(T,f);c,w,h=mapop(H,f);ok=(v>=.85)&(g>=.05)&(b==c)&(w>=.85)&(h>=.05)
 if name!='R90':ok&=b[b]==np.arange(29)
 print(name,'strong and reproduced',int(ok.sum()),'mappings',[(int(i),int(b[i]),round(float(v[i]),3),round(float(w[i]),3)) for i in np.where(ok)[0]])
 print('near misses',[(int(i),int(b[i]),round(float(v[i]),3),round(float(w[i]),3)) for i in np.where(~ok)[0]])
 maps[name]=np.where(ok,b,-1)
# fixed H mirror mappings and native pair coordinates
rng=np.random.default_rng(3301);N=20000
for k in [5,55]:
 m,x,v,r=p[k];q=x*[-1,1]+[2399,0];dist=cdist(q,x,metric='chebyshev');ii=dist.argmin(1);jj=dist.argmin(0);pairs=np.array([(i,j) for i,j in enumerate(ii) if i<j and jj[j]==i and dist[i,j]<=20])
 i,j=pairs.T;M=maps['H'];act=int((M[v[i]]==v[j]).sum());eligible=int((M[v[i]]>=0).sum());z=np.tile(v,(N,1))
 for rr in np.unique(r):
  a=np.where(r==rr)[0];z[:,a]=rng.permuted(z[:,a],axis=1)
 null=(M[z[:,i]]==z[:,j]).sum(1);print('holdout',k,'pairs',len(i),'eligible',eligible,'matches',act,'null',null.mean(),'p',(1+(null>=act).sum())/(N+1))
