import numpy as np
from pathlib import Path
from collections import Counter
p=29;A=np.array([[11,12,28],[3,24,10],[11,27,23]],dtype=np.int64);B=np.array([[0,10,6],[25,9,11],[6,6,20]],dtype=np.int64);I=np.eye(3,dtype=np.int64);N=29**3
vec=np.indices((29,29,29)).reshape(3,-1).T;w=np.array([841,29,1]);start=841

def explore(a,b,detail=False):
 visited=np.zeros(N,bool);visited[start]=True;front=np.array([start]);dist=0;hist=[1];parents=np.full(N,-1);labels=np.zeros(N,int)
 while len(front):
  both=np.concatenate([(vec[front]@a.T%p)@w,(vec[front]@b.T%p)@w]);new,ix=np.unique(both,return_index=True);keep=~visited[new];new=new[keep];ix=ix[keep]
  if not len(new):break
  if detail:parents[new]=front[ix%len(front)];labels[new]=ix//len(front)
  visited[new]=True;front=new;dist+=1;hist.append(len(front))
 if detail:
  v=int(front[0]);word='';cur=v
  while cur!=start:word='AB'[labels[cur]]+word;cur=parents[cur]
  print('farthest',vec[v].tolist(),'word',word,'distance',dist,'hist',hist)
 return int(visited.sum()),dist

def adj(x):
 return np.stack([np.cross(x[:,1],x[:,2]),np.cross(x[:,2],x[:,0]),np.cross(x[:,0],x[:,1])],axis=2)%p
rng=np.random.default_rng(20261213);S=rng.integers(0,p,(6000,3,3));adjS=adj(S);det=np.einsum('ni,ni->n',S[:,0],adjS[:,:,0])%p;valid=det!=0;S=S[valid];adjS=adjS[valid];det=det[valid];inv=adjS*np.array([pow(int(d),-1,p) for d in det])[:,None,None]%p;assert np.all(S@inv%p==I)
Q=S@B@inv%p
print('actual orbit',explore(A,B,True));res=Counter(explore(A,b) for b in Q[:128]);print('relative conjugation 128 orbit/distance frequencies',sorted(res.items()))
def power(x,k):
 out=np.broadcast_to(I,x.shape).copy()
 while k:
  if k&1:out=out@x%p
  x=x@x%p;k//=2
 return out
def projective_scalar(x):return (x==x[:,0,0,None,None]*I).all(axis=(1,2)) & (x[:,0,0]!=0)
def exact28(x):return projective_scalar(power(x,28))&~projective_scalar(power(x,14))&~projective_scalar(power(x,4))
first=exact28(A@A@Q%p);second=exact28(A@Q@Q%p);print('relative conjugation control N',len(Q),'AAB order28',int(first.sum()),'ABB order28',int(second.sum()),'both',int((first&second).sum()))
