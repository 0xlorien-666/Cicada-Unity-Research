import numpy as np,itertools
exec(open('/mnt/data/hollow_backward.py').read().split('# 128 hex chars')[0])
cycle=np.array([pow(27,i,29) for i in range(28)]); logs=np.full(29,-1); logs[cycle]=np.arange(28)
q=y[-28:]; e=logs[core[::-1]]; print('final parable 28 unique',len(set(q)),'zeros',sum(q==0),'GP sum',gp[q].sum());print('prefix selectors',e[:7], 'base4 rotations',e[:7]//7,'CRT',e[:7]%4); print('selected values (forward table)',q[e[:7]],'reverse',q[::-1][e[:7]])
# Treat Parable as table of 28 shifts, indexed by e, inverse table order and transposed 4x7. Two arithmetic signs, use same or opposite coordinate stream. Seven row control uses full cycle position, group, CRT state and ordinary state as shift. Evaluate only fixed 121-rune shuffle (page55 controls fixed).
labs=[]
for order in ['direct','reverse','transpose','transpose reverse']:
 for sign in [-1,1]:
  for domain in ['index','cycle']:
   labs.append((order,sign,domain))
for key in ['cycle','group','CRT','state']:
 for sign in [-1,1]:
  for unit in [1,4]:labs.append(('row shift',key,sign,unit))
def models(z):
 z=z[:,::-1]; e=logs[z]; n=len(z); sc=[]
 for t in [q,q[::-1],q.reshape(7,4).T.ravel(),q.reshape(7,4).T.ravel()[::-1]]:
  k=t[e]
  for sign in [-1,1]:
   sc.append(score((z+sign*k)%29));sc.append(score(cycle[(e+sign*k)%28]))
 for v in [e[:,:7],e[:,:7]%7,e[:,:7]%4,e[:,:7]//7]:
  for sign in [-1,1]:
   for unit in [1,4]:
    ix=(np.arange(16)[None,None,:]+sign*unit*v[:,:,None])%16; out=np.concatenate([z[:,:16].reshape(n,1,16),np.take_along_axis(z[:,16:].reshape(n,7,16),ix,2)],1).reshape(n,128);sc.append(score(out))
 return np.stack(sc,1)
obs=models(core[None])[0];rng=np.random.default_rng(57128);N=10000;null=[]
for _ in range(N//250):
 z=np.tile(core,(250,1));z[:,:121]=rng.permuted(z[:,:121],axis=1);null.append(models(z))
null=np.concatenate(null);mu=null[:2000].mean(0);sd=null[:2000].std(0);s=(obs-mu)/sd;ns=(null[2000:]-mu)/sd;i=s.argmax();print('best standardized',labs[i],obs[i],s[i], 'p',(1+(ns.max(1)>=s[i]).sum())/8001);print('best raw',labs[obs.argmax()],obs.max(),'raw',score(core[::-1]));print('best fixed Parable',labs[s[:16].argmax()],s[:16].max(),(1+(ns[:,:16].max(1)>=s[:16].max()).sum())/8001)
