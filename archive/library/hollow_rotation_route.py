import numpy as np, itertools
exec(open('/mnt/data/hollow_backward.py').read().split('# 128 hex chars')[0])
cycle=np.array([pow(27,i,29) for i in range(28)]); logs=np.full(29,-1); logs[cycle]=np.arange(28)
h=np.array([int(c,16) for c in '36367763ab73783c7af284446c59466b4cd653239a311cb7116d4618dee09a8425893dc7500b464fdaf1672d7bef5e891c6e2274568926a49fb4f45132c2a8b4'])
# Backward core, four quadrants, row chunks of four and columns of four.
perms=[]
for k in [0,1]:
 for t in [0,1]:
  j=np.arange(128).reshape(8,16)
  if t:j=j.T
  if k:j=j.reshape(j.shape[0]//2,2,j.shape[1]//2,2).transpose(0,2,1,3).reshape(32,4)
  else:j=j.reshape(32,4)
  perms.append((f'{"2x2" if k else "quartet"} {"column" if t else "row"}',j))
j=np.arange(128).reshape(2,4,2,8).transpose(1,3,0,2).reshape(32,4);perms.append(('quadrant',j))
# Transform groups while holding rotations at their positions; or move both streams. Stable sorting is not independently reversible without state/control sequence.
# Each quartet can also be cyclically shifted by the first member's rotation; inverse sign tested.
labels=[]
for name,j in perms:
 for op in ['sort','sort descending','rotate +','rotate -']:
  for both in [False,True]:labels.append((name,op,'both' if both else 'groups only'))
for op in ['+','-']:
 for step in [1,4]:
  for both in [False,True]:labels.append(('seven row controls',op+str(step),'both' if both else 'groups only'))
# Scores: bigram score on reconstructed indices, group horizontal/vertical agreement, and hash projection agreement on rotation or group-derived nibble (low 4 log bits).
def evaluate(z,return_candidates=False):
 e=logs[z[:,::-1]];g=e%7;r=e//7;n=len(z); results=[];candidates=[]
 def add(gg,rr):
  ee=7*rr+gg;out=cycle[ee]; gg2=gg.reshape(n,8,16)
  sc=np.column_stack([score(out), ((gg2[:,:,1:]==gg2[:,:,:-1]).sum((1,2))+(gg2[:,1:,:]==gg2[:,:-1,:]).sum((1,2))), (ee%16==h).sum(1)])
  results.append(sc)
  if return_candidates:candidates.append(out[0])
 for name,j in perms:
  jj=j.ravel(); inv=np.argsort(jj); aG=g[:,j];aR=r[:,j];
  for op in ['sort','sort descending','rotate +','rotate -']:
   if op.startswith('sort'):ix=np.argsort(aR if op=='sort' else -aR,axis=2,kind='stable')
   else:ix=(np.arange(4)[None,None,:]+(1 if op=='rotate +' else -1)*aR[:,:,:1])%4
   gg=np.take_along_axis(aG,ix,2).reshape(n,128)[:,inv];rr=np.take_along_axis(aR,ix,2).reshape(n,128)[:,inv]
   add(gg,r);add(gg,rr)
 for op in ['+','-']:
  for step in [1,4]:
   ix=(np.arange(16)[None,None,:]+(1 if op=='+' else -1)*step*r[:,:7,None])%16
   gg=np.concatenate([g[:,:16].reshape(n,1,16),np.take_along_axis(g[:,16:].reshape(n,7,16),ix,2)],1).reshape(n,128)
   rr=np.concatenate([r[:,:16].reshape(n,1,16),np.take_along_axis(r[:,16:].reshape(n,7,16),ix,2)],1).reshape(n,128)
   add(gg,r);add(gg,rr)
 return (np.stack(results,1),candidates) if return_candidates else np.stack(results,1)
obs,cands=evaluate(core[None],True);obs=obs[0]; print('models',len(labels),'raw reverse bigram',score(core[::-1]),'control bigram',score(dec),score(y));print('raw group adjacency',((logs[core[::-1]].reshape(8,16)%7)[:,1:]==(logs[core[::-1]].reshape(8,16)%7)[:,:-1]).sum()+((logs[core[::-1]].reshape(8,16)%7)[1:]==(logs[core[::-1]].reshape(8,16)%7)[:-1]).sum())
# Fixed core multiset and seven prefix runes, shuffle remaining 121 only. This conditions on the findings used to design the test.
rng=np.random.default_rng(55128);N=10000;null=[]
for _ in range(N//250):
 z=np.tile(core,(250,1));z[:,:121]=rng.permuted(z[:,:121],axis=1);null.append(evaluate(z))
null=np.concatenate(null);mu=null[:2000].mean(0);sd=null[:2000].std(0);sd=np.where(sd==0,1,sd);z=(obs-mu)/sd;nz=(null[2000:]-mu)/sd
for k,name in enumerate(['bigram','group adjacency','hash low nibble']):
 i=z[:,k].argmax(); print(name,'best',labels[i],'score',obs[i,k],'z',z[i,k],'family p',(1+(nz[:,:,k].max(1)>=z[i,k]).sum())/(len(nz)+1));print('raw best',labels[obs[:,k].argmax()],obs[:,k].max());
print('global p',(1+(nz.max((1,2))>=z.max()).sum())/(len(nz)+1));print('top bigram candidate',''.join(letters[i] for i in cands[obs[:,0].argmax()]))
