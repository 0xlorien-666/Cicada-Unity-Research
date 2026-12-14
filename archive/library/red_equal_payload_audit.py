from pathlib import Path
import numpy as np,re
exec((Path(__file__).parent/'hollow_instruction_audit.py').read_text().split('# Train on solved')[0])
pages={p['number']:p['text'] for s in range(7,18) for p in D[s]['pages']}; p6=seq(pages[6]); p7=seq(pages[7]); a=np.r_[p6[82:],p7[:194]]; h=seq(text(15));assert len(a)==len(h)==308
print('p6 p7 split',len(p6)-82,194,'Hollow',232,76,'GP sums',gp[a].sum(),gp[h].sum(),'index sums',a.sum(),h.sum(),'F positions',np.flatnonzero(a==0)+1,np.flatnonzero(h==0)+1)
# Fixed shape paths for 7x44,14x22,22x14 and 44x7. Compare identity and reflections and 2 known affine multipliers and shifts.
P0=[];names=[]
for r,c in [(7,44),(14,22),(22,14),(44,7)]:
 t=np.arange(308).reshape(r,c)
 for f,u in [('id',t),('halfturn',t[::-1,::-1]),('left right',t[:,::-1]),('up down',t[::-1,:]),('transpose',t.T)]:
  for fn,x in [('id',a),('atbash',28-a),('times14',14*a%29),('times27',27*a%29),('shift12',(a+12)%29),('shift24',(a+24)%29)]:
   P0.append(x[u.ravel()]);names.append((r,c,f,fn))
Y=np.array(P0);s=(Y==h).sum(1);j=s.argmax(); print('models',len(Y),'best',names[j],s[j]); print('direct identity',(a==h).sum(),'half-turn',(a[::-1]==h).sum());j=np.argmax((Y[:,:232]==h[:232]).sum(1));obs=(Y[j,232:]==h[232:]).sum(); print('selected using p54',names[j], 'p54',sum(Y[j,:232]==h[:232]),'p55',obs)
rng=np.random.default_rng(3301);B=10000;null=[];hold=[]
for _ in range(B//100):
 z=np.tile(h,(100,1));z[:,:232]=rng.permuted(z[:,:232],axis=1);z[:,232:]=rng.permuted(z[:,232:],axis=1); t=z[:,None,:]==Y[None,:,:];null.extend(t.sum(-1).max(1));j=t[:,:,:232].sum(-1).argmax(1);hold.extend(t[np.arange(100),j,232:].sum(-1))
print('family p',(1+sum(np.array(null)>=s.max()))/(B+1),'holdout p',(1+sum(np.array(hold)>=obs))/(B+1),'expected heldout',np.mean(hold))
