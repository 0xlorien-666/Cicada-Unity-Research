import numpy as np, zipfile,json,itertools
from pathlib import Path
from sympy import primerange
z=zipfile.ZipFile(Path(__file__).parent/'recovered/cicada_tools-main.zip')
A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'; D={int(n.split('/')[-2][:3]):json.loads(z.read(n)) for n in z.namelist() if n.endswith('section.json')}
def seq(s):return np.array([A.index(c) for c in s if c in A],int)
H=np.concatenate([seq(p['text']) for p in D[15]['pages']]);P=np.array(list(primerange(2,15000)))-1
ix=np.arange(len(H)).reshape(14,22)[3:-3,3:-3].ravel()[::-1];u,v=H[ix[:64]],H[ix[64:]];old=v==27*u%29;res=(v-27*u)%29
print('old hits',old.sum(),'positions (one based original section)',list(zip(ix[:64][old]+1,ix[64:][old]+1)))
print('residual frequency',np.bincount(res,minlength=29).tolist())
# Apply the documented sequential prime totient to the original manuscript order, page reset or to the extracted core, then check -2 relation.
# Four choices for where the prime counter starts, plus the known offset 84 after p56 skip.
labels=[];pred=[]
for layout,off,rev,skip,sign in itertools.product(['global','page reset','core','half reset'],[0,84,85,95,229,232],[False,True],[False,True],[-1,1]):
    groups={'global':[np.arange(308)],'page reset':[np.arange(232),np.arange(232,308)],'core':[ix],'half reset':[ix[:64],ix[64:]]}[layout]
    k=np.zeros(308,int)
    for g in groups:
        if rev:g=g[::-1]
        if skip:g=g[H[g]!=0]
        k[g]=sign*P[off:off+len(g)]
    a,b=k[ix[:64]],k[ix[64:]]
    for which,delta in [('both',b-27*a),('first only',-27*a),('second only',b)]:
        labels.append((layout,off,rev,skip,sign,which));pred.append(delta%29)
# unique prediction vectors
pred,ii=np.unique(np.array(pred),axis=0,return_index=True);labels=[labels[i] for i in ii];print('distinct schedules',len(pred))
obs=(pred==res).sum(1);gain=((pred==res)&~old).sum(1);lost=(old&(pred!=res)).sum(1)
for i in np.argsort(obs)[-5:][::-1]:print('top total',labels[i],int(obs[i]),'gain',int(gain[i]),'lost',int(lost[i]))
for i in np.argsort(gain)[-5:][::-1]:print('top residual',labels[i],int(gain[i]),'lost',int(lost[i]))
# compare with unrestricted residual shuffle conditional on known matches and residual composition; this deliberately conditions on the 13 already known matches.
rem=np.flatnonzero(~old); rng=np.random.default_rng(29172);B=20000;tail=0;tailcv=0;cvsum=0;tailtot=0
# choose model from rows 1&3 and test rows 2&4, then reverse. Frozen tie order from np.unique.
train=(np.arange(64)//16)%2==0
mask1=~old&train;mask2=~old&~train

def cv(eq):
    k=eq[:,:,mask1].sum(2).argmax(1);j=eq[:,:,mask2].sum(2).argmax(1)
    return eq[np.arange(len(eq)),k][:,mask2].sum(1)+eq[np.arange(len(eq)),j][:,mask1].sum(1)
observedcv=cv((pred==res)[None])[0];print('heldout residual matches',observedcv,'out of',len(rem))
for _ in range(B//100):
    r=np.tile(res,(100,1));r[:,rem]=rng.permuted(r[:,rem],axis=1);eq=pred[None,:,:]==r[:,None,:];tail+=sum(eq[:,:,rem].sum(2).max(1)>=gain.max());tailtot+=sum(eq.sum(2).max(1)>=obs.max());cs=cv(eq);tailcv+=sum(cs>=observedcv);cvsum+=cs.sum()
print('conditional residual-shuffle tails max residual, total, heldout',tail,tailtot,tailcv,'of',B,'heldout mean',cvsum/B)
# Additional check: shuffle actual target values preserving exact known matches, reject extra old matches. Both original marginals fixed.
B=5000;count=tail=tailtot=tailcv=0;mean=0
while count<B:
    y=np.tile(v,(300,1));y[:,rem]=rng.permuted(y[:,rem],axis=1);r=(y-27*u)%29;r=r[np.all(r[:,rem]!=0,axis=1)][:B-count];n=len(r)
    if not n:continue
    eq=pred[None,:,:]==r[:,None,:];tail+=sum(eq[:,:,rem].sum(2).max(1)>=gain.max());tailtot+=sum(eq.sum(2).max(1)>=obs.max());cs=cv(eq);tailcv+=sum(cs>=observedcv);mean+=cs.sum();count+=n
print('conditional target-shuffle tails max residual, total, heldout',tail,tailtot,tailcv,'of',B,'heldout mean',mean/B)
# independently verify full core geometry on forward orientation. Each match is the same in inverse direction.
print('untransformed residual nonzero counts max',np.bincount(res[~old],minlength=29).max())
