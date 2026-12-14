from pathlib import Path
exec(Path(__file__).with_name('lp1_branches_followup.py').read_text().split('T={')[0])
# bijective cubing and cube-rooting in GF(29), and direction by actual page margin
counts=np.ones((29,29))
for h in solved:
 s=decode(h);np.add.at(counts,(s[:-1],s[1:]),1)
log=np.log(counts/counts.sum(1,keepdims=True))
rng=np.random.default_rng(1729)
params=[(c,e,m) for c in (0,14) for e in (3,19) for m in (0,1)]
lookup=np.array([[(pow((x-c)%29,e,29)+c)%29 for x in range(29)] for c,e,m in params])
pg=list(page_arrays(9)); s=np.concatenate([r for _,_,r in pg]); side=np.concatenate([np.full(len(r),k%2) for k,(_,_,r) in enumerate(pg)])
mapidx=np.array([np.where(side & m,j^2,j) for j,(c,e,m) in enumerate(params)])
# j^2 switches exponent, preserving center and mode.
def scores(v):
 q=lookup[mapidx,v];return log[q[:,:-1],q[:,1:]].mean(1)
base=log[s[:-1],s[1:]].mean(); obs=scores(s); j=obs.argmax(); hits=0
for k in range(999):
 t=np.concatenate([rng.permutation(r) for _,_,r in pg]); hits+=scores(t).max()>=obs[j]
print('8 models, raw',base,'best',obs[j],'params',params[j],'controls',hits,'/999')
for j,p in enumerate(params): print(p,obs[j])
print('focus root sums', [(p,int(gp[lookup[j,pg[5][2][45:68]]].sum())) for j,p in enumerate(params) if not p[2]])
