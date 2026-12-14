from pathlib import Path
exec((Path(__file__).parent/'hollow_instruction_audit.py').read_text().split('H=seq(text(15))')[0])
H=seq(text(15)); ix=np.arange(308).reshape(14,22)[3:-3,3:-3].ravel()[::-1]; u,v=H[ix[:64]],H[ix[64:]]; I=np.arange(29); R=gp%29
print('page55 paired positions',int((ix[:64]>=232).sum()),int((ix[64:]>=232).sum()))
print('old rule matches',int((v==27*u%29).sum()))
# Paired channel assumption: v represents the second rune or prime residue of that rune. Compare both representations, and fixed additive offsets to existing multiplicative rule.
fixed=[('identity',I),('add7',(I+7)%29),('sub7',(I-7)%29),('mul27',27*I%29),('mul14',14*I%29)]
F=np.array([x[1] for x in fixed]); pred=F[:,u]
# equality, prime-residue equality (inclusive), collision-only equality

def stat(vv):
 eq=vv[:,None,:]==pred[None,:,:]; res=R[vv[:,None,:]]==R[pred[None,:,:]]; return np.stack([eq.sum(-1),res.sum(-1),(res&~eq).sum(-1)],-1)
o=stat(v[None])[0];print('fixed models [exact,residue,collision-only]',[(n,a.tolist()) for (n,_),a in zip(fixed,o)])
rng=np.random.default_rng(5517); B=50000; old=v==27*u%29; rest=np.flatnonzero(~old)
# fixed upper row; shuffled lower inventory, second control holds exact observed mul27 pairs fixed and rejects extra old-rule matches.
q=np.tile(v,(B,1));q=rng.permuted(q,axis=1); s=stat(q);print('unconditional tails', (s>=o).sum(0).tolist(),B)
q=np.tile(v,(B,1));q[:,rest]=rng.permuted(q[:,rest],axis=1);q=q[~np.any(q[:,rest]==pred[3,rest],axis=1)];s=stat(q);print('conditional tails', (s>=o).sum(0).tolist(),len(q))
# actual page55 vs preceding 76 positions: test all crosspage contiguous windows, forward and reverse; allow same 5 rules. Null conditional on p54 inventory and p55 fixed, all model/window selection repeated.
a,b=H[:232],H[232:]; W=np.lib.stride_tricks.sliding_window_view(np.arange(232),76); W=np.concatenate([W,W[:,::-1]]); pp=F[:,b];
def scan(aa):
 x=aa[:,W]; eq=x[:,:,None,:]==pp[None,None,:,:]; res=R[x[:,:,None,:]]==R[pp[None,None,:,:]]; return np.stack([eq.sum(-1),res.sum(-1),(res&~eq).sum(-1)],-1)
s=scan(a[None])[0];
for j,n in enumerate(['exact','residue','collision-only']):
 k=np.unravel_index(s[:,:,j].argmax(),s.shape[:2]);print('crosspage best',n,'start',int(W[k[0]].min()+1),'reverse',bool(k[0]>=157),'rule',fixed[k[1]][0],'count',s[k[0],k[1],j]);
# For each of the three scores use max standardized statistic across model/window. Train means on first 500, eval next 1500.
vals=[]; ids=np.flatnonzero(a!=0)
for _ in range(100):
 q=np.tile(a,(20,1));q[:,ids]=rng.permuted(q[:,ids],axis=1);vals.append(scan(q))
y=np.concatenate(vals);mu=y[:500].mean(0);sd=y[:500].std(0);sd[sd==0]=1;z=(s-mu)/sd;zz=(y[500:]-mu)/sd
print('crosspage standardized maxima',z.max((0,1)).tolist(),'family tails',(zz.max((1,2))>=z.max((0,1))).sum(0).tolist(),len(zz))
# Check the exact information-loss mechanism: nonzero shift collisions iff difference between two collision pairs is shift; list triple-channel repair using +7 and -7.
print('triple 0,+7,-7',len(set(zip(R,R[(I+7)%29],R[(I-7)%29]))))
for k in [7,-7]:
 pair=list(zip(R,R[(I+k)%29])); print('pair collision',k,[(i,j,tuple(map(int,pair[i]))) for i in I for j in I if j>i and pair[i]==pair[j]])
