"""Per-generator and per-seed aggregate: mean z across all page targets (best convention per target).
A real seed/generator should stand out on every page it covers, not just once."""
import numpy as np, json
from seed_battery import *
K,labels=keymatrix(); rng=np.random.default_rng(29); null=rng.integers(0,29,(NNULL,KL))
fake=np.random.default_rng(11).integers(0,29,(300,KL))
Z=[];F=[]
for s in all_sections():
    if s['solved']: continue
    for pi,pg in enumerate(s['pages']):
        c=np.asarray(pg if pi else s['c'])
        if len(c)<40: continue
        r=score(c,np.vstack([K,fake]),null)
        zz=np.max([x[0] for x in r],0); Z.append(zz[:len(K)]); F.append(zz[len(K):])
Z=np.array(Z);F=np.array(F); m=Z.mean(0); fm=F.mean(0)
print('targets',len(Z),'| random-key mean-z: mean %.3f sd %.3f max %.3f'%(fm.mean(),fm.std(),fm.max()))
gens=sorted(set(g for g,_ in labels))
for g in gens:
    ii=[i for i,l in enumerate(labels) if l[0]==g]; print('%-16s mean %.3f  best seed %.3f'%(g,m[ii].mean(),m[ii].max()))
i=int(m.argmax()); print('best (gen,seed):',labels[i],'%.3f'%m[i],' z vs random-key spread: %.1f'%((m[i]-fm.mean())/fm.std()))
json.dump(dict(gen_mean={g:float(m[[i for i,l in enumerate(labels) if l[0]==g]].mean()) for g in gens},rand_mean=float(fm.mean()),rand_sd=float(fm.std())),open('by_family.json','w'),indent=1)
