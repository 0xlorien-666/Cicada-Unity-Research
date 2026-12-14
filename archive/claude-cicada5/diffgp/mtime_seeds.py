"""The 8 boot-image file mtimes as seeds, under the verified cipher form (same decoder/control as seed_battery_diff)."""
import sys, numpy as np
sys.path.insert(0,'/home/claude/cicada5/seeds'); sys.path.insert(0,'/home/claude/cicada5/explore')
from gensm import GENS, fold30
from ddecode import ddecode
from common import all_sections
T=[1356597473,1356825602,1356827461,1357128136,1357171726,1357171737,1357176222,1357176310]
L=250; KL=320; rows=[];lab=[]
for m in (29,30):
    for g,f in GENS.items():
        for s in T: a=f(s,KL,m); rows.append(fold30(a) if m==30 else a); lab.append((g,m,s))
K=np.array(rows); NN=400; null=np.random.default_rng(29).integers(0,29,(NN,KL)); KK=np.vstack([K,null])
Z=[];best=(0,)
for s in all_sections():
    if s['solved']: continue
    for pi,pg in enumerate(s['pages']):
        cc=np.asarray(pg if pi else s['c'])[:L]
        if len(cc)<40: continue
        zz=np.max([(lambda sc:(sc-sc[-NN:].mean())/sc[-NN:].std())(ddecode(cc,KK,sg)) for sg in (1,-1)],0); Z.append(zz)
        i=int(zz[:len(K)].argmax()); best=max(best,(float(zz[i]),s['name'],pi,lab[i]))
Z=np.array(Z); m=Z.mean(0); i=int(m[:len(K)].argmax())
print(len(K),'streams x',len(Z),'targets | best single z %.2f'%best[0],best[1:],'| best mean %.3f %s vs random rows mean %.3f sd %.3f max %.3f'%(m[i],lab[i],m[-NN:].mean(),m[-NN:].std(),m[-NN:].max()))
