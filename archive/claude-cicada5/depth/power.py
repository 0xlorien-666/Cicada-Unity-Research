"""Power check for the key-reuse (depth) tests: when can a shared key be seen at all?"""
import sys, numpy as np
for p in ['explore','']: sys.path.insert(0,'/home/claude/cicada5/'+p)
from common import all_sections
S={s['name']:s for s in all_sections()}; rng=np.random.default_rng(8)
pa=np.asarray(S['003_a_koan']['p']); pb=np.asarray(S['004_the_loss_of_divinity']['p']); n=min(len(pa),len(pb))
pa=pa[:n];pb=pb[:n]
def enc(p,k,interrupts,reroll):
    c=[];j=0;prev=-1
    for x in p:
        if interrupts and x==0: c.append(0); prev=0; continue
        v=(x-k[j])%29; j+=1
        if reroll and v==prev and rng.random()<0.81: v=(x-k[j])%29; j+=1
        c.append(v); prev=v
    return np.array(c)
for it,rr in [(False,False),(True,False),(True,True)]:
    zs=[]
    for t in range(20):
        k=rng.integers(0,29,3000); a=enc(pa,k,it,rr); b=enc(pb,k,it,rr)
        m=(a==b).sum(); zs.append((m-n/29)/np.sqrt(n/29*28/29))
    print(f'{n} runes, interrupts={it}, reroll={rr}: kappa z at offset 0 = {np.mean(zs):.1f} (sd {np.std(zs):.1f})')
