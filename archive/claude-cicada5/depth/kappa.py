"""Classic Friedman kappa (coincidence) test for key reuse WITHOUT drift: if two units share the key at a fixed
offset, c_A[i]==c_B[i+o] at rate sum U^2 ~ 0.062 instead of 1/29=0.0345. All unsolved sections & pages,
raw and F-stripped, offsets -40..40, plus the 'drift-free from the start' window (first 40 runes, offset 0).
Look-elsewhere: compare the max z with the same scan run on shuffled copies."""
import sys, numpy as np, itertools
for p in ['explore','']: sys.path.insert(0,'/home/claude/cicada5/'+p)
from common import all_sections
from depth import strip, encrypt
def scan(units,O=40):
    out=[]
    for (na,a),(nb,b) in itertools.combinations(units,2):
        for o in range(-O,O+1):
            if o>=0: x,y=a[:len(b)-o] if len(b)-o<len(a) else a, b[o:o+len(a)]
            else: x,y=a[-o:],b[:len(a)+o]
            n=min(len(x),len(y))
            if n<40: continue
            k=(x[:n]==y[:n]).sum(); z=(k-n/29)/np.sqrt(n/29*(28/29)); out.append((z,k,n,na,nb,o))
    return out
secs=[s for s in all_sections() if not s['solved']]
rng=np.random.default_rng(3)
# control: two LP1 texts, same key, NO re-roll, F interrupts only, raw
S={s['name']:s for s in all_sections()}; k=rng.integers(0,29,5000)
def enc_noreroll(p,k):
    c=[];j=0
    for x in p:
        if x==0: c.append(0); continue
        c.append((x-k[j])%29); j+=1
    return np.array(c)
ca=strip(enc_noreroll(S['003_a_koan']['p'],k)); cb=strip(enc_noreroll(S['004_the_loss_of_divinity']['p'],k))
r=[x for x in scan([('A',ca),('B',cb)]) if x[5]==0][0]; print('CONTROL (same key, no reroll, F-stripped) offset 0: z=%.1f (%d/%d)'%(r[0],r[1],r[2]))
for label,f in [('raw',np.asarray),('F-stripped',strip)]:
    for lvl in ['section','page']:
        units=[(s['name'][:14],f(s['c'])) for s in secs] if lvl=='section' else \
              [(f"{s['name'][:14]}/p{i}",f(pg)) for s in secs for i,pg in enumerate(s['pages']) if len(pg)>=40]
        R=scan(units); zs=np.array([x[0] for x in R]); best=max(R)
        Rn=scan([(n,rng.permutation(u)) for n,u in units]); zn=np.array([x[0] for x in Rn])
        o0=[x for x in R if x[5]==0]; z0=np.array([x[0] for x in o0])
        print(f'{label:10s} {lvl:7s}: {len(R)} tests, max z {best[0]:.2f} ({best[3]} x {best[4]} off {best[5]}, {best[1]}/{best[2]}) | shuffled max z {zn.max():.2f} | mean z real {zs.mean():.3f} vs shuffled {zn.mean():.3f} | offset-0 only: mean z {z0.mean():.3f}, max {z0.max():.2f}')
