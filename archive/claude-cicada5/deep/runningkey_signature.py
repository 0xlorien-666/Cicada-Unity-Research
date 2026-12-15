"""Does a RUNNING KEY taken from ordinary English text reproduce the LP2 statistics?
If c = p + k with both p and k English, doubles happen iff dp_i = -dk_i, so the doubles rate is
sum_v P(dp=v) P(dk=-v): it depends on how English letter-steps pair with their negatives.
Signature to match (LP2 unsolved): IoC 1.00, doubles 0.0066, diff-IoC ~1.02, conditional IoC 1.026.
Plaintext: all solved LP English. Keys: licence texts (GPL-3, Apache, MPL) transliterated; also LP English itself
at a far offset. Modes c = p + k, c = p - k, c = k - p, and atbash variants."""
import sys,re; sys.path.insert(0,'/home/claude/cicada5/explore'); sys.path.insert(0,'/home/claude/cicada5')
from common import *
from gp import _eng_to_idx
P=np.concatenate([s["p"] for s in all_sections() if s["solved"]]); n=len(P)
def eng(f): 
    t=open("/usr/share/common-licenses/"+f).read(); return np.array([x for w in re.findall(r"[A-Za-z]+",t) for x in _eng_to_idx(w)])
def ioc(v): h=np.bincount(v,minlength=29); return (h*(h-1)).sum()/(len(v)*(len(v)-1)/29)
def sig(c):
    d=np.diff(c)%29; return ioc(c),(c[1:]==c[:-1]).mean(),ioc(d)
U=np.concatenate([s["c"] for s in all_sections() if not s["solved"]])
print("LP2 unsolved      IoC %.3f doubles %.4f diffIoC %.3f"%sig(U))
print("random key        IoC %.3f doubles %.4f diffIoC %.3f"%sig((P+np.random.default_rng(1).integers(0,29,n))%29))
KEYS={"GPL-3":eng("GPL-3"),"Apache":eng("Apache-2.0"),"MPL":eng("MPL-2.0"),"LP-English(self,offset)":np.roll(P,1400)}
for nm,K in KEYS.items():
    K=K[:n]
    for mode,c in (("p+k",P+K),("p-k",P-K),("k-p",K-P)):
        print(f"{nm:24s} {mode}: IoC %.3f doubles %.4f diffIoC %.3f"%sig(c%29))
dp=np.diff(P)%29; pd=np.bincount(dp,minlength=29)/len(dp)
print("analytic sum_v P(dp=v)P(dp=-v) for English (p+k mode) = %.4f ; sum_v P(dp=v)^2 (p-k mode) = %.4f"%(sum(pd[v]*pd[(-v)%29] for v in range(29)),(pd**2).sum()))
