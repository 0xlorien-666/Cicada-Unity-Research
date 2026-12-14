"""Per art group: which runes are over/under-used vs uniform (z-scores), and is the F deficit special?
Under 'uniform key + interrupts', cipher F >= 1/29 of runes; a deficit means the method treats F differently."""
import sys; sys.path.insert(0,'/home/claude/cicada5/explore'); sys.path.insert(0,'/home/claude/cicada5')
from common import *
from scipy.stats import chisquare, norm
for s in all_sections():
    if s["solved"]: continue
    c=s["c"]; n=len(c); h=np.bincount(c,minlength=29); e=n/29; z=(h-e)/np.sqrt(e*(28/29))
    flag=", ".join(f"{LAT[i]} {z[i]:+.1f}" for i in np.argsort(-np.abs(z))[:3])
    print(f"{s['name'][:22]:22s} chi2 p={chisquare(h).pvalue:.3f} | F z={z[0]:+.1f} | largest: {flag}")
U=np.concatenate([s["c"] for s in all_sections() if not s["solved"]]); h=np.bincount(U,minlength=29); e=len(U)/29; z=(h-e)/np.sqrt(e*28/29)
print("ALL LP2: chi2 p=%.3f; F z=%+.1f; runes with |z|>2: %s"%(chisquare(h).pvalue,z[0],[(LAT[i],round(z[i],1)) for i in range(29) if abs(z[i])>2]))
