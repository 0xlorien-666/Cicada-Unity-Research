"""Does the artwork mark the cipher method? LP1 positive-control check, then LP2 fingerprints per art group.
LP1 pages in book order (15 images, cicada_tools assignment), with art frame read from the scans by eye
(see lp1_sections.jpg) and the cipher method from the solved transformer settings."""
import sys; sys.path.insert(0,'/home/claude/cicada5/explore'); sys.path.insert(0,'/home/claude/cicada5')
from common import *
from math import comb
from scipy.stats import chi2
pages=[("vine border","Atbash"),("tree-roots frame","Vigenere DIVINITY"),("tree-roots frame","Vigenere DIVINITY"),
 ("blank + cicada + square","plain"),("bearded-figure tablet","Atbash+3"),("bearded-figure tablet","Atbash+3"),("bearded-figure tablet","Atbash+3"),
 ("bearded-figure tablet","Atbash+3 (new heading after cicada, same method)"),("robed women","plain"),("robed women","plain"),("robed women","plain"),
 ("robed women","plain (new heading after cicada, same method)"),("lying corpse","Vigenere CIRCUMFERENCE"),("lying corpse","Vigenere CIRCUMFERENCE"),("lying corpse","plain")]
art=[a for a,_ in pages]; meth=[m.split(" (")[0] for _,m in pages]
fb={i for i in range(14) if art[i]!=art[i+1]}; mb={i for i in range(14) if meth[i]!=meth[i+1]}
print("LP1 art-frame boundaries:",sorted(i+1 for i in fb)," method boundaries:",sorted(i+1 for i in mb))
print(f"frame boundaries that are also method changes: {len(fb&mb)}/{len(fb)}; method changes with a frame change: {len(fb&mb)}/{len(mb)}")
k=len(fb); print("chance that all %d frame boundaries land on the %d method boundaries (of 14 page breaks): %.4f"%(k,len(mb),comb(len(mb),k)/comb(14,k)))
print("\nLP1 ciphertext doubles by method (shows methods leave different fingerprints):")
for s in all_sections():
    if s["solved"] and len(s["c"])>80: print(f"  {s['name'][:24]:24s} doubles {(s['c'][1:]==s['c'][:-1]).mean():.4f}  F-rate {(s['c']==0).mean():.3f}")
print("\nLP2 art groups fingerprint:")
secs=[s for s in all_sections() if not s["solved"]]
F=np.array([(s["c"]==0).sum() for s in secs]); N=np.array([len(s["c"]) for s in secs]); p=F.sum()/N.sum()
for s,f,n in zip(secs,F,N):
    c=s["c"]; h=np.bincount(c,minlength=29); i=(h*(h-1)).sum()/(n*(n-1)/29)
    print(f"  {s['name'][:22]:22s} n={n:5d} IoC {i:.3f} doubles {(c[1:]==c[:-1]).mean():.4f} F-rate {f/n:.4f}")
X=((F-N*p)**2/(N*p*(1-p))).sum(); print("F-rate heterogeneity across LP2 groups: chi2 %.1f df %d p=%.3f (pooled F-rate %.4f; uniform expectation 1/29=%.4f)"%(X,len(F)-1,chi2.sf(X,len(F)-1),p,1/29))
