"""The ~86 surviving doubles: are they spread like a probabilistic rule (uniform), or tied to something
(sections, F neighbours, line/page/sentence position, GP value)? Heterogeneity chi-square across sections,
and enrichment tests for local context vs all adjacent pairs."""
import sys; sys.path.insert(0,'/home/claude/cicada5/explore'); sys.path.insert(0,'/home/claude/cicada5')
from common import *
from scipy.stats import chi2, binomtest
secs=[s for s in all_sections() if not s["solved"]]
k=[];n=[]
for s in secs:
    c=s["c"]; k.append(int((c[1:]==c[:-1]).sum())); n.append(len(c)-1)
k=np.array(k);n=np.array(n); p=k.sum()/n.sum(); E=n*p
X=((k-E)**2/(E*(1-p))).sum(); print("per-section doubles:",dict(zip([s['name'][4:12] for s in secs],k)),"pooled %.4f"%p)
print("heterogeneity chi2 = %.2f, df=%d, p=%.3f"%(X,len(k)-1,chi2.sf(X,len(k)-1)))
# context: position within page, neighbours
C=np.concatenate([s["c"] for s in secs]); D=np.where(C[1:]==C[:-1])[0]   # double at (i,i+1)
pairs=np.arange(len(C)-1)
def frac(mask_pairs): return mask_pairs[D].mean(), mask_pairs.mean()
nearF=np.zeros(len(C)-1,bool); F=np.where(C==0)[0]
for f in F:
    for j in (f-2,f-1,f+1):
        if 0<=j<len(nearF): nearF[j]=True
a,b=frac(nearF); print(f"doubles with an F just before/after: {a:.3f} vs all pairs {b:.3f}  (binom p={binomtest(int(a*len(D)),len(D),b).pvalue:.3f})")
# triples / runs and lag-2 around doubles
print("runs of 3 identical:",int(((C[2:]==C[1:-1])&(C[1:-1]==C[:-2])).sum()))
# what comes right after a double: is c[i+2]==c[i] (would be a triple) rate
# value of doubled rune GP: small vs large primes
v=C[D]; print("doubled rune index mean %.1f (uniform 14.0), share in lower half (0-13): %.2f"%(v.mean(),(v<14).mean()))
# spacing between doubles: are they clustered?
g=np.diff(D); print("gaps between doubles: mean %.0f, median %.0f, min %d; expected mean %.0f; share of gaps <30: %.2f (geometric expectation %.2f)"%(
  g.mean(),np.median(g),g.min(),len(C)/len(D),(g<30).mean(),1-(1-len(D)/len(C))**29))
