"""Are LP2 pages drawn from ONE F-rate, or a mixture of two regimes (e.g. 'F only from plaintext F' ~1.6% vs
'mod-29 cipher + interrupts' ~4.5%)? Overdispersion test + 1- vs 2-component binomial mixture (EM),
likelihood ratio calibrated by parametric bootstrap from the 1-component fit."""
import sys; sys.path.insert(0,'/home/claude/cicada5/ledger'); from lp import *
from scipy.stats import binom, chi2
P=lp2_pages(); n=np.array([len(P[i]["runes"]) for i in range(56) if len(P[i]["runes"])>=40]); f=np.array([int((P[i]["runes"]==0).sum()) for i in range(56) if len(P[i]["runes"])>=40])
def fit(f,n,it=300):
    p=f.sum()/n.sum(); ll1=binom.logpmf(f,n,p).sum()
    w,a,b=0.3,0.018,0.045
    for _ in range(it):
        la=w*binom.pmf(f,n,a); lb=(1-w)*binom.pmf(f,n,b); r=la/(la+lb)
        w=r.mean(); a=(r*f).sum()/(r*n).sum(); b=((1-r)*f).sum()/((1-r)*n).sum()
    ll2=np.log(w*binom.pmf(f,n,a)+(1-w)*binom.pmf(f,n,b)).sum(); return ll1,ll2,(w,a,b),r,p
ll1,ll2,par,r,p=fit(f,n)
X=(((f-n*p)**2)/(n*p*(1-p))).sum(); print("pages %d, pooled F-rate %.4f; dispersion chi2 %.1f df %d p=%.4f"%(len(n),p,X,len(n)-1,chi2.sf(X,len(n)-1)))
print("2-regime fit: share %.2f at rate %.4f, %.2f at rate %.4f; LR = %.2f"%(par[0],par[1],1-par[0],par[2],2*(ll2-ll1)))
rng=np.random.default_rng(0); null=[]
for _ in range(300):
    fs=rng.binomial(n,p); a,b,_,_,_=fit(fs,n,150); null.append(2*(b-a))
print("bootstrap P(LR >= observed) = %.3f"%(np.array(null)>=2*(ll2-ll1)).mean())
low=[i for i,(rr) in zip([i for i in range(56) if len(P[i]['runes'])>=40],r) if rr>0.5]; print("pages assigned to the low-F regime:",low)
