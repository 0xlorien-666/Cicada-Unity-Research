"""Follow-up: byte self-coincidence of wisdom at lag 341 (341 is the SHADOWS entry of the 1033 magic square).
Exact counts at 341 and its multiples, binomial p, and a look-elsewhere null (max over lags 1..1600 on shuffled bytes)."""
import numpy as np
from scipy.stats import binom
W=np.frombuffer(open('/home/claude/dl/iso2013/initrd/tmp/wisdom','rb').read(),np.uint8); n=len(W)
for l in (341,682,1023,1364,1705,2046,170,113):
    k=int((W[l:]==W[:-l]).sum()); N=n-l; print(f"lag {l:4d}: {k:3d}/{N} matches (expected {N/256:.1f}), P(>=)={binom.sf(k-1,N,1/256):.2e}")
lags=range(1,1601)
obs=max(((W[l:]==W[:-l]).sum()-(n-l)/256)/np.sqrt((n-l)/256) for l in lags)
rng=np.random.default_rng(0); null=[]
for _ in range(500):
    V=rng.permutation(W); null.append(max(((V[l:]==V[:-l]).sum()-(n-l)/256)/np.sqrt((n-l)/256) for l in lags))
print("max z over lags 1..1600: observed %.2f ; shuffled null mean %.2f, P(null>=obs)=%.3f"%(obs,np.mean(null),(np.array(null)>=obs).mean()))
# byte histogram uniformity
from scipy.stats import chisquare
print("byte histogram chi2 p=%.3f"%chisquare(np.bincount(W,minlength=256)).pvalue)
