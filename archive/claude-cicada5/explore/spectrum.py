"""Fourier/period scan. For each section: coincidence rate r(lag)=P(c_i==c_{i+lag}) for lags 1..300
(= the autocorrelation of the one-hot rune signal, i.e. the summed power spectrum read in the lag domain).
A repeating key of period P raises r at P, 2P, 3P... Score each period P by the mean z of r at its multiples.
Positive controls: Welcome (period 8), Koan 2 (period 13)."""
from common import *
from scipy.stats import norm
for s in all_sections():
    c=s["c"]; n=len(c)
    if n<300: continue
    lags=np.arange(1,min(300,n//3)); r=np.array([(c[l:]==c[:-l]).mean() for l in lags]); N=np.array([n-l for l in lags])
    z=(r-1/29)/np.sqrt((1/29)*(28/29)/N)
    best=[]
    for P in range(2,60):
        m=[z[k*P-1] for k in range(1,len(lags)//P+1) if k*P-1<len(z)]
        if len(m)>=3: best.append((np.mean(m)*np.sqrt(len(m)),P))
    best.sort(reverse=True)
    tag="SOLVED " if s["solved"] else "unsolved"
    print(f"{tag} {s['name'][:24]:24s} n={n:5d} lag1 z={z[0]:+6.1f} | top periods: "+", ".join(f"P={P}(z={v:.1f})" for v,P in best[:3]))
