"""Book-wide blind delay-line map under the differential prime form (R25 in Claude crosswalk numbering):
for each unsolved section, LLR of e_u = d_u - d_{u-L} - s (mod 29) under D(e) = sum_r R(r)R(r-e) (English prime-residue
difference law), all lags L = 2..60 (lag 1 excluded: doublet rule) x shifts s = 0..28, whole section, no frame.
Section statistic = max z over the 1,711 cells. Null = same statistic on 300 shuffles of the section's d-stream
(order destroyed, composition kept). Positive control = U15 Möbius (known lag 28 / shift 24)."""
import sys, numpy as np
for p in ['explore','','ledger']: sys.path.insert(0,'/home/claude/cicada5/'+p)
from common import all_sections
sys.path.insert(0,'/home/claude/cicada5/diffgp'); from verify_u15 import LLd
def cells(d):
    n=len(d); T=np.zeros((59,29))
    for L in range(2,61):
        a=(d[L:,None]-d[:-L,None]-np.arange(29)[None,:])%29; T[L-2]=LLd[a].sum(0)
    return T
def stat(d):
    T=cells(d); z=(T-T.mean())/T.std(); i=np.unravel_index(z.argmax(),z.shape); return z.max(),(i[0]+2,i[1])
rng=np.random.default_rng(3301)
print(f"{'section':24s} n    best(lag,shift)  z_max  null mean/95%/max  p")
for s in all_sections():
    if s['solved']: continue
    c=np.asarray(s['c']); d=(c[1:]-c[:-1])%29
    zm,arg=stat(d); nl=np.array([stat(rng.permutation(d))[0] for _ in range(300)])
    print(f"{s['name']:24s} {len(c):5d} {str(arg):16s} {zm:5.2f}  {nl.mean():.2f}/{np.quantile(nl,.95):.2f}/{nl.max():.2f}  {(nl>=zm).mean():.3f}",flush=True)
