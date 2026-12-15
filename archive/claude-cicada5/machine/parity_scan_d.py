"""SAME SCAN ON KEY-LEVEL DIFFERENCES d_i=c_i-c_{i-1} (report's form): page parity contrast of (d_i - d_{i-L}) mod 29 == s: odd-vs-even page contrast of P[(c_i - c_{i-L}) mod 29 == s]
for ALL lags 1..40 and shifts 0..28 (within pages). Where does (11, 15) rank? Also a page-label permutation null
for the max contrast (pages keep their runes; parity labels shuffled among pages)."""
import sys, numpy as np
sys.path.insert(0,'/home/claude/cicada5/ledger'); from lp import lp2_pages
P=lp2_pages(); pages=[(p,np.asarray(P[p]['runes'])) for p in sorted(P) if isinstance(p,int) and p<56 and len(P[p]['runes'])>45]
LAGS=range(1,41)
H=np.zeros((len(pages),40,29)); N=np.zeros((len(pages),40))
for k,(p,x0) in enumerate(pages):
    x=(x0[1:]-x0[:-1])%29
    for L in LAGS:
        d=(x[L:]-x[:-L])%29; H[k,L-1]=np.bincount(d,minlength=29); N[k,L-1]=len(d)
par=np.array([p%2 for p,_ in pages])
def contrast(par):
    ho=H[par==1].sum(0); no=N[par==1].sum(0)[:,None]; he=H[par==0].sum(0); ne=N[par==0].sum(0)[:,None]
    pp=(ho+he)/(no+ne); se=np.sqrt(pp*(1-pp)*(1/no+1/ne)); return (ho/no-he/ne)/se
Z=contrast(par)
print('pages',len(pages),'| (11,15) z = %.2f, rank %d of %d (by |z|)'%(Z[10,15],(np.abs(Z)>abs(Z[10,15])).sum()+1,Z.size))
o=np.argsort(-np.abs(Z).ravel())[:8]
for i in o: L,s=np.unravel_index(i,Z.shape); print('  lag %2d shift %2d z %+.2f'%(L+1,s,Z[L,s]))
rng=np.random.default_rng(11); mx=[np.abs(contrast(rng.permutation(par))).max() for _ in range(2000)]
print('max |z| over all 1,160 cells: observed %.2f ; label-permutation null: median %.2f, 95%% %.2f, P(null>=obs)=%.4f'%(np.abs(Z).max(),np.median(mx),np.quantile(mx,.95),(np.array(mx)>=np.abs(Z).max()).mean()))
