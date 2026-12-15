"""Independent scorer for the 2078 stream: no Viterbi. Direct decryption of each page's first 24 runes
(before any drift is likely), scored by English rune unigram+bigram log-likelihood, best of 4 conventions,
summed over 55 pages. Reference: 3000 random streams."""
import sys, numpy as np
sys.path.insert(0,'/home/claude/cicada5/explore'); from viterbi import bigram
from seed_battery import KL, all_sections
from gens import GENS
B=bigram(); N=24
pages=[np.asarray(pg if pi else s['c'])[:N] for s in all_sections() if not s['solved'] for pi,pg in enumerate(s['pages']) if len(pg)>=40]
def tot(K):
    out=np.zeros(len(K))
    for c in pages:
        best=np.full(len(K),-1e9)
        for sgn in (1,-1):
            for inv in (False,True):
                cc=(28-c) if inv else c; P=(cc[None,:]+sgn*K[:,:len(c)])%29
                best=np.maximum(best,B[P[:,:-1],P[:,1:]].sum(1))
        out+=best
    return out
k=GENS['sha512_bytes_be4'](2078,KL)[None,:]; R=np.random.default_rng(1).integers(0,29,(3000,KL))
a=tot(k)[0]; r=tot(R); print('2078: %.1f | random: mean %.1f sd %.1f | z=%.2f | rank %d/3001'%(a,r.mean(),r.std(),(a-r.mean())/r.std(),(r>a).sum()+1))
