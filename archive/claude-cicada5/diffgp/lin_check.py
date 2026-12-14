"""Why do linear keys a*i+b score high under ddecode? Compare all 841 linear keys vs random rows vs
linear keys applied to SHUFFLED pages and to SYNTHETIC uniform ciphertext (no plaintext at all)."""
import sys, numpy as np
sys.path.insert(0,'/home/claude/cicada5'); sys.path.insert(0,'/home/claude/cicada5/explore')
from ddecode import ddecode
from common import all_sections
L=250; KL=320; u=np.arange(KL)
lin=np.array([(a*u+b)%29 for a in range(29) for b in range(29)])
NN=400; null=np.random.default_rng(29).integers(0,29,(NN,KL)); KK=np.vstack([lin,null])
tg=[np.asarray(pg if pi else s['c'])[:L] for s in all_sections() if not s['solved'] for pi,pg in enumerate(s['pages']) if len(pg)>=200][:12]
rng=np.random.default_rng(1)
def run(cs):
    Z=[]
    for cc in cs:
        zz=np.max([(lambda sc:(sc-sc[-NN:].mean())/sc[-NN:].std())(ddecode(cc,KK,sg)) for sg in (1,-1)],0); Z.append(zz)
    m=np.array(Z).mean(0); A=m[:841].reshape(29,29)
    return m, A
for lab,cs in [('real pages',tg),('shuffled pages',[rng.permutation(c) for c in tg]),('uniform random cipher',[rng.integers(0,29,L) for _ in tg])]:
    m,A=run(cs); print(f'{lab:22s} linear mean {m[:841].mean():.3f} max {m[:841].max():.3f} | random rows mean {m[841:].mean():.3f} max {m[841:].max():.3f} | mean by slope a=0: {A[0].mean():.2f}, a!=0: {A[1:].mean():.2f}')
