"""Look-elsewhere calibration: replace the 2112 seeded streams by 2112 random streams, same targets subset."""
import numpy as np, sys
from seed_battery import *
rng=np.random.default_rng(7); null=rng.integers(0,29,(NNULL,KL)); fake=rng.integers(0,29,(2112,KL))
secs=[s for s in all_sections() if not s['solved']]
mx=[]
for s in secs[:6]:
    for z,nm,sign,inv in score(np.asarray(s['c']),fake,null): mx.append(z.max())
print('fake-candidate max z per run: mean %.2f, max %.2f over %d runs'%(np.mean(mx),max(mx),len(mx)))
