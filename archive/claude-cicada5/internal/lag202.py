"""Follow-up on the one outlier from selfkey_window: Spiral-branches, c_i - c_{i-202}, window at 1594.
(1) How extreme is it among all lags 1..1500 in this section, vs the same scan on 30 shuffled copies?
(2) Does the English-likeness continue at neighbouring lags (drift from interrupts would move it to 201/203)?"""
import sys; sys.path.insert(0,'/home/claude/cicada5/explore'); sys.path.insert(0,'/home/claude/cicada5')
from common import *
SECS=all_sections(); U=[s for s in SECS if s["name"].startswith("014")][0]["c"]
ENG=np.concatenate([s["p"] for s in SECS if s["solved"]]); f=np.bincount(ENG,minlength=29)+1.0; lr=np.log(f/f.sum()*29)
def lagmax(V,lags=range(1,1500)):
    return np.array([np.convolve(lr[(V[L:]-V[:-L])%29],np.ones(40),'valid').max() for L in lags])
obs=lagmax(U); print("observed: lag-202 %.1f; all-lag max distribution mean %.1f sd %.1f; second best %.1f"%(obs[201],obs.mean(),obs.std(),np.sort(obs)[-2]))
rng=np.random.default_rng(0); nm=[lagmax(rng.permutation(U)).max() for _ in range(30)]
print("shuffled section, best over all lags: mean %.1f max %.1f -> P(null>=17.7) ~ %.2f"%(np.mean(nm),np.max(nm),(np.array(nm)>=obs[201]).mean()))
for L in range(198,207):
    w=np.convolve(lr[(U[L:]-U[:-L])%29],np.ones(40),'valid'); print(f"lag {L}: score near 1594: {w[1560:1640].max():.1f}, best anywhere {w.max():.1f}")
