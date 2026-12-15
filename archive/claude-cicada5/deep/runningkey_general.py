"""How general is the running-key exclusion? IoC of (sigma1(p) +/- sigma2(k)) for random letter substitutions
sigma1, sigma2 (covers keyed alphabets / Trithemius tables built from a keyword), and plaintext AUTOKEY
c_i = p_i + p_{i-L} for lags L=1..20 (key = the message itself)."""
import sys,re; sys.path.insert(0,'/home/claude/cicada5/explore'); sys.path.insert(0,'/home/claude/cicada5')
from common import *
from gp import _eng_to_idx
rng=np.random.default_rng(4)
P=np.tile(np.concatenate([s["p"] for s in all_sections() if s["solved"]]),5)
K=np.array([x for w in re.findall(r"[A-Za-z]+",open("/usr/share/common-licenses/GPL-3").read()) for x in _eng_to_idx(w)])
def ioc(v): h=np.bincount(v,minlength=29); return (h*(h-1)).sum()/(len(v)*(len(v)-1)/29)
n=min(len(P),len(K),12956)
v=[ioc((rng.permutation(29)[P[:n]]+rng.choice([1,-1])*rng.permutation(29)[K[:n]])%29) for _ in range(300)]
print("running key with random substitutions on both streams: IoC mean %.3f, min %.3f  (LP2 unsolved: 1.000)"%(np.mean(v),np.min(v)))
a=[ioc((P[L:L+n]+s*P[:n])%29) for L in range(1,21) for s in (1,-1)]
print("plaintext autokey lags 1-20 (+/-): IoC min %.3f mean %.3f"%(min(a),np.mean(a)))
