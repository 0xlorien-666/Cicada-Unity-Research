"""Rule out (or not) an English running key, section by section, using IoC alone.
For each unsolved section: observed IoC vs (a) random-key null and (b) English-running-key null
(LP English plaintext + licence-text key, random offsets, same length). Reports both percentiles."""
import sys,re; sys.path.insert(0,'/home/claude/cicada5/explore'); sys.path.insert(0,'/home/claude/cicada5')
from common import *
from gp import _eng_to_idx
rng=np.random.default_rng(2)
P=np.concatenate([s["p"] for s in all_sections() if s["solved"]])
K=np.concatenate([np.array([x for w in re.findall(r"[A-Za-z]+",open("/usr/share/common-licenses/"+f).read()) for x in _eng_to_idx(w)]) for f in ("GPL-3","Apache-2.0","MPL-2.0","GFDL-1.3","LGPL-3")])
def ioc(v): h=np.bincount(v,minlength=29); return (h*(h-1)).sum()/(len(v)*(len(v)-1)/29)
Pl=np.tile(P,6)
print(f"{'section':22s}  n    IoC   | random-key null mean±sd | English running-key null mean±sd | z vs running-key")
secs=[s for s in all_sections() if not s["solved"]]+[dict(name="ALL UNSOLVED",c=np.concatenate([s['c'] for s in all_sections() if not s['solved']]))]
for s in secs:
    c=s["c"]; n=len(c); o=ioc(c)
    r=[ioc(rng.integers(0,29,n)) for _ in range(300)]
    e=[]
    for _ in range(300):
        a=rng.integers(0,len(Pl)-n); b=rng.integers(0,len(K)-n); sgn=rng.choice([1,-1])
        e.append(ioc((Pl[a:a+n]+sgn*K[b:b+n])%29))
    print(f"{s['name'][:22]:22s} {n:5d} {o:.3f} | {np.mean(r):.3f}±{np.std(r):.3f} | {np.mean(e):.3f}±{np.std(e):.3f} | {(o-np.mean(e))/np.std(e):+.1f}")
