"""Are RAW ciphertext sentence sums on unsolved LP2 prime more often than chance (parity-preserving null)?
If yes, the cipher might preserve sums; if no, raw-sum 'hits' like p13 A=1033 are expected coincidences."""
import io,contextlib,numpy as np
with contextlib.redirect_stdout(io.StringIO()):
    from prime_habit2 import *
o_t=0;n_t=0;m_t=0
for d in sections():
    if not any(t["type"]=="UnsolvedTransformer" for t in d.get("transformers",[])): continue
    c=np.concatenate([idx(p["text"]) for p in d["pages"]]); o,n,m,pv=ptest(c,units(d,"sentence"),2000)
    o_t+=o;n_t+=n;m_t+=m; print(f"{d['_name']:22s} raw sentence sums prime {o:2d}/{n:<3d} null {m:5.2f} p={pv:.3f}")
print(f"UNSOLVED TOTAL {o_t}/{n_t} expected {m_t:.1f} (ratio {o_t/m_t:.2f})")
