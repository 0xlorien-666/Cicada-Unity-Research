"""Global look-elsewhere null for selfkey_window: run the SAME full search (9 sections x LP2/LP1 key x 2 signs)
with every section shuffled, 20 times; record the overall maximum window score each time.
Observed overall maximum on the real text: 17.7 (Spiral branches vs its own text, lag 202)."""
import io,contextlib,numpy as np
with contextlib.redirect_stdout(io.StringIO()):
    import selfkey_window as sw
rng=np.random.default_rng(42); out=[]
for r in range(20):
    m=-1e9
    for s in sw.SECS:
        if s["solved"]: continue
        U=rng.permutation(s["c"])
        for Xs in (sw.U2,sw.L1c):
            for sg in (1,-1): m=max(m,sw.best_window(U,Xs,sg)[0])
    out.append(m); print(f"null run {r}: global max {m:.1f}",flush=True)
out=np.array(out); print("GLOBAL NULL: mean %.1f max %.1f; P(null >= 17.7) = %.2f"%(out.mean(),out.max(),(out>=17.7).mean()))
