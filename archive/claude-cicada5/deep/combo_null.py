"""Look-elsewhere control for battery4_combo: best score over all 10,144 two-layer keys on SHUFFLED Sign-post-cross."""
import io,contextlib,numpy as np
with contextlib.redirect_stdout(io.StringIO()):
    import battery4_combo as b
rng=np.random.default_rng(1)
s=[x for x in b.SECS if x["name"].startswith("007")][0]
print("shuffled cross best:",[round(b.best(rng.permutation(s["c"]))[0],3) for _ in range(2)])
