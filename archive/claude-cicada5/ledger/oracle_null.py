"""Look-elsewhere control for prime_oracle: the family MAX on shuffled ciphertext (same sentence lengths)."""
import numpy as np, io, contextlib
with contextlib.redirect_stdout(io.StringIO()):
    from prime_oracle import *
rng=np.random.default_rng(5)
for d in S:
    if d["_name"] not in ("011_mayfly","013_cuneiform","009_branches"): continue
    c=np.concatenate([idx(p["text"]) for p in d["pages"]]); lab=units(d,"sentence")
    obs=count(family(c)[0],lab)[0].max()
    null=np.array([count(family(rng.permutation(c))[0],lab)[0].max() for _ in range(40)])
    print(f"{d['_name']:16s} observed family max {obs} | shuffled max: mean {null.mean():.1f}, range {null.min()}-{null.max()}, P(null>=obs)={(null>=obs).mean():.2f}")
