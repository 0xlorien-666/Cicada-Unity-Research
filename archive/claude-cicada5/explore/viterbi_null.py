"""Look-elsewhere control for viterbi_battery: best score over the whole family on SHUFFLED versions of the two
top units (same length, same runes)."""
import io,contextlib,numpy as np
with contextlib.redirect_stdout(io.StringIO()):
    import viterbi_battery as vb
rng=np.random.default_rng(7)
for u,c in vb.units:
    if u not in ("014_spiral_branches p9","015_hollow p1"): continue
    null=[vb.run(rng.permutation(c),u)[0][0] for _ in range(15)]
    print(f"{u}: n={len(c)} observed {vb.run(c,u)[0][0]:.3f} | shuffled best: mean {np.mean(null):.3f} max {np.max(null):.3f}")
