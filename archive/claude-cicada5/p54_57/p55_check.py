"""p55's best (-3.774, prime asc from #2019): show the decrypt and compare with the same family's best on 6
shuffled copies of page 55 (same runes, same length)."""
import io,contextlib,numpy as np,sys
with contextlib.redirect_stdout(io.StringIO()):
    exec(open('hollow_totient.py').read().split("t0=time.time()")[0])
c=P[55]["runes"]; rng=np.random.default_rng(11)
null=[best(rng.permutation(c),1)[0][0] for _ in range(20)]
print("p55 observed -3.774 | shuffled-p55 best scores:",null)
k=K[names.index("prime asc from #2019")]; print("naive decrypt (c + k, no skips):",lat((c+k[:len(c)])%29))
