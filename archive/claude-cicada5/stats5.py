"""Is '5' visible in the ciphertext structure at all? Tests: coincidence rate at lags 1..30,
column IoC for periods 2..30, distribution of first differences (c_i - c_{i-lag})."""
import numpy as np, collections
from units import units; from gp import ioc
U=units(); cat=np.concatenate([np.array(c) for _,c in U]); n=len(cat)
print("runes",n)
print("coincidence rate at lag (expect 1/29=0.0345):")
for lag in range(1,31):
    r=(cat[lag:]==cat[:-lag]).mean(); print(f" lag{lag:2d} {r:.4f}{'  <-- ' if abs(r-1/29)>0.006 else ''}")
print("mean column IoC per period (English ~1.7-1.9, random 1.0):")
for per in range(2,31):
    vals=[ioc(list(cat[o::per])) for o in range(per)]; print(f" p{per:2d} {np.mean(vals):.3f}")
d=(cat[1:]-cat[:-1])%29; c=collections.Counter(d)
print("first-difference histogram (0..28):",[c[i] for i in range(29)])
print("IoC of first differences:",round(ioc(list(d)),3))
