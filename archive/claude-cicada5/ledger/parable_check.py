"""Recheck handoff s4: p57 clause lengths/GP sums vs 1595277641 = 1031*1229*1259. Also p56 phi(prime) control."""
from lp import *; import sympy
t=lp2_pages()[57]["text"]
body=t.split(">",1)[1]; head=t.split(">",1)[0]
print("heading runes",len(idx(head)),"sum",GP[idx(head)].sum())
cl=[c for c in re.split(r"\.",body) if len(idx(c))]
for c in cl: r=idx(c); print("clause len",len(r),"GP sum",GP[r].sum(),"prime?",sympy.isprime(int(GP[r].sum())))
print("body total",sum(GP[idx(c)].sum() for c in cl))
# p56 control: subtract phi(prime_k) for sequential primes, skipping one F (handoff: interrupt index 56)
P=lp2_pages()[56]; c=P["runes"]; print("p56 transformers:",P["tf"])
