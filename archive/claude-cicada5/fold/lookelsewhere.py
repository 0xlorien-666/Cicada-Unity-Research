"""How special is '341 XOR 312 = 109, diff 29'? Count all corresponding-cell pairs with notable XOR/diff."""
import sys; sys.path.insert(0,'..'); from gp import PRIMES
from verify_claims import sq1,sq2
hits=[]
for i in range(5):
    for j in range(5):
        a,b=sq1[i][j],sq2[i][j]
        for nm,v in (("xor",a^b),("|diff|",abs(a-b)),("sum",a+b)):
            if v in PRIMES or v in (29,3301,1033): hits.append((i,j,a,b,nm,v))
print(len(hits),"notable among",25*3,"tests (", len(set((h[0],h[1]) for h in hits)),"cells)"); [print(h) for h in hits]
