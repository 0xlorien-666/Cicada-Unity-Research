"""The five dots on pages 7, 23, 56 are one figure: 23 = 7 flipped top-to-bottom, 56 = 7 flipped left-to-right
(so 23 -> 56 is a 180-degree turn). Use exactly those flips to overlay the text of those pages
and score with IoC. Compare with the random-pair null from fold_test (95th pct 1.173)."""
import sys,itertools; sys.path.insert(0,'..')
from gp import ioc, to_lat; from load_pages import pages
from fold_test import orient, overlay
P=pages()
cases=[((7,23),(0,2)),((7,56),(0,1)),((23,56),(0,3))]
for (a,b),(oa,ob) in cases:
    for o2 in range(4):
        g=[orient(P[a]["lines"],0),orient(P[b]["lines"],o2)]
        for s in (1,-1):
            v=overlay(g,(1,s)); tag=" <= dot-flip" if o2==ob else ""
            print(a,b,"orient",o2,"sign",s,"n",len(v),"IoC %.3f"%ioc(v),tag)
