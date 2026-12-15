"""Split unsolved region into units at every delimiter (§ $ & %) so a key that restarts per page/paragraph gets a fair start."""
from gp import *
import re
def units():
    txt=open(SRC,encoding="utf-8").read().split("\n\n",1)[1]
    segs=txt.split("$")
    out=[]
    for si,seg in enumerate(segs):
        if si in (0,1,2,3,4,5,6,16,17): continue   # solved segments
        for ui,u in enumerate(re.split("[&%§]",seg)):
            r=[R2I[c] for c in u if c in R2I]
            if len(r)>=40: out.append((f"{si}.{ui}",r))
    return out
if __name__=="__main__":
    U=units(); print(len(U),"units, runes:",sum(len(r) for _,r in U))
    import statistics
    print("IoC per unit:",[round(ioc(r),2) for _,r in U][:20])
    print("doubles:",round(sum(doubles(r)*len(r) for _,r in U)/sum(len(r) for _,r in U),4),"expected",round(1/29,4))
