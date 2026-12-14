"""Run every keystream x every decrypt mode x every unsolved unit (restart per unit) and on
the concatenated unsolved text (continuous key). Log anything with best-45-window > THRESH."""
import numpy as np, json, sys
from gp import *; from fast import qs; from units import units; from streams import all_streams
THRESH=-6.0
U=units(); S=all_streams()
modes={"c-k":lambda c,k:c-k,"c+k":lambda c,k:c+k,"inv(c)-k":lambda c,k:28-c-k,"inv(c)+k":lambda c,k:28-c+k}
hits=[];best=(-99,None)
names=list(S); K=np.array([S[n] for n in names])
def run(label,c):
    global best
    c=np.array(c); n=len(c); k=K[:,:n]
    for m,f in modes.items():
        full,win=qs(f(c[None,:],k))
        i=int(win.argmax())
        if win[i]>best[0]: best=(float(win[i]),(label,names[i],m,float(full[i])))
        for j in np.where(win>THRESH)[0]: hits.append((label,names[j],m,float(full[j]),float(win[j])))
for lab,c in U: run(lab,c)
cat=[x for _,c in U for x in c]; run("ALL-continuous",cat[:3400])
print("streams:",len(names),"units:",len(U),"best:",best); print("hits >",THRESH,":",len(hits))
for h in sorted(hits,key=lambda h:-h[4])[:15]: print(h)
json.dump({"best":best,"hits":hits},open("out_battery.json","w"))
