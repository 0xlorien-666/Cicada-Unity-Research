"""Re-run ALL key-stream families through the interrupt-aware decoder (fixes the blind spot of earlier batteries,
which lost sync at the first interrupt). Families: 890 battery streams (linear, 5-themed, primes/totients, fib,
constants) + 25 arithmetic-function streams. Units: every unsolved section (first 600 runes) and every page
(restart). Controls: p56 ('An End', phi(primes), real interrupts) and Welcome (DIVINITY) must score top."""
from common import *
import io,contextlib
with contextlib.redirect_stdout(io.StringIO()):
    from streams import all_streams
    from arith_streams import ST as AST
from viterbi import decode
L=640
SS=all_streams(); fam={**{k:np.array(v[:L]) for k,v in SS.items()},**{"AR "+k:np.pad(v[:L],(0,max(0,L-len(v)))) for k,v in AST.items()}}
names=list(fam); K=np.array([fam[n][:L] for n in names])
WEL=np.array([23,10,1,10,9,10,16,26]*80)[:L]; names2=names+["DIVINITY"]; K2=np.vstack([K,WEL])
def run(c,lab):
    c=c[:600]; out=[]
    for sign in (-1,1):
        for inv in (False,True):
            sc=decode(c,K2,sign,inv); 
            for i in np.argsort(-sc)[:2]: out.append((float(sc[i]),names2[i],sign,inv))
    out.sort(reverse=True); return out
SECS=all_sections()
for nm in ("016_an_end","001_welcome"):
    s=[x for x in SECS if x["name"]==nm][0]; r=run(s["c"],nm); print("CONTROL",nm,r[:2])
units=[]
for s in SECS:
    if s["solved"]: continue
    units.append((s["name"],s["c"])); units+= [(f"{s['name']} p{i}",pg) for i,pg in enumerate(s["pages"]) if len(pg)>=60]
allres=[]
for u,c in units:
    r=run(c,u); allres.append((r[0][0],u,r[0][1:]))
allres.sort(reverse=True)
print("UNSOLVED units",len(units),"streams",len(names2),"x 4 modes. Top 8:")
for a in allres[:8]: print("  %.3f"%a[0],a[1],a[2])
print("random-stream reference (from viterbi.py control): max of 200 random = -4.97; true decrypt ~ -2.8")
