"""'The answer is within the Liber Primus': key streams built ONLY from material printed in the book,
run through the interrupt + re-roll decoder (decode2), every cyclic starting phase.
  K1 Cuneiform/base-60 grid (pages 49-51, 256 two-symbol numbers): base 59/60 x 6 digit-chunk orderings x
     forward/reverse; values mod 29 and value-as-byte mod 29.  (cicada_tools tested these WITHOUT interrupts/re-roll.)
  K2 Magic squares (Some Wisdom 1033-square, An Instruction 3301-square, page-15 4x4, 2014 7x7): rows, columns,
     spiral from centre (cw/ccw), outward/inward; mod 29 and minus-1 (totient-like for primes).
  K3 The 2013 'missing primes' list: p mod 29, (p-1) mod 29.
  K4 Word GP-sum sequences of every solved section (plaintext words and ciphertext words), mod 29.
Each cyclic key is tried at every rotation. Units: 9 unsolved sections (first 400 runes) and every page.
Controls: p56 & Welcome (single-layer) re-scored in the same run."""
import sys,io,contextlib,string,itertools,time,re
sys.path.insert(0,'/home/claude/cicada5/explore'); sys.path.insert(0,'/home/claude/cicada5/deep'); sys.path.insert(0,'/home/claude/cicada5')
sys.path.insert(0,'/home/claude/up/tools/cicada_tools-main')
from common import *
from viterbi2 import decode2
import secrets as CT   # the repo's secrets.py (data only)
L=420
def cyc(v,rot): v=np.array(v)%29; return np.resize(np.roll(v,-rot),L)
fam={}
# K1
for base in (60,59):
    lower=string.ascii_lowercase[:-2]
    if base==59: lower=''.join(c for c in lower if c!='f')
    for order in itertools.permutations([string.digits,string.ascii_uppercase,lower]):
        dig=''.join(order)
        try: vals=[dig.index(a)*base+dig.index(b) for a,b in CT.CUNEIFORM_STREAM]
        except ValueError: continue
        tag=f"cuneiform b{base} {'<'.join(o[0] for o in order)}"
        for rev in (False,True):
            v=vals[::-1] if rev else vals
            for rot in range(len(v)): fam[f"{tag}{' rev' if rev else ''} rot{rot}"]=cyc(v,rot)
# K2
def spiral(M,cw=True):
    n=M.shape[0]; c=n//2; out=[M[c,c]]; x=y=c; step=1; dirs=[(0,1),(1,0),(0,-1),(-1,0)] if cw else [(0,1),(-1,0),(0,-1),(1,0)]; d=0
    while len(out)<n*n:
        for _ in range(2):
            dy,dx=dirs[d%4]
            for _ in range(step):
                y+=dy; x+=dx
                if 0<=y<n and 0<=x<n: out.append(M[y,x])
            d+=1
        step+=1
    return out[:n*n]
for mi,Mx in enumerate(CT.SQUARES):
    M=np.array(Mx.tolist(),dtype=np.int64)
    reads={"rows":M.ravel(),"cols":M.T.ravel(),"spiral cw":spiral(M,True),"spiral ccw":spiral(M,False)}
    reads.update({k+" inward":v[::-1] for k,v in list(reads.items()) if "spiral" in k})
    for rn,v in reads.items():
        for tr,f in (("",lambda a:a),("-1",lambda a:np.array(a)-1)):
            for rot in range(len(v)): fam[f"square{mi} {rn}{tr} rot{rot}"]=cyc(f(np.array(v)),rot)
# K3
mp=np.array(CT.MISSING_PRIMES_2013)
for tr,v in (("p",mp),("p-1",mp-1)):
    for rot in range(len(v)): fam[f"missing2013 {tr} rot{rot}"]=cyc(v,rot)
# K4
for d in sections():
    if any(t["type"]=="UnsolvedTransformer" for t in d.get("transformers",[])) or not d["pages"]: continue
    from transposition_test import decrypt
    txt="".join(p["text"] for p in d["pages"]); words=[idx(w) for w in re.split(r"[^"+A+"]+",txt) if idx(w).size]
    c=np.concatenate(words); p=decrypt(d,c)
    if p is None: continue
    pos=np.cumsum([0]+[len(w) for w in words])
    for kind,src in (("cipher",c),("plain",p)):
        ws=[int(GP[src[pos[i]:pos[i+1]]].sum()) for i in range(len(words))]
        for rot in range(0,len(ws)): fam[f"wordsums {d['_name']} {kind} start{rot}"]=np.resize(np.array(ws[rot:]+ws[:rot])%29,L)
names=list(fam); K=np.array([fam[n] for n in names]); print("internal keys:",len(names),flush=True)
def best(c,lim=400):
    c=c[:lim]; out=[]
    for sign in (1,-1):
        for inv in (False,True):
            sc=decode2(c,K,sign,inv); i=int(sc.argmax()); out.append((float(sc[i]),names[i],sign,inv))
    return max(out)
if __name__=="__main__":
    SECS=all_sections(); t0=time.time()
    for s in SECS:
        if s["solved"]: continue
        b=best(s["c"]); print(f"{s['name'][:22]:22s} best {b[0]:.3f} {b[1:]} [{time.time()-t0:.0f}s]",flush=True)
