"""Offline checks of pinned community sources. Original Unity code.
Usage: python scripts/verify_community_sources.py RELIKD LIBRARY ARCHIVE
See REPOSITORY_NETWORK.md for revisions. No third-party code is executed.
"""
from pathlib import Path
from itertools import cycle
import sys
ABC="ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ"
RANGES=[(0,2),(3,7),(8,14),(15,22),(23,26),(27,32),(33,39),(40,53),(54,55),(56,56),(57,57)]
SPEC=[
("0_warning","atbash",[],[]),
("0_welcome","key",[23,10,1,10,9,10,16,26],[4,5,6,7,10,11,14,18,20,21,25]),
("0_wisdom","plain",[],[]),
("0_koan_1","shifted",[],[]),
("0_loss_of_divinity","plain",[],[]),
("jpg107-167","key",[0,10,4,0,1,19,0,18,4,18,9,0,18],[2,3]),
("jpg229","plain",[],[]),
("p56_an_end","prime",[],[4]),
("p57_parable","plain",[],[])]
def read(p): return p.read_text(encoding="utf-8")
def runes(s): return "".join(c for c in s if c in ABC)
def primes():
    seen=[]; n=2
    while True:
        if all(n%p for p in seen if p*p<=n):
            seen.append(n); yield n
        n+=1
def decode(s,method,key,skips):
    stream=cycle(key) if method=="key" else (p-1 for p in primes())
    f=0; out=[]
    for c in s:
        x=ABC.index(c)
        if method=="plain": y=x
        elif method=="atbash": y=28-x
        elif method=="shifted": y=(31-x)%29
        else:
            if x==0: f+=1
            y=x if x==0 and f in skips else (x-next(stream))%29
        out.append(ABC[y])
    return "".join(out)
def offsets(s,chars):
    n=0; out=set()
    for c in s:
        if c in ABC: n+=1
        elif c in chars: out.add(n)
    return out
def main(rel,lib,arc):
    raw=read(arc/"liber-primus/runes-text.txt").split("%")
    raw.insert(50,"")
    assert len(raw)==58
    l=read(lib/"cicada/liber_primus.txt").split("%")
    assert len(l)==73
    collected=[]
    for a,b in RANGES:
        name="p56_an_end" if a==56 else "p57_parable" if a==57 else f"p{a}-{b}"
        s="".join(raw[a:b+1]); t=read(rel/"pages"/(name+".txt"))
        z=runes(s)
        assert z==runes(t)==runes("".join(l[15+a:16+b])),name
        collected.append(z)
        print(name,len(z),"MATCH")
        for label,c,d in [("word","-","•"),("clause",".","⁘"),("ornament","&","⁜")]:
            x,y=offsets(s,c),offsets(t,d)
            print(label,"old_only",sorted(x-y),"new_only",sorted(y-x))
    assert sum(map(len,collected))==13136
    uns="".join(collected[:-2])
    assert len(uns)==12956 and sum(a==b for a,b in zip(uns,uns[1:]))==86
    total=0
    for name,method,key,skips in SPEC:
        s=runes(read(rel/"pages"/(name+".txt")))
        t=runes(read(rel/"pages"/("solved_"+name+".txt")))
        assert decode(s,method,key,skips)==t,name
        total+=len(s)
        print(name,len(s),"SOLVED CONTROL PASS")
    assert total==2979
    print("LP1 source lengths",sum(len(runes(read(rel/"pages"/(n+".txt")))) for n,_,_,_ in SPEC[:7]),len(runes("".join(l[:15]))))
if __name__=="__main__":
    if len(sys.argv)!=4: raise SystemExit(__doc__)
    main(*map(Path,sys.argv[1:]))
