RUNES="ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ"
LAT=["F","U","TH","O","R","C","G","W","H","N","I","J","EO","P","X","S","T","B","E","M","L","NG","OE","D","A","AE","Y","IA","EA"]
PR=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109]
IDX={r:i for i,r in enumerate(RUNES)}
def load(path="/home/user/cic/lp.txt"):
    lines=open(path,encoding="utf-8").read().split("\n")[9:]
    t="\n".join(lines)
    segs=t.split("$")
    out=[]
    for s in segs:
        pages=s.split("%")
        out.append({"raw":s,"runes":[IDX[c] for c in s if c in IDX],"pages":[[IDX[c] for c in p if c in IDX] for p in pages]})
    return out
