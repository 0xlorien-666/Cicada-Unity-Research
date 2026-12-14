"""Independent loader (does not reuse the handoff code). Reads cicada_tools-main.zip section.json files.
Returns per-section: pages (number, raw text, rune indices), transformer config."""
import json, zipfile, re, numpy as np
ZIP="/mnt/user-data/uploads/cicada_tools-main.zip"
A="ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ"; GP=np.array([2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109])
LAT=["F","U","TH","O","R","C","G","W","H","N","I","J","EO","P","X","S","T","B","E","M","L","NG","OE","D","A","AE","Y","IA","EA"]
def idx(s): return np.array([A.index(ch) for ch in s if ch in A],dtype=int)
def lat(v): return "".join(LAT[i] for i in v)
def sections():
    z=zipfile.ZipFile(ZIP); out=[]
    for n in sorted(x for x in z.namelist() if x.endswith("section.json")):
        d=json.loads(z.read(n)); d["_name"]=n.split("/")[-2]; out.append(d)
    return out
def lp2_pages():
    P={}
    for d in sections():
        for p in d["pages"]:
            if "number" in p: P[p["number"]]=dict(text=p["text"],runes=idx(p["text"]),section=d["_name"],tf=d.get("transformers",[]))
    return P
