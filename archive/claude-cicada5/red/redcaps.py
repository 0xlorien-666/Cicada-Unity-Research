"""Find every oversized red rune (drop cap) on all Liber Primus page images (LP1 section images + LP2 pages 0-57),
identify each by template matching against the verified glyph templates, and check the ChatGPT-map claims:
25 drop caps, prime sum 1440, zero-based index sum 384 (= phi(1440)), one-based 409 (= 0x409 = 1033).
Identification is cross-checked against the transcription where the cap is the first rune of its page text."""
import glob, json, csv, re, numpy as np, sys, os
from PIL import Image; from scipy import ndimage
sys.path.insert(0,'/home/claude/cicada5/ledger'); from lp import LAT, GP, idx, sections
ROOT="/home/claude/up/tools/cicada_tools-main/liber_primus/"
# templates from verified LP2 boxes
good={tuple(x) for x in json.load(open("/home/claude/cicada5/geom/good_lines.json"))}
R=[{k:int(v) for k,v in r.items()} for r in csv.DictReader(open("/home/claude/cicada5/geom/glyph_map.csv")) if (int(r["page"]),int(r["line"])) in good]
R=[r for r in R if r["y1"]-r["y0"]<=170]; cache={}; T=np.zeros((29,32*20)); cnt=np.zeros(29)
for r in R[::3]:
    n=r["page"]
    if n not in cache: cache[n]=Image.open(glob.glob(ROOT+f"*/{n}.jpg")[0]).convert('L')
    g=np.asarray(cache[n].crop((r["x0"],r["y0"],r["x1"],r["y1"])).resize((20,32)))<128; T[r["rune"]]+=g.ravel(); cnt[r["rune"]]+=1
T/=cnt[:,None]
# image list in book order
imgs=[]
for d in sections():
    for p in d["pages"]:
        f=p.get("image") or p.get("filename")
        path=os.path.join(ROOT,d["_name"],f) if f else (glob.glob(ROOT+f"{d['_name']}/{p['number']}.jpg") or [None])[0]
        if path and os.path.exists(path): imgs.append((d["_name"],p.get("number"),path,p["text"]))
caps=[]
for sec,num,path,text in imgs:
    a=np.asarray(Image.open(path).convert('RGB')).astype(int); red=(a[:,:,0]>150)&(a[:,:,1]<110)&(a[:,:,2]<110)
    lab,k=ndimage.label(ndimage.binary_closing(red,iterations=3))
    for i,s in enumerate(ndimage.find_objects(lab)):
        h=s[0].stop-s[0].start; w=s[1].stop-s[1].start
        if h>=200 and w>=60 and (lab[s]==i+1).sum()>4000:
            g=np.asarray(Image.fromarray((red[s]*255).astype(np.uint8)).resize((20,32)))>127
            d2=((T-g.ravel()[None])**2).sum(1); k1,k2=np.argsort(d2)[:2]
            caps.append(dict(section=sec,page=num,img=os.path.basename(path),y=s[0].start,x=s[1].start,h=h,rune=int(k1),margin=float(d2[k2]-d2[k1]),first=LAT[idx(text)[0]] if len(idx(text)) else "-"))
caps.sort(key=lambda c:(imgs.index(next(i for i in imgs if os.path.basename(i[2])==c["img"] and i[0]==c["section"])),c["y"],c["x"]))
for c in caps: print(f"{c['section'][:22]:22s} {str(c['page']):>4s} {c['img'][:24]:24s} y={c['y']:4d} h={c['h']:3d} -> {LAT[c['rune']]:3s} (margin {c['margin']:.0f}; page text starts with {c['first']})")
idxs=[c["rune"] for c in caps]
print("\nDROP CAPS FOUND:",len(caps)," | prime-value sum:",int(sum(GP[i] for i in idxs))," | zero-based index sum:",sum(idxs)," | one-based:",sum(idxs)+len(idxs))
json.dump(caps,open("redcaps.json","w"),indent=1)
