"""Overlay verified rune boxes (green) on page scans so art/text relations can be inspected; art = remaining ink."""
import csv,json,glob,sys
from PIL import Image,ImageDraw
ROOT="/home/claude/up/tools/cicada_tools-main/liber_primus/"
good={tuple(x) for x in json.load(open("/home/claude/cicada5/geom/good_lines.json"))}
R=[{k:int(v) for k,v in r.items()} for r in csv.DictReader(open("/home/claude/cicada5/geom/glyph_map.csv"))]
pages=[int(a) for a in sys.argv[1:]]; tiles=[]
for n in pages:
    im=Image.open(glob.glob(ROOT+f"*/{n}.jpg")[0]).convert('RGB'); d=ImageDraw.Draw(im)
    for r in R:
        if r["page"]==n: d.rectangle([r["x0"],r["y0"],r["x1"],r["y1"]],outline=(0,200,0) if (n,r["line"]) in good else (255,150,0),width=4)
    im.thumbnail((600,900)); tiles.append(im)
S=Image.new('RGB',(600*len(tiles),900),'white')
for i,t in enumerate(tiles): S.paste(t,(600*i,0))
S.save("overlay_"+"_".join(map(str,pages))+".png")
