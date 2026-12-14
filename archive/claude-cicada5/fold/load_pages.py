"""Load LP2 pages by page number from the uploaded cicada_tools repo (section.json files)."""
import json,glob,os,sys; sys.path.insert(0,'..'); from gp import R2I
ROOT="/home/claude/up/tools/cicada_tools-main/liber_primus"
def pages():
    P={}
    for f in sorted(glob.glob(ROOT+"/*/section.json")):
        d=json.load(open(f))
        unsolved=any(t["type"]=="UnsolvedTransformer" for t in d.get("transformers",[]))
        for p in d["pages"]:
            if "number" in p:
                lines=[[R2I[c] for c in ln if c in R2I] for ln in p["text"].split("\n")]
                P[p["number"]]={"lines":[l for l in lines if l],"unsolved":unsolved,"section":os.path.basename(os.path.dirname(f))}
    return P
if __name__=="__main__":
    P=pages(); print(sorted(P)); print("unsolved:",[n for n in sorted(P) if P[n]["unsolved"]])
