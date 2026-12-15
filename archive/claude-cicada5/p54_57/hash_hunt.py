"""Page 56 says a page 'hashes to' a 512-bit value. Check that value against every file and text we hold:
all Liber Primus page images and texts (runes, Latin), solved plaintexts, 2013 ISO files, wisdom/folly, 761.mp3,
the Parable; algorithms SHA-512, SHA3-512, BLAKE2b-512, Whirlpool (if available)."""
import hashlib, glob, os, sys, re
H="36367763ab73783c7af284446c59466b4cd653239a311cb7116d4618dee09a8425893dc7500b464fdaf1672d7bef5e891c6e2274568926a49fb4f45132c2a8b4"
algs=["sha512","sha3_512","blake2b"]+(["whirlpool"] if "whirlpool" in hashlib.algorithms_available else [])
files=glob.glob("/home/claude/up/tools/cicada_tools-main/liber_primus/*/*")+glob.glob("/home/claude/dl/iso2013/x/*/*")+glob.glob("/home/claude/dl/iso2013/initrd/tmp/*")+glob.glob("/home/claude/dl/iddqd/2013/**/*",recursive=True)+glob.glob("/home/claude/dl/iddqd/2014/**/*",recursive=True)
n=0;hit=[]
for f in files:
    if not os.path.isfile(f) or os.path.getsize(f)>300_000_000: continue
    b=open(f,'rb').read(); n+=1
    for a in algs:
        if hashlib.new(a,b).hexdigest()==H: hit.append((f,a))
sys.path.insert(0,'/home/claude/cicada5/explore'); sys.path.insert(0,'/home/claude/cicada5')
import io,contextlib
with contextlib.redirect_stdout(io.StringIO()): from common import *
texts=[]
for s in all_sections():
    texts+= ["".join(A[i] for i in s["c"]), lat(s["c"])]
    if s["solved"]: texts+= [lat(s["p"]), lat(s["p"]).lower()]
for t in list(texts):
    for v in (t,t+"\n"): 
        for a in algs:
            if hashlib.new(a,v.encode()).hexdigest()==H: hit.append(("text:"+t[:30],a))
print("files hashed:",n,"| texts:",len(texts),"| algorithms:",algs,"| MATCHES:",hit or "none")
