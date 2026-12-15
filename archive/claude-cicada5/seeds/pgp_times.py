"""Extract signature creation times (Unix) from every Cicada PGP-signed message in the local archives.
Primary-source timestamps: they are inside the signatures Cicada made (key 7A35090F), not community dates."""
import re,base64,glob,json,datetime,sys,os
def packets(b):
    i=0
    while i<len(b):
        h=b[i]; i+=1
        if h&0x40:  # new format
            tag=h&0x3f; l=b[i]; i+=1
            if l<192: pass
            elif l<224: l=((l-192)<<8)+b[i]+192; i+=1
            elif l==255: l=int.from_bytes(b[i:i+4],'big'); i+=4
        else:
            tag=(h>>2)&0xf; lt=h&3; n=[1,2,4,0][lt]; l=int.from_bytes(b[i:i+n],'big'); i+=n
        yield tag,b[i:i+l]; i+=l
def sigtime(body):
    v=body[0]
    if v==3: return int.from_bytes(body[3:7],'big'),body[13:15].hex() if False else None
    if v==4:
        hl=int.from_bytes(body[4:6],'big'); sp=body[6:6+hl]; j=0; t=None
        while j<len(sp):
            l=sp[j]; j+=1
            if l>=192 and l<255: l=((l-192)<<8)+sp[j]+192; j+=1
            elif l==255: l=int.from_bytes(sp[j:j+4],'big'); j+=4
            typ=sp[j]&0x7f
            if typ==2: t=int.from_bytes(sp[j+1:j+5],'big')
            j+=l
        return t,None
out=[]
files=sorted(set(glob.glob('/home/claude/dl/ibot/messages/**/*.asc',recursive=True)+glob.glob('/home/claude/dl/iddqd/lp_outguessed/*.txt')))
for f in files:
    s=open(f,errors='ignore').read()
    for m in re.finditer(r'-----BEGIN PGP SIGNATURE-----(.*?)-----END PGP SIGNATURE-----',s,re.S):
        lines=[x for x in m.group(1).strip().splitlines() if x and ':' not in x[:12] and not x.startswith('=')]
        try: b=base64.b64decode(''.join(lines))
        except Exception as e: continue
        for tag,body in packets(b):
            if tag==2:
                t,_=sigtime(body)
                if t: out.append(dict(file=f.replace('/home/claude/dl/',''),t=t,utc=datetime.datetime.utcfromtimestamp(t).isoformat()))
out.sort(key=lambda r:r['t'])
seen=set();u=[]
for r in out:
    if r['t'] in seen: continue
    seen.add(r['t']); u.append(r)
for r in u: print(r['t'],r['utc'],r['file'])
print(len(out),'sigs',len(u),'unique times')
json.dump(u,open('/home/claude/cicada5/seeds/pgp_times.json','w'),indent=1)
