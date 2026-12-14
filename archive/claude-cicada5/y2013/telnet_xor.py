"""Reproduce the 2013 telnet 'clue'/'hint' and 'hello' decodings: hex blob XOR a DATA file from the ISO at the
printed Offset (clue: 0, hello: 3301). Try every DATA file; print the one that yields readable text."""
import re,sys
T=open('/home/claude/dl/ibot/other/Onion_emiwp4muu2ktwknf_Telnet.md').read()
def blob(sec):
    s=T.split(sec)[1].split('```text')[1].split('```')[0]
    return bytes.fromhex(''.join(m.group(1) for m in re.finditer(r'^[0-9a-f]{7}: ([0-9a-f]+)',s,re.M))), int(re.search(r'Offset: (\d+)',s).group(1))
D='/home/claude/dl/iso2013/x/DATA/'
files={f:open(D+f,'rb').read() for f in ('_560.00','560.13','560.17')}
for sec in ('### `hello`','### `clue` | `hint`'):
    b,off=blob(sec)
    for fn,data in files.items():
        for o in (off,):
            x=bytes(a^c for a,c in zip(b,data[o:o+len(b)])); pr=sum(32<=ch<127 or ch in (9,10,13) for ch in x)/len(x)
            print(f"{sec[4:14]:10s} len {len(b)} XOR {fn} @ {o}: printable {pr:.2f}  {x[:70]!r}")
    print("  raw printable:",sum(32<=ch<127 or ch in (10,) for ch in b)/len(b), b[:60])
