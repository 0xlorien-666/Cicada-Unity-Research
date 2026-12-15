import json,sys
sys.path.insert(0,'/home/claude/cicada5/ledger'); from lp import LAT
H56='36367763ab73783c7af284446c59466b4cd653239a311cb7116d4618dee09a8425893dc7500b464fdaf1672d7bef5e891c6e2274568926a49fb4f45132c2a8b4'
caps=json.load(open('/home/claude/cicada5/red/redcaps.json'))
cap_lat=''.join(LAT[c['rune']] for c in caps); cap_idx=[c['rune'] for c in caps]
words=['DIVINITY','CIRCUMFERENCE','PRIMES','PRIME','CICADA','CICADA3301','3301','LIBERPRIMUS','LIBER PRIMUS','INSTAR',
 'EMERGENCE','PARABLE','AN END','ANEND','KOAN','WELCOME','WISDOM','PILGRIM','INSTRUCTION','THE LOSS OF DIVINITY',
 'A WARNING','SOME WISDOM','AN INSTRUCTION','TOTIENT','DEEP WEB','MOBIUS','MAYFLY','SPIRAL','BRANCHES','HOLLOW',
 'CUNEIFORM','WINGTREE','SELF','CONSUMPTION','ENLIGHTENMENT','TRUTH','SHED','CIRCUMFERENCE DIVINITY',
 cap_lat, cap_lat.lower(), ','.join(map(str,cap_idx)), H56, H56.upper()]
