"""What the 2013 boot-image timestamps 'turn into': UTC and common zones, factorisation, primality, mod 29 / 3301 / 1033,
base 29 (Cicada's own 0-9A-S digits), hex, and the gaps between them. Look-elsewhere caveat: many forms per number."""
import sympy, datetime as dt
from zoneinfo import ZoneInfo
T={'stock Tiny Core files':1356597473,'/etc/init.d changed':1356825602,'prime_echo built':1356827461,
   'cicada launcher':1357128136,'message.txt.asc (signed)':1357171726,'message.txt':1357171737,
   'wisdom':1357176222,'folly (= /tmp dir)':1357176310}
D='0123456789ABCDEFGHIJKLMNOPQRS'
def b29(n): s='';
def b29(n):
    s=''
    while n: s=D[n%29]+s; n//=29
    return s
Z=['UTC','America/New_York','America/Los_Angeles','Europe/London','Europe/Berlin','Asia/Tokyo']
for k,t in T.items():
    u=dt.datetime.fromtimestamp(t,dt.UTC)
    zs=' | '.join(f"{z.split('/')[-1]} {dt.datetime.fromtimestamp(t,ZoneInfo(z)).strftime('%a %d %b %H:%M:%S')}" for z in Z[1:3])
    print(f"{k:26s} {t}  UTC {u.strftime('%a %d %b %Y %H:%M:%S')}  ({zs})")
    print(f"{'':26s} factors {dict(sympy.factorint(t))}  prime={sympy.isprime(t)}  mod29={t%29} mod3301={t%3301} mod1033={t%1033}  hex {t:x}  base29 {b29(t)}  digit sum {sum(map(int,str(t)))}")
print('\ngaps:')
ks=list(T); 
for a,b in zip(ks,ks[1:]):
    g=T[b]-T[a]; print(f'  {a:26s} -> {b:26s} {g:8d} s = {g/3600:7.2f} h  factors {dict(sympy.factorint(g))}')
g=T['folly (= /tmp dir)']-T['wisdom']; print('wisdom->folly',g,'s; message.txt.asc->wisdom',T['wisdom']-T['message.txt.asc (signed)'],'s')
print('seconds into the day (UTC): wisdom',1357176222%86400,'folly',1357176310%86400)
