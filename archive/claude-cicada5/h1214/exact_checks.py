"""Independent checks of exact claims in the 14 Dec handoff (our loader, our arithmetic)."""
import sys, numpy as np, sympy, re
for p in ['ledger','']: sys.path.insert(0,'/home/claude/cicada5/'+p)
from lp import lp2_pages, GP
from gp import _eng_to_idx
A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
print('== 1. mod-729 claims')
for g in (1033,3301): print(f'  ord_729({g}) = {sympy.n_order(g,729)} | {g} mod 9 = {g%9} | digit sum {sum(map(int,str(g)))}')
print('  1033^55 mod 729 =',pow(1033,55,729),'| 3301 mod 729 =',3301%729)
units=[u for u in range(729) if u%3]; o243=[u for u in units if sympy.n_order(u,729)==243]
print(f'  units mod 729: {len(units)} (cyclic); order-243 elements: {len(o243)} = 1/3 of units.')
print('  In a cyclic group the order-243 subgroup is unique, so ANY two order-243 units are powers of each other')
print('  and have identical cycle structure. Order 243 <=> u = 1 mod 3 and u != 1 mod 9.',
      all((u%3==1 and u%9!=1)==(u in set(o243)) for u in units))
print('  1033 and 3301 share digits -> same digit sum -> same residue mod 9 (7) -> both automatically order 243.')
def cyc(g):
    seen=set(); c={}
    for a in range(729):
        if a in seen: continue
        L=0; x=a
        while x not in seen: seen.add(x); x=(g*x)%729; L+=1
        c[L]=c.get(L,0)+1
    return dict(sorted(c.items()))
print('  cycle inventory x->1033x:',cyc(1033),' x->3301x:',cyc(3301),' x->7x (control):',cyc(7))
print('\n== 2. phrase totals')
for ph in ['FINDYOURTRUTH','FOLLOWYOURTRUTH','FOUR','H','UNREASONABLE','THINGS']:
    ix=_eng_to_idx(ph); print(f'  {ph:16s} runes {len(ix):2d} GP {int(GP[ix].sum()):4d} index {sum(ix):3d}')
print('\n== 3. LP2 pages 0-2 stream')
P=lp2_pages(); L=[len(P[k]['runes']) for k in (0,1,2)]; s=np.concatenate([P[k]['runes'] for k in (0,1,2)])
print('  lengths',L,'total',sum(L),'| GP',int(GP[s].sum()),'index',int(s.sum()),'F',int((s==0).sum()))
# word boundaries (1-based cumulative rune counts at word ends)
txt=''.join(P[k]['text'] for k in (0,1,2)); bnd=set(); n=0; prev_rune=False
for ch in txt:
    if ch in A: n+=1; prev_rune=True
    elif prev_rune and ch in '-.': bnd.add(n); prev_rune=False
print('  353 is a word end:',353 in bnd,'| 383:',383 in bnd,'| 376 (before 377):',376 in bnd)
w=s[376:383]; print('  addresses 377-383 indices',w.tolist(),'GP',GP[w].tolist(),'sums idx',int(w.sum()),'GP',int(GP[w].sum()))
print('  GP 419 is prime #',sympy.primepi(419))
print('\n== 4. Hollow / squares arithmetic')
h=np.concatenate([P[54]['runes'],P[55]['runes']]); print('  Hollow',len(P[54]['runes']),'+',len(P[55]['runes']),'=',len(h),'GP',int(GP[h].sum()),'= 126^2?',int(GP[h].sum())==126**2,'| (3301-1033)/7 =',(3301-1033)/7,'| 49*324 =',49*324)
print('  Parable product 1259*1031*1229 =',1259*1031*1229)
