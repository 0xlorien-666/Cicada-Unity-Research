from pathlib import Path
exec(Path(__file__).with_name('lp1_branches_followup.py').read_text().split('T={')[0])
from scipy.stats import pearsonr
rng=np.random.default_rng(29)
pages={p['number']:r for i in range(7,18) for p,t,r in page_arrays(i)}
print('pages',[(i,len(pages[i])) for i in range(58)])
# Compare half-grid symmetry with fixed page and artwork boundaries, not optimized extraction.
L=np.array([len(pages[i]) for i in range(58)])
print('central',L[[13,14,15,42,43,44]])
G=[np.array([p['number'] for p,t,r in page_arrays(i)]) for i in range(7,18)]
def measure(l):
 return np.array([np.corrcoef(l[:29],l[29:])[0,1],np.corrcoef(l[:29],l[29:][::-1])[0,1],sum(l[:29]==l[29:]),sum(l[:29]==l[29:][::-1])])
obs=measure(L);sim=[]
for _ in range(9999):
 x=L.copy()
 for g in G:x[g]=rng.permutation(x[g])
 sim.append(measure(x))
sim=np.array(sim);print('grid offset corr/reverse corr/equal offset/equal reverse',obs,'null means',sim.mean(0),'two sided corr p',(np.abs(sim[:,:2]-sim[:,:2].mean(0))>=np.abs(obs[:2]-sim[:,:2].mean(0))).mean(0),'equality p',(sim[:,2:]>=obs[2:]).mean(0))
# Word-position categories, first, interior, last. Compare words of >=2 only. Preserve word composition for permutation; compute analytic expectations + Monte Carlo.
# Use actual transliteration classes; double letters indices TH EO NG OE AE IA EA.
dig=np.array([2,12,21,22,25,27,28])
sets={'F':np.array([0]),'digraph':dig,'missing9':np.arange(20,29)}
def words(i,plain=False):
 return [seq(w) for p,t,r in page_arrays(i,plain) for w in re.findall('['+a+']+',t) if len(w)>=2]
def report(name,ws):
 l=np.array([len(w) for w in ws]);print(name,'words',len(ws),'runes',l.sum())
 for key,mask in sets.items():
  k=[np.isin(w,mask) for w in ws];count=np.array([[v[0],v[-1],v[1:-1].sum()] for v in k],int).sum(0);n=np.array([len(ws),len(ws),l.sum()-2*len(ws)]);e=sum(v.sum()/len(v) for v in k);ex=np.array([e,e,sum(v.sum() for v in k)-2*e]); var=sum((v.sum()/len(v))*(1-v.sum()/len(v)) for v in k); z=(count[:2]-e)/np.sqrt(var);print(key,'first,last,interior',count,'rates',np.round(count/n,4),'expected',np.round(ex,2),'z first,last',np.round(z,3))
report('LP1 raw',sum([words(i) for i in range(7)],[]));report('LP1 decoded',sum([words(i,True) for i in range(7)],[]));report('LP2 unsolved',sum([words(i) for i in range(7,16)],[]));report('LP2 solved decoded',sum([words(i,True) for i in [16,17]],[]));
for i in range(7,16):report('art '+str(i),words(i))
# Check whether page-14/43 doubling is reflected in checksum and histograms.
x,y=pages[14],pages[43];print('central prime sums',gp[x].sum(),gp[y].sum(),'index sums',x.sum(),y.sum()); print('central histogram L1 distance',np.abs(2*np.bincount(x,minlength=29)-np.bincount(y,minlength=29)).sum())
# Slot parity in pages 14/43: test matching whole and interleaved candidates without optimizing shift.
for label,v in [('first',y[:137]),('second',y[137:]),('odd',y[::2]),('even',y[1::2])]: print('center compare',label,'direct',sum(x==v),'reverse',sum(x==v[::-1]))
