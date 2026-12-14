from pathlib import Path
exec((Path(__file__).parent/'lp1_composition_followup.py').read_text().split('for s in [16,17]:')[0])
# Fixed candidate independently selected in both Roots and Cuneiform, with no phase refit.
# Compare raw vs candidate across all other sections. Circular phase controls preserve text exactly.
rng=np.random.default_rng(813104); print('fixed candidate: x - D8 + C13 + 28; section continuous, no F skips')
for s in range(7,16):
 x=seq(text(s));i=np.arange(len(x));k=(-D8[i%8]+C13[i%13]+28)%29;gain=score((x+k)%29)-score(x)
 vv=np.array([score((x-D8[(i+a)%8]+C13[(i+b)%13]+28)%29)-score(x) for a in range(8) for b in range(13)]);print(s,len(x),round(float(gain),5),'phase rank',1+sum(vv>gain+1e-12),'phase tail',sum(vv>=gain-1e-12)/104)
# Pooled lag equality and controls: keep rune order, use nearby lags as descriptive comparisons.
for lag in [8,13,50,80,100,101,102,103,104,105,106,107,108]:
 p=[seq(p['text']) for s in range(7,16) for p in D[s]['pages']]; n=sum(max(0,len(x)-lag) for x in p);m=sum((x[lag:]==x[:-lag]).sum() for x in p if len(x)>lag);print('lag',lag,m,n,round(float(m/n),5))
