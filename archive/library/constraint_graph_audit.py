from pathlib import Path
exec(Path(__file__).with_name('lp1_branches_followup.py').read_text().split('T={')[0])
import networkx as nx
from collections import Counter
R=gp%29; allowed=set(R.tolist()); alphabet=['F','U','TH','O','R','C','G','W','H','N','I','J','EO','P','X','S','T','B','E','M','L','NG','OE','D','A','AE','Y','IA','EA']
units={}; ranges={7:[('U00',0,729)],8:[('U03A',0,119),('U03B',119,812),('U06',812,1145)],9:[('U08',0,1729)],10:[('U15',0,1903)],11:[('U23',0,1021)],12:[('U27',0,1433)],13:[('U33A',0,91),('U33B',91,1559),('U39',1559,1680)],14:[('U40',0,3008)],15:[('U54',0,308)]}
finals={2,7,14,22,26,32,39,49,53,55}
for i,rr in ranges.items():
 coords=[]; ends=[]
 for p,t,r in page_arrays(i):
  coords += [(p['number'],k+1) for k in range(len(r))]
  if len(r): ends += list(range(len(coords)-(11 if p['number'] in finals else 1),len(coords)))
 for name,l,h in rr:
  x=raw(i)[l:h];units[name]=(x,coords[l:h],set(k-l for k in ends if l<k<h))
def edges(name,n):
 if name=='U15':return [(i-28,i,24) for i in range(29,n) if 8<=i%80<36]
 if name not in ['U33B','U54','U06','U03A']:return []
 period,phase,kmax,s,single={'U33B':(80,79,28,15,False),'U54':(50,11,25,12,True),'U06':(80,38,28,12,False),'U03A':(50,18,25,12,True)}[name]
 return [(l,r,s) for c in range(phase-period,n+period,period) for k in range(1 if single else 0,kmax+1 if single else kmax) for l,r in [(c-k if single else c-1-k,c+k)] if 0<l<r<n]
def solve_component(g,dd,vs,anchor=None):
 root=min(vs);offs={root:0};todo=[root]
 while todo:
  u=todo.pop()
  for v,z in g[u].items():
   t=(offs[u]+z['delta'])%29
   if v in offs:
    if offs[v]!=t:return {},[]
   else:offs[v]=t;todo.append(v)
 options=[r for r in range(29) if all((r+t)%29 in allowed for t in offs.values()) and (anchor is None or (r+offs[anchor])%29==dd[anchor])]
 cand={u:[alphabet[j] for j,v in enumerate(R) if v in {(r+t)%29 for r in options}] for u,t in offs.items()}
 return cand,options
for name,(x,coords,ends) in units.items():
 dd=np.r_[0,np.diff(x)%29];e=edges(name,len(x));g=nx.DiGraph();g.add_nodes_from(range(1,len(x)))
 for u,v,s in e:
  z=int((dd[v]-dd[u]-s)%29);g.add_edge(u,v,delta=z);g.add_edge(v,u,delta=-z%29)
 comps=list(nx.weakly_connected_components(g));linked=[vs for vs in comps if len(vs)>1];fixed=[];zero_anchors=[]
 for vs in linked:
  cand,opts=solve_component(g,dd,vs)
  fixed += [(coords[u],u,cand[u]) for u in cand if len(cand[u])==1]
  if len(vs)>2:print('MULTI',name,'u',sorted(vs),'coords',[coords[u] for u in sorted(vs)],'d',[int(dd[u]) for u in sorted(vs)],'root residues',opts,'candidates',[(u,cand[u]) for u in sorted(cand)])
  for u in vs&ends:
   c2,o2=solve_component(g,dd,vs,u)
   zero_anchors.append((u,coords[u],int(dd[u]),len(o2),[(coords[v],c2[v]) for v in sorted(c2)]))
 print('GRAPH',name,'runes',len(x),'edges',len(e),'linked',sum(map(len,linked)),'components',Counter(map(len,linked)),'cycles',len(e)-sum(map(len,linked))+len(linked),'fixed',fixed,'zero anchors',len(zero_anchors),'impossible anchors',sum(not z[3] for z in zero_anchors),'conditional singleton',sum(len(c)==1 for z in zero_anchors if z[3] for _,c in z[4]))
 if name in ['U54','U15','U33B','U06','U03A']:
  for z in zero_anchors:print('ANCHOR',name,z)
 # pair-only marginal with soft anchor, using uniform rune prior; report conditional probabilities not plaintext.
print('TOTAL',sum(len(v[0]) for v in units.values()),'potential fixed links',sum(len(edges(n,len(v[0]))) for n,v in units.items()))
# Export explicit fixed-frame candidates and separate scattered tap candidates.
import csv
with open('constraint_graph_edges.csv','w',newline='') as f:
 w=csv.writer(f);w.writerow(['section','rule','status','source_u_zero_based','target_u_zero_based','source_page','source_rune_1based','target_page','target_rune_1based','key_shift','plaintext_residue_difference'])
 for name,(x,coords,ends) in units.items():
  dd=np.r_[0,np.diff(x)%29]
  def row(rule,status,u,v,s):w.writerow([name,rule,status,u,v,*coords[u],*coords[v],s,int((dd[v]-dd[u]-s)%29)])
  for u,v,s in edges(name,len(x)):row('frame','candidate medium' if name in ['U33B','U54'] else 'candidate established' if name=='U15' else 'candidate weak',u,v,s)
  for lag,s in [(4,4),(28,24),(20,19),(50,27)]:
   for v in range(lag+1,len(x)):row('scattered tap','optional unknown activation',v-lag,v,s)
# U54 chain all assignments and probability under uniform random differences and natural language prior.
x,coords,ends=units['U54'];dd=np.r_[0,np.diff(x)%29];ids=np.arange(36,287,50);diff=(np.diff(dd[ids])-12)%29;offs=np.r_[0,np.cumsum(diff)%29];cnt=np.bincount(R,minlength=29);counts=cnt[(np.arange(29)[:,None]+offs)%29].prod(1);print('CHAIN','offsets',offs,'residue roots',np.flatnonzero(counts),'assignment count',counts.sum(),'per root',counts[counts>0]);rng=np.random.default_rng(14);N=100000;off=np.c_[np.zeros(N,int),np.cumsum(rng.integers(0,29,(N,5)),axis=1)%29];n=(cnt[(np.arange(29)[None,:,None]+off[:,None,:])%29]>0).all(2).sum(1);print('CHAIN NULL',N,'mean roots',n.mean(),'le8',np.mean(n<=8),'zero',np.mean(n==0),'one',np.mean(n==1))
# Soft anchor calculation: mixture of uniform key, exact zero and uncertain edge. Uniform rune prior, no language assumptions.
# Page-end X=0 prior .4; edge fidelity .9/.6. Conditional on observed d at both locations.
for name in ['U15','U33B','U54','U06']:
 x,coords,ends=units[name];dd=np.r_[0,np.diff(x)%29]
 for u,v,s in edges(name,len(x)):
  if not ({u,v}&ends):continue
  for f in [.9,.6]:
   z=(dd[v]-dd[u]-s)%29;P=(1-f)/29+f*((R[None,:]-R[:,None])%29==z);P=P.astype(float)
   if u in ends:P*=((.6/29)+.4*(R==dd[u]))[:,None]
   if v in ends:P*=((.6/29)+.4*(R==dd[v]))[None,:]
   P/=P.sum();aa=P.sum(1);bb=P.sum(0);print('SOFT',name,coords[u],coords[v],f,alphabet[aa.argmax()],round(aa.max(),3),alphabet[bb.argmax()],round(bb.max(),3))
