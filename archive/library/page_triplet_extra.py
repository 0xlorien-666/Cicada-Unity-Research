from pathlib import Path
exec(Path(__file__).with_name('lp1_branches_followup.py').read_text().split('T={')[0])
from PIL import ImageOps,ImageDraw
pages={p['number']:(i,p,t,r) for i in range(7,18) for p,t,r in page_arrays(i)}
X=pages[13][3][17:68]; Y=pages[53][3][-51:]; pos=np.arange(51); M=(5*np.array([pow(x,17,29) for x in range(29)])+21)%29
print('p53 split A B C',[(len(q),int(gp[q].sum()),int(q.sum())) for q in np.split(Y,[21,28])]); print('p53 reverse split',[(len(q),int(gp[q].sum()),int(q.sum())) for q in np.split(Y[::-1],[21,28])]); print('p13 transformed str26 aligned matching positions',np.flatnonzero(M[X[(26*pos)%51]]==Y)+1)
# Fixed formula selected on page53: compare to all length-51 windows with same checksum, and all 51-windows generally. Report not an independent test on selected target.
Q=M[X[(26*pos)%51]]; hits=[]; total=0; higher=0; equal=0
for i in range(18):
 for p,t,r in page_arrays(i):
  if len(r)<51:continue
  windows=np.lib.stride_tricks.sliding_window_view(r,51); sc=(windows==Q).sum(1); s=gp[windows].sum(1); total+=len(sc);higher+=sum(sc>10);equal+=sum(sc==10)
  for j in np.flatnonzero(s==2262):hits.append((i,p['filename'],int(j+1),int(sc[j])))
print('all windows fixed chosen mapping',total,'higher10',higher,'equal10',equal,'checksum matches',hits)
# all reflection page pairs length diff 1 including zeros.
print('reflection pairs count difference<=1',[(p,57-p,len(pages[p][3]),len(pages[57-p][3])) for p in range(29) if abs(len(pages[p][3])-len(pages[57-p][3]))<=1])
print('three symmetric page groups 19/20/19 and 20/18/20')
for ns in [(19,20,19),(20,18,20),(7,44,7)]:
 b=np.r_[0,np.cumsum(ns)]; print(ns,[(int(sum(len(pages[i][3]) for i in range(a,c))),int(sum(gp[pages[i][3]].sum() for i in range(a,c)))) for a,c in zip(b[:-1],b[1:])])
print('LP1 whole pages triplets, equal outer count',[(j+1,[len(x) for x in q[j:j+3]]) for q in [[r for i in range(7) for p,t,r in page_arrays(i)]] for j in range(len(q)-2) if len(q[j])==len(q[j+2])])
# Contact sheet from archive, no geometric claims based on uncertain pixel registration.
nums=[4,13,44,53]; sheet=Image.new('RGB',(4*310,490),'white'); draw=ImageDraw.Draw(sheet)
for j,n in enumerate(nums):
 i,p,t,r=pages[n]; im=Image.open(BytesIO(z.read(d[i][0].rsplit('/',1)[0]+'/'+p['filename']))).convert('RGB'); im.thumbnail((300,450)); sheet.paste(im,(j*310+5,30));draw.text((j*310+5,8),f'LP2 page {n}',fill='black')
sheet.save('/mnt/data/page_reflection_pairs.jpg',quality=90)
