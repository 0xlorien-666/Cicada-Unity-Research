exec(open('r57/study.py').read().split('for t in [15,30]')[0])
def check(w,t):
 out=[]
 for axis in (0,1):
  d=abs(np.diff(w,axis=axis)).max(axis=1-axis)
  e=np.where(d>t)[0]+1
  pitch=400/72
  phase=np.angle(np.exp(2j*np.pi*e[::2]/pitch).mean())*pitch/(2*np.pi)
  d=abs(e[1::2]-phase-pitch*np.rint((e[1::2]-phase)/pitch))
  out.append((len(d),int((d<=.55).sum()),float(d.max().round(3))))
 return out
for p,w in [(32,a[60:1140,40:1160]),(55,b[60:1140,40:1160])]:
 print('tree',p,'held (N,within .55,max err)',check(w,6 if p==32 else 22))
 if p==55:
  q=w[w>15];print('p55 >15, >28.03, >40, median',len(q),(q>.4396*255/4).sum(),(q>40).sum(),np.median(q))
for p,box in [(2,(750,2500,1800,2900)),(14,(960,2020,1880,2680)),(26,(0,1100,590,1790)),(27,(600,400,1800,910)),(53,(620,2680,1780,3120)),(55,(686,2747,1846,3187)),(0,(0,0,576,3600)),(4,(0,0,576,3600)),(10,(0,0,576,3600)),(55,(0,0,570,3600)),(57,(690,1970,1750,3170))]:
 w=read(p,box)
 print('control',p,box,check(w,22),check(w,6))
