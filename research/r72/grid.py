exec(open('r57/study.py').read().split('for t in [15,30]')[0])
for k,w in [('32',a),('55',b)]:
 print(k)
 for axis in [0,1]:
  z=np.abs(np.diff(w,axis=axis))
  d=z[60:1140,40:1160].max(axis=1-axis)
  for t in [6,12,22,35]:
   e=np.where(d>t)[0]+(61 if axis==0 else 41)
   if len(e)<3:continue
   P=np.arange(5.3,5.8,.0001)
   q=np.exp(2j*np.pi*e[:,None]/P).mean(0);idx=np.argmax(abs(q));s=P[idx]
   phase=np.angle(q[idx])*s/(2*np.pi)
   print(axis,t,len(e),'period',round(s,5),'phase',round(phase,3),'strength',round(abs(q[idx]),3),'errors',np.percentile(abs(e-phase-s*np.rint((e-phase)/s)),[50,95,100]).round(3))
