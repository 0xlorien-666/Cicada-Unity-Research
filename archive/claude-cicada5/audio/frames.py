"""MP3 frame-header audit of 761.mp3 (authentic 2013 copy from Cicada OS ISO). Steganographic channels in MP3
live in header flag bits (private, copyright, original, padding), in Xing/LAME info, in ancillary bytes after the
audio data, and in junk between frames. Report the distribution of each flag bit, any non-constant patterns, and
gaps/junk between frames."""
import struct, collections
B=open('761.mp3','rb').read()
# skip ID3v2
pos=10+((B[6]&0x7f)<<21|(B[7]&0x7f)<<14|(B[8]&0x7f)<<7|(B[9]&0x7f)) if B[:3]==b'ID3' else 0
BR=[0,32,40,48,56,64,80,96,112,128,160,192,224,256,320]; SR=[44100,48000,32000]
fr=[];junk=[];p=pos
while p<len(B)-4:
    h=struct.unpack('>I',B[p:p+4])[0]
    if (h>>21)&0x7ff==0x7ff and (h>>19)&3==3 and (h>>17)&3==1:
        bri=(h>>12)&15; sri=(h>>10)&3; pad=(h>>9)&1
        if bri in (0,15) or sri==3: junk.append(p); p+=1; continue
        L=144000*BR[bri]//SR[sri]+pad
        fr.append(dict(pos=p,br=BR[bri],pad=pad,priv=(h>>8)&1,mode=(h>>6)&3,ext=(h>>4)&3,copy=(h>>3)&1,orig=(h>>2)&1,emph=h&3,crc=1-((h>>16)&1),len=L)); p+=L
    else: junk.append(p); p+=1
print("ID3 end at",pos,"| frames",len(fr),"| junk bytes",len(junk),"first junk positions",junk[:5],"| file tail",len(B)-p)
for k in ("br","pad","priv","mode","ext","copy","orig","emph","crc"):
    print(f"  {k:5s}",dict(collections.Counter(f[k] for f in fr)))
print("first frame bytes 36..200 (Xing/LAME tag region):",B[fr[0]['pos']+36:fr[0]['pos']+156])
open('frames.txt','w').write("\n".join(f"{f['pos']} {f['pad']} {f['priv']} {f['ext']} {f['copy']} {f['orig']}" for f in fr))
