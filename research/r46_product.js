// Supply the pinned section bundle as JSON keyed by directory, with {sha or blob,data}.
// Source: yo-yo-yo-jbo/cicada_tools @ 717625c5c742a706149a4aedd4e5e7d4d92fdd71.
const raw=JSON.parse(require("fs").readFileSync(process.argv[2],"utf8"));
const expected=[["007_sign_post_cross","4f4df09248f83d14687da828e802b5767146ac97"],["008_spirals","01741407ad8999c80798a3bf245d817d7e9617c5"],["009_branches","cbdf9c111c9c2ddeee536f34f9fd679607eaab8d"],["010_mobius","7f1c54d7b55f7f7043a250f86f3225d7cf571b1a"],["011_mayfly","fd6f4cdbe53ac01640a0a170e4290eabe4ce2d27"],["012_wing_tree","fb1cf7bcb309bc6dcb951869be68560f7262f173"],["013_cuneiform","4577ffffa5783bd3671b15237afc0e7efa2e71c3"],["014_spiral_branches","53dd43f27ca66bf859928b48b3166dd06e4aeeda"],["015_hollow","a2faf7d73ba36d1269e164ccd9e762df156ad4a5"],["016_an_end","0a4ce6b2688360ca6b6a58a47488edf13987963f"],["017_parable","8d198f9407c29647ea9a789850c910037377a82c"]];
const rows=expected.map(([k,h])=>[k,raw[k].sha??raw[k].blob,h,raw[k].data]);
function run(source,N=99) {
const ab="ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ",gp=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109];
let v=1595277641,F=[];for(let p=2;p*p<=v;p++)while(v%p===0){F.push(p);v/=p;}if(v>1)F.push(v);
if(F.length!==3)throw Error("not three factors");
let orders=[];for(let a of F)for(let b of F)if(a!==b)orders.push([a,b,F.find(c=>c!==a&&c!==b)]);
let S=F.reduce((a,b)=>a+b,0),lengths={1259:30,1031:30,1229:28};
function data(row){let [name,sha,expected,d]=row;if(sha!==expected)throw Error("blob mismatch "+name);
 let x=[],word=new Set([0]),period=new Set([0]),pages=[];
 for(let p of d.pages){let st=x.length;for(let c of p.text){let i=ab.indexOf(c);if(i>=0)x.push(i);else if(c==="-"||c==="."){word.add(x.length);if(c===".")period.add(x.length);}}pages.push([p.name??p.filename??p.image,st,x.length]);}
 word.add(x.length);period.add(x.length);return {name,x,word,period,pages,ws:[...word].sort((a,b)=>a-b)};}
let D=source.map(data),P=D.at(-1);
let maps=[];for(let a=1;a<29;a++)for(let b=0;b<29;b++)maps.push([a,b,gp.map((_,i)=>gp[(a*i+b)%29])]);
function scan(d,x,{affine=false,word=false,body=false,detail=false}={}){
 let n=x.length,starts=body?[7]:word?d.ws:Array.from({length:n+1},(_,i)=>i),ends=word?d.ws:Array.from({length:n+1},(_,i)=>i);
 let mark=new Int32Array(n*109+1),loc=new Int32Array(mark.length),pref=new Int32Array(n+1),epoch=0,counts={all:0,word:0,period:0,length:0,lengthWord:0},hits=[];
 for(let [a,b,m] of affine?maps:[maps[0]]) {
  epoch++;for(let i=0;i<n;i++)pref[i+1]=pref[i]+m[x[i]];
  for(let i of ends){let p=pref[i];mark[p]=epoch;loc[p]=i;}
  for(let i of starts){let p=pref[i],end=p+S;
   if((body&&end!==pref[n])||end>pref[n]||mark[end]!==epoch)continue;
   for(let [f,g,h] of orders){let t=p+f,u=t+g;if(mark[t]!==epoch||mark[u]!==epoch)continue;
    let j=loc[t],k=loc[u],l=loc[end],cuts=[i,j,k,l];
    let w=cuts.every(z=>d.word.has(z)),s=cuts.every(z=>d.period.has(z)),le=j-i===lengths[f]&&k-j===lengths[g]&&l-k===lengths[h];
    counts.all++;counts.word+=+w;counts.period+=+s;counts.length+=+le;counts.lengthWord+=+(le&&w);
    if(detail)hits.push({a,b,cuts,factors:[f,g,h],word:w,period:s,length:le});
   }
  }
 }
 return {counts,hits};
}
let out={factors:F,total:S,source:P.name,knownBody:scan(P,P.x,{affine:true,body:true,detail:true}),unknownHeading:scan(P,P.x,{affine:true,detail:true}),planted:scan(P,P.x.map(i=>(7*i+11)%29),{affine:true,body:true,detail:true}),actualPeriodCuts:[...P.period].sort((a,b)=>a-b)};
let U=D.filter(d=>+d.name.slice(0,3)<=15);
function trial(rot,detail=false){let res={identity:{all:0,word:0,period:0,length:0,lengthWord:0},affine:{all:0,word:0,period:0,length:0,lengthWord:0},hollow:{identity:0,affine:0,length:0},sections:[]};
 for(let j=0;j<U.length;j++){let d=U[j],r=rot[j],x=r?d.x.slice(r).concat(d.x.slice(0,r)):d.x;
  let i=scan(d,x,{detail}),a=scan(d,x,{affine:true,word:true,detail});
  for(let k in res.identity){res.identity[k]+=i.counts[k];res.affine[k]+=a.counts[k];}
  if(d.name.startsWith("015"))res.hollow={identity:i.counts.all,affine:a.counts.all,length:a.counts.length};
  if(detail)res.sections.push({name:d.name,n:d.x.length,identity:i,affine:a});
 }
 return res;
}
out.observed=trial(U.map(()=>0),true);let seed=460159;function rng(){seed=(Math.imul(1664525,seed)+1013904223)>>>0;return seed/4294967296;}
let metrics=[["identity","all"],["identity","word"],["identity","period"],["identity","length"],["affine","all"],["affine","period"],["affine","length"],["hollow","identity"],["hollow","affine"],["hollow","length"]];
let nulls=metrics.map(()=>[]);for(let t=0;t<N;t++){let z=trial(U.map(d=>Math.floor(rng()*d.x.length)));metrics.forEach(([a,b],i)=>nulls[i].push(z[a][b]));}
out.null=N;out.controls=metrics.map(([a,b],i)=>{let v=nulls[i],o=out.observed[a][b];return {metric:a+"."+b,observed:o,mean:v.reduce((a,b)=>a+b,0)/N,max:Math.max(...v),ge:v.filter(t=>t>=o).length,p:(1+v.filter(t=>t>=o).length)/(N+1)}});return out;
}
console.log(JSON.stringify(run(rows,99),null,2));
