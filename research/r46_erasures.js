// Supply the pinned section bundle as JSON keyed by directory, with {sha or blob,data}.
// Source: yo-yo-yo-jbo/cicada_tools @ 717625c5c742a706149a4aedd4e5e7d4d92fdd71.
const raw=JSON.parse(require("fs").readFileSync(process.argv[2],"utf8"));
const expected=[["007_sign_post_cross","4f4df09248f83d14687da828e802b5767146ac97"],["008_spirals","01741407ad8999c80798a3bf245d817d7e9617c5"],["009_branches","cbdf9c111c9c2ddeee536f34f9fd679607eaab8d"],["010_mobius","7f1c54d7b55f7f7043a250f86f3225d7cf571b1a"],["011_mayfly","fd6f4cdbe53ac01640a0a170e4290eabe4ce2d27"],["012_wing_tree","fb1cf7bcb309bc6dcb951869be68560f7262f173"],["013_cuneiform","4577ffffa5783bd3671b15237afc0e7efa2e71c3"],["014_spiral_branches","53dd43f27ca66bf859928b48b3166dd06e4aeeda"],["015_hollow","a2faf7d73ba36d1269e164ccd9e762df156ad4a5"],["016_an_end","0a4ce6b2688360ca6b6a58a47488edf13987963f"],["017_parable","8d198f9407c29647ea9a789850c910037377a82c"]];
const rows=expected.map(([k,h])=>[k,raw[k].sha??raw[k].blob,h,raw[k].data]);
function erasures(source) {
const A="ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ",P=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109];
let row=source.at(-1);if(row[1]!==row[2]||!row[0].startsWith("017"))throw Error("bad source");let x=[...row[3].pages[0].text].filter(c=>A.includes(c)).map(c=>P[A.indexOf(c)]).slice(7);
if(x.length!==88||x.reduce((a,b)=>a+b,0)!==3519)throw Error("body");
let F=[1031,1229,1259],orders=[];for(let f of F)for(let g of F)if(g!==f)orders.push([f,g,F.find(h=>h!==f&&h!==g)]);
let tables=[null,new Map(),new Map(),new Map()];for(let n=1;n<=3;n++){function add(q,s){if(q.length===n){if(!tables[n].has(s))tables[n].set(s,[]);tables[n].get(s).push(q);return;}for(let p of P)add(q.concat(p),s+p);}add([],0);}
let stats={};function test(pos){let n=pos.length,known=x.map((v,i)=>pos.includes(i)?0:v),sum=3519-known.reduce((a,b)=>a+b,0),candidates=tables[n].get(sum),s=[0];for(let v of known)s.push(s.at(-1)+v);let groups=new Set(pos.map(i=>i<30?0:i<60?1:2)).size;
 let result=[candidates.length,0,0],truth=[false,false,false];
 for(let q of candidates){let exact=q.every((v,i)=>v===x[pos[i]]);truth[0]||=exact;
  function prefix(i){let r=s[i];for(let k=0;k<n;k++)if(pos[k]<i)r+=q[k];return r;}
  function has(v){let lo=0,hi=88;while(lo<=hi){let m=(lo+hi)>>1,k=prefix(m);if(k===v)return true;if(k<v)lo=m+1;else hi=m-1;}return false;}
  let pass=orders.some(([a,b])=>has(a)&&has(a+b));if(pass){result[1]++;truth[1]||=exact;}
  let t=orders.some(([a,b])=>prefix(30)===a&&prefix(60)===a+b);if(t){result[2]++;truth[2]||=exact;}
 }
 if(!truth.every(Boolean))throw Error("true assignment missing");
 for(let key of [n+" all",n+" sentences "+groups]){let a=stats[key]??={tests:0,unique:[0,0,0],sum:[0,0,0],max:[0,0,0]};a.tests++;for(let i=0;i<3;i++){a.unique[i]+=+(result[i]===1);a.sum[i]+=result[i];a.max[i]=Math.max(a.max[i],result[i]);}}
}
for(let i=0;i<88;i++){test([i]);for(let j=i+1;j<88;j++)test([i,j]);}
let seed=460250,seen=new Set();function random(){seed=(Math.imul(1664525,seed)+1013904223)>>>0;return Math.floor(seed/4294967296*88);}while(seen.size<1000){let p=[random(),random(),random()].sort((a,b)=>a-b),k=p.join(",");if(new Set(p).size!==3||seen.has(k))continue;seen.add(k);test(p);}
return {columns:["totalOnly","unorderedProductUnknownCuts","unorderedProductKnownCuts"],stats};
}
console.log(JSON.stringify(erasures(rows),null,2));
