// Original geometric cubie model and deterministic two-phase search.
import {readFileSync,writeFileSync,mkdirSync} from 'node:fs';
const faces='URFDLB', normals=[[0,1,0],[1,0,0],[0,0,1],[0,-1,0],[-1,0,0],[0,0,-1]];
const stickers=[];
for(let f=0;f<6;f++)for(let r=0;r<3;r++)for(let c=0;c<3;c++){
 const p=f===0?[c-1,1,r-1]:f===1?[1,1-r,1-c]:f===2?[c-1,1-r,1]:f===3?[c-1,-1,1-r]:f===4?[-1,1-r,c-1]:[1-c,1-r,-1];
 stickers.push({p,n:normals[f]});
}
const key=(p,n)=>p.join(',')+':'+n.join(',');
const locations=new Map(stickers.map((s,i)=>[key(s.p,s.n),i]));
function rotate(v,axis,sign){const a=v.slice(),j=(axis+1)%3,k=(axis+2)%3;a[j]=sign*v[k];a[k]=-sign*v[j];return a;}
const faceMoves=[];
for(let f=0;f<6;f++){
 const axis=normals[f].findIndex(x=>x!==0), sign=normals[f][axis];
 const perm=stickers.map((s,i)=>s.p[axis]===sign?locations.get(key(rotate(s.p,axis,sign),rotate(s.n,axis,sign))):i);
 faceMoves.push(perm);
}
const cornerNames=['URF','UFL','ULB','UBR','DFR','DLF','DBL','DRB'];
const edgeNames=['UR','UF','UL','UB','DR','DF','DL','DB','FR','FL','BL','BR'];
function slots(names){return names.map(name=>{const p=[0,0,0];for(const f of name){const n=normals[faces.indexOf(f)];for(let a=0;a<3;a++)p[a]+=n[a];}return [...name].map(f=>locations.get(key(p,normals[faces.indexOf(f)])));});}
const cs=slots(cornerNames),es=slots(edgeNames);
const identity=()=>({cp:Uint8Array.from({length:8},(_,i)=>i),co:new Uint8Array(8),ep:Uint8Array.from({length:12},(_,i)=>i),eo:new Uint8Array(12)});
function decode(s){const colors=faces.split('').map((_,i)=>s[i*9+4]);const vals=[...s].map(c=>faces[colors.indexOf(c)]);const out=identity();
 for(let i=0;i<8;i++){const a=cs[i].map(j=>vals[j]);const o=a.findIndex(c=>c==='U'||c==='D');out.co[i]=o;out.cp[i]=cornerNames.findIndex(n=>[...n].every(c=>a.includes(c)));}
 for(let i=0;i<12;i++){const a=es[i].map(j=>vals[j]);const id=edgeNames.findIndex(n=>[...n].every(c=>a.includes(c)));out.ep[i]=id;out.eo[i]=a[0]===edgeNames[id][0]?0:1;}return out;}
const solved=faces.split('').map(f=>f.repeat(9)).join('');
function faceApply(s,f){const a=[...s],b=a.slice();for(let i=0;i<54;i++)b[faceMoves[f][i]]=a[i];return b.join('');}
const moves=[];
for(let f=0;f<6;f++){let s=solved;for(let p=0;p<3;p++){s=faceApply(s,f);moves.push(decode(s));}}
function apply(a,m){const b=identity();for(let i=0;i<8;i++){b.cp[i]=a.cp[m.cp[i]];b.co[i]=(a.co[m.cp[i]]+m.co[i])%3;}for(let i=0;i<12;i++){b.ep[i]=a.ep[m.ep[i]];b.eo[i]=a.eo[m.ep[i]]^m.eo[i];}return b;}
function inverse(a){const b=identity();for(let i=0;i<8;i++){b.cp[a.cp[i]]=i;b.co[a.cp[i]]=(3-a.co[i])%3;}for(let i=0;i<12;i++){b.ep[a.ep[i]]=i;b.eo[a.ep[i]]=a.eo[i];}return b;}
const choose=Array.from({length:13},()=>new Int32Array(5));for(let i=0;i<=12;i++){choose[i][0]=1;for(let j=1;j<=4;j++)choose[i][j]=i?choose[i-1][j]+choose[i-1][j-1]:0;}
const twist=a=>{let v=0;for(let i=0;i<7;i++)v=v*3+a.co[i];return v;};
const flip=a=>{let v=0;for(let i=0;i<11;i++)v=v*2+a.eo[i];return v;};
const slice=a=>{let v=0,j=1;for(let i=0;i<12;i++)if(a.ep[i]>=8)v+=choose[i][j++];return v;};
function rank(a,n=a.length,offset=0){let v=0;for(let i=0;i<n;i++){let k=0;for(let j=i+1;j<n;j++)if(a[i+offset]>a[j+offset])k++;v=v*(n-i)+k;}return v;}
function unrank(v,n){const a=new Uint8Array(n),pool=Array.from({length:n},(_,i)=>i),d=[];for(let i=1;i<=n;i++){d[n-i]=v%i;v=Math.floor(v/i);}for(let i=0;i<n;i++)a[i]=pool.splice(d[i],1)[0];return a;}
const p2moves=[0,1,2,4,7,9,10,11,13,16];
function table(size,ms,represent,encode){const out=new Uint16Array(size*ms.length);for(let i=0;i<size;i++){const a=represent(i);for(let j=0;j<ms.length;j++)out[i*ms.length+j]=encode(apply(a,moves[ms[j]]));}return out;}
const all=Array.from({length:18},(_,i)=>i);
const tm=table(2187,all,v=>{const a=identity();let sum=0;for(let i=6;i>=0;i--){a.co[i]=v%3;sum+=a.co[i];v=Math.floor(v/3);}a.co[7]=(3-sum%3)%3;return a;},twist);
const fm=table(2048,all,v=>{const a=identity();let sum=0;for(let i=10;i>=0;i--){a.eo[i]=v%2;sum^=a.eo[i];v>>=1;}a.eo[11]=sum;return a;},flip);
const sm=table(495,all,v=>{const a=identity();a.ep.fill(0);let j=4;for(let i=11;i>=0;i--)if(v>=choose[i][j]&&j){a.ep[i]=8;v-=choose[i][j--];}return a;},slice);
const cm=table(40320,p2moves,v=>{const a=identity();a.cp=unrank(v,8);return a;},a=>rank(a.cp));
const em=table(40320,p2moves,v=>{const a=identity();a.ep.set(unrank(v,8));return a;},a=>rank(a.ep,8));
const pm=table(24,p2moves,v=>{const a=identity();a.ep.set(unrank(v,4).map(x=>x+8),8);return a;},a=>rank(a.ep,4,8));
function pruning(am,bm,na,nb,nm,goal){const d=new Uint8Array(na*nb);d.fill(255);const q=new Uint32Array(d.length);let head=0,tail=1;q[0]=goal;d[goal]=0;while(head<tail){const x=q[head++],a=Math.floor(x/nb)*nm,b=x%nb*nm,nd=d[x]+1;for(let m=0;m<nm;m++){const y=am[a+m]*nb+bm[b+m];if(d[y]===255){d[y]=nd;q[tail++]=y;}}}if(tail!==d.length)throw Error('incomplete pruning table');return d;}
const ts=pruning(tm,sm,2187,495,18,494),fs=pruning(fm,sm,2048,495,18,494);
const cp=pruning(cm,pm,40320,24,10,0),ep=pruning(em,pm,40320,24,10,0);
const allowed=(f,last)=>f!==last&&!(last>=3&&f===last-3);
function verify(a,seq){for(const m of seq)a=apply(a,moves[m]);return a.cp.every((v,i)=>v===i)&&a.ep.every((v,i)=>v===i)&&a.co.every(v=>v===0)&&a.eo.every(v=>v===0);}
// Each job retains its phase-one DFS stack between scheduler slices.
// A phase-two call is bounded; its first result is optimal within that prefix.
const next1=Array.from({length:7},(_,last)=>all.filter(m=>allowed(Math.floor(m/3),last-1)));
const next2=Array.from({length:7},(_,last)=>p2moves.map((m,j)=>[m,j]).filter(([m])=>allowed(Math.floor(m/3),last-1)).map(([,j])=>j));
function makeJob(root,accept,getBest,callCap=5000){
 const rt=twist(root),rf=flip(root),rs=slice(root);
 let limit=Math.max(ts[rt*495+rs],fs[rf*495+rs]),level=0,done=false;
 const tt=new Int32Array(14),ff=new Int32Array(14),ss=new Int32Array(14),last=new Int32Array(14),next=new Int32Array(14),path=new Int32Array(14),tail=new Int32Array(19);
 tt[0]=rt;ff[0]=rf;ss[0]=rs;last[0]=-1;
 let spent=0,callSpent=0;
 function p2(c,e,p,d,prev,k){
  if(d===0)return c===0&&e===0&&p===0;
  const cb=c*10,eb=e*10,pb=p*10,options=next2[prev+1],nd=d-1;
  for(let z=0;z<options.length;z++){
   if(++callSpent>callCap)return false;spent++;
   const j=options[z],np=pm[pb+j],nc=cm[cb+j];if(cp[nc*24+np]>nd)continue;
   const ne=em[eb+j];if(ep[ne*24+np]>nd)continue;
   const m=p2moves[j];tail[k]=m;if(p2(nc,ne,np,nd,Math.floor(m/3),k+1))return true;
  }return false;
 }
 function leaf(){
  spent+=35;let a=root;for(let i=0;i<limit;i++)a=apply(a,moves[path[i]]);
  const c=rank(a.cp),e=rank(a.ep,8),p=rank(a.ep,4,8),h=Math.max(cp[c*24+p],ep[e*24+p]);
  const max=Math.min(18,getBest()-1-limit);callSpent=0;
  for(let d=h;d<=max;d++){
   if(p2(c,e,p,d,last[limit],0)){accept(Array.from(path.subarray(0,limit)).concat(Array.from(tail.subarray(0,d))));return;}
   if(callSpent>callCap)return;
  }
 }
 function step(budget){spent=0;
  while(spent<budget&&!done){
   if(level===limit){if(tt[level]===0&&ff[level]===0&&ss[level]===494)leaf();level--;if(level<0)advance();continue;}
   const options=next1[last[level]+1];
   if(next[level]>=options.length){next[level]=0;level--;if(level<0)advance();continue;}
   const m=options[next[level]++],face=Math.floor(m/3),remaining=limit-level-1;
   if(remaining===0&&(face===0||face===3||m%3===1))continue;
   spent++;
   const nt=tm[tt[level]*18+m],ns=sm[ss[level]*18+m];if(ts[nt*495+ns]>remaining)continue;
   const nf=fm[ff[level]*18+m];if(fs[nf*495+ns]>remaining)continue;
   path[level]=m;level++;tt[level]=nt;ff[level]=nf;ss[level]=ns;last[level]=face;next[level]=0;
  }return spent;
 }
 function advance(){limit++;level=0;next[0]=0;if(limit>12||limit>=getBest())done=true;}
 return {step,get done(){return done;}};
}
function search(root,accept,getBest,budget){return makeJob(root,accept,getBest).step(budget);}
function selfTest(){let facelet=solved,cubie=identity();for(const m of [0,4,8,10,12,17,1,3,7,11,14,15,2,5,6,9,13,16]){for(let p=0;p<=m%3;p++)facelet=faceApply(facelet,Math.floor(m/3));cubie=apply(cubie,moves[m]);const other=decode(facelet);for(const field of ['cp','co','ep','eo'])if(cubie[field].some((x,i)=>x!==other[field][i]))throw Error('geometric model');}const a=identity();for(let f=0;f<6;f++){let b=a;for(let i=0;i<4;i++)b=apply(b,moves[f*3]);if(!verify(b,[]))throw Error('move order');}let b=a;for(const m of [0,4,8,10,12,17])b=apply(b,moves[m]);if(!verify(apply(b,inverse(b)),[]))throw Error('inverse');}
selfTest();
const frames=[null,[2,-1],[0,1]].map(spec=>{
 const transform=v=>spec?rotate(v,spec[0],spec[1]):v;
 const perm=stickers.map(s=>locations.get(key(transform(s.p),transform(s.n))));
 const map=normals.map(n=>normals.findIndex(k=>key(k,k)===key(transform(n),transform(n))));
 const back=map.map((_,f)=>map.indexOf(f));
 return {perm,back};
});
function views(s){const out=[];for(const frame of frames){const a=new Array(54);for(let i=0;i<54;i++)a[frame.perm[i]]=s[i];const cube=decode(a.join(''));for(let inv=0;inv<2;inv++)out.push({root:inv?inverse(cube):cube,back:frame.back,inv});}return out;}
function normalize(seq){const a=[];for(const m of seq){let j=a.length-1;const f=Math.floor(m/3);if(j>=0&&Math.abs(Math.floor(a[j]/3)-f)===3)j--;if(j>=0&&Math.floor(a[j]/3)===f){const p=(a[j]%3+m%3+2)%4;if(p)a[j]=f*3+p-1;else a.splice(j,1);}else a.push(m);}return a;}
function mapBack(seq,v){let a=seq.map(m=>v.back[Math.floor(m/3)]*3+m%3);if(v.inv)a=a.reverse().map(m=>Math.floor(m/3)*3+2-m%3);return a;}
// Confirm every rotated and inverted frame agrees with the original moves.
for(const v of views(faceApply(faceApply(solved,1),2))){let found=null;search(v.root,a=>found=a,()=>found?found.length:8,100000);if(!found||!verify(decode(faceApply(faceApply(solved,1),2)),mapBack(found,v)))throw Error('view self test');}
const input=process.env.MAKEFUN_INPUT_DIR??'/input',output=process.env.MAKEFUN_OUTPUT_DIR??'/output';
const cubes=[];
for(let i=1;i<=10;i++){
 const id='i'+String(i).padStart(3,'0'),s=readFileSync(input+'/'+id+'/cube.txt','utf8').trim(),root=decode(s);
 const cube={id,root,best:null,jobs:[],spent:0,slices:0};
 const accept=seq=>{if((!cube.best||seq.length<cube.best.length)&&verify(root,seq))cube.best=seq;};
 for(const v of views(s)){
  cube.jobs.push(makeJob(v.root,seq=>accept(mapBack(seq,v)),()=>cube.best?cube.best.length:28));
  // A move composed on the left becomes the final move of the solution.
  for(const pre of [3,5,6,8])cube.jobs.push(makeJob(apply(moves[pre],v.root),seq=>accept(mapBack(normalize(seq.concat(pre)),v)),()=>cube.best?cube.best.length-1:27));
 }
 // Stage A establishes answers before the improvement scheduler begins.
 for(const job of cube.jobs){cube.spent+=job.step(200000);if(cube.best)break;}
 if(!cube.best){const fallback=makeJob(root,accept,()=>31,1000000000);while(!cube.best&&!fallback.done)cube.spent+=fallback.step(1000000);if(!cube.best)throw Error('No solution for '+id);}
 cubes.push(cube);
}
// Stage B: longest answer first, deterministic ties by input order.
for(let slice=0;slice<125;slice++){
 let chosen=null;for(const c of cubes)if(c.best.length>14&&c.slices<30&&c.jobs.some(j=>!j.done)&&(!chosen||c.best.length>chosen.best.length))chosen=c;
 if(!chosen)break;chosen.slices++;
 for(const job of chosen.jobs)chosen.spent+=job.step(80000);
}
// A small final allowance explores the opposite faces at the solution end.
for(const c of cubes)for(const v of views(readFileSync(input+'/'+c.id+'/cube.txt','utf8').trim()))for(const pre of [12,14,15,17]){
 const accept=seq=>{const candidate=mapBack(normalize(seq.concat(pre)),v);if(candidate.length<c.best.length&&verify(c.root,candidate))c.best=candidate;};
 c.spent+=makeJob(apply(moves[pre],v.root),accept,()=>c.best.length-1).step(100000);
}
for(const c of cubes){
 if(process.argv.includes('--stats'))console.error(c.id,c.best.length,c.spent,c.slices);
 mkdirSync(output+'/'+c.id,{recursive:true});writeFileSync(output+'/'+c.id+'/solution.txt',c.best.map(m=>faces[Math.floor(m/3)]+['','2',"'"][m%3]).join(' ')+'\n');
}
