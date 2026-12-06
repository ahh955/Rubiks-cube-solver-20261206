import fs from 'node:fs';
const faces='URFDLB', normals=[[0,1,0],[1,0,0],[0,0,1],[0,-1,0],[-1,0,0],[0,0,-1]];
const geo=[], index=new Map();
for(let f=0;f<6;f++)for(let r=0;r<3;r++)for(let c=0;c<3;c++){
 const p=f===0?[c-1,1,r-1]:f===1?[1,1-r,1-c]:f===2?[c-1,1-r,1]:f===3?[c-1,-1,1-r]:f===4?[-1,1-r,c-1]:[1-c,1-r,-1];
 const g=[...p,...normals[f]];index.set(g.join(),geo.length);geo.push(g);
}
const cs=['URF','UFL','ULB','UBR','DFR','DLF','DBL','DRB'], es=['UR','UF','UL','UB','DR','DF','DL','DB','FR','FL','BL','BR'];
function slots(names){return names.map(name=>{const p=[0,0,0];for(const ch of name){const n=normals[faces.indexOf(ch)];for(let i=0;i<3;i++)p[i]+=n[i];}return [...name].map(ch=>index.get([...p,...normals[faces.indexOf(ch)]].join()));});}
const cf=slots(cs),ef=slots(es), solved=[...faces].flatMap(x=>Array(9).fill(x));
function unit(){return {cp:Uint8Array.from({length:8},(_,i)=>i),co:new Uint8Array(8),ep:Uint8Array.from({length:12},(_,i)=>i),eo:new Uint8Array(12)};}
function decode(a){const q=unit();for(let i=0;i<8;i++){let o=0;while(!'UD'.includes(a[cf[i][o]]))o++;q.co[i]=o;const b=a[cf[i][(o+1)%3]],c=a[cf[i][(o+2)%3]];q.cp[i]=cs.findIndex(x=>x[1]===b&&x[2]===c);}for(let i=0;i<12;i++){const a0=a[ef[i][0]],a1=a[ef[i][1]];let j=es.findIndex(x=>x[0]===a0&&x[1]===a1);if(j<0){j=es.findIndex(x=>x[1]===a0&&x[0]===a1);q.eo[i]=1;}q.ep[i]=j;}return q;}
function encode(q){const a=solved.slice();for(let i=0;i<8;i++)for(let k=0;k<3;k++)a[cf[i][(k+q.co[i])%3]]=cs[q.cp[i]][k];for(let i=0;i<12;i++)for(let k=0;k<2;k++)a[ef[i][k^q.eo[i]]]=es[q.ep[i]][k];return a;}
function mul(a,b){const q=unit();for(let i=0;i<8;i++){q.cp[i]=a.cp[b.cp[i]];q.co[i]=(a.co[b.cp[i]]+b.co[i])%3;}for(let i=0;i<12;i++){q.ep[i]=a.ep[b.ep[i]];q.eo[i]=a.eo[b.ep[i]]^b.eo[i];}return q;}
function inv(a){const q=unit();for(let i=0;i<8;i++){q.cp[a.cp[i]]=i;q.co[a.cp[i]]=(3-a.co[i])%3;}for(let i=0;i<12;i++){q.ep[a.ep[i]]=i;q.eo[a.ep[i]]=a.eo[i];}return q;}
function transform(v,mat){return mat.map(row=>row[0]*v[0]+row[1]*v[1]+row[2]*v[2]);}
function mapper(mat){return geo.map(g=>index.get([...transform(g.slice(0,3),mat),...transform(g.slice(3),mat)].join()));}
function conjugate(a,map){const fm=normals.map(n=>{const k=index.get([...n,...n].join());return Math.floor(map[k]/9);});const out=Array(54);for(let i=0;i<54;i++)out[map[i]]=faces[fm[faces.indexOf(a[i])]];return out;}
const mp=[];
for(let f=0;f<6;f++){
 const axis=normals[f].findIndex(x=>x),sign=normals[f][axis];const p=geo.map(g=>{if(g[axis]!==sign)return geo.indexOf(g);let a=g.slice(0,3),n=g.slice(3);function rot(v){const w=v.slice(),u=(axis+1)%3,z=(axis+2)%3;w[u]=sign*v[z];w[z]=-sign*v[u];return w;}return index.get([...rot(a),...rot(n)].join());});
 const a=Array(54);for(let i=0;i<54;i++)a[p[i]]=solved[i];const q=decode(a);mp.push(q,mul(q,q),mul(mul(q,q),q));
}
const p2=[0,1,2,4,7,9,10,11,13,16];
const choose=Array.from({length:13},()=>new Int32Array(5));for(let n=0;n<=12;n++){choose[n][0]=1;for(let k=1;k<=4;k++)choose[n][k]=n?choose[n-1][k]+choose[n-1][k-1]:0;}
function tw(q){let v=0;for(let i=0;i<7;i++)v=v*3+q.co[i];return v;}
function fl(q){let v=0;for(let i=0;i<11;i++)v=v*2+q.eo[i];return v;}
const masks=[],maskRank=new Int16Array(4096);for(let m=0;m<4096;m++){let k=0,v=0;for(let i=0;i<12;i++)if(m>>i&1)v+=choose[i][++k];if(k===4){masks[v]=m;maskRank[m]=v;}}
function sl(q){let m=0;for(let i=0;i<12;i++)if(q.ep[i]>=8)m|=1<<i;return 494-maskRank[m];}
function setTw(q,v){let s=0;for(let i=6;i>=0;i--){s+=q.co[i]=v%3;v=v/3|0;}q.co[7]=(3-s%3)%3;}
function setFl(q,v){let s=0;for(let i=10;i>=0;i--){s^=q.eo[i]=v&1;v>>=1;}q.eo[11]=s;}
function setSl(q,v){let a=0,b=8,m=masks[494-v];for(let i=0;i<12;i++)q.ep[i]=m>>i&1?b++:a++;}
const fact=[1];for(let i=1;i<=12;i++)fact[i]=fact[i-1]*i;
function rank(a,start,n,base=0){let v=0;for(let i=0;i<n-1;i++){let k=0;for(let j=i+1;j<n;j++)if(a[start+j]<a[start+i])k++;v=v*(n-i)+k;}return v;}
function unrank(a,start,n,v,base=0){const left=Array.from({length:n},(_,i)=>i+base);for(let i=0;i<n;i++){const f=fact[n-1-i],k=v/f|0;v%=f;a[start+i]=left.splice(k,1)[0];}}
function moveTable(n,moves,set,get){const t=new Uint16Array(n*moves.length),a=unit(),b=unit();for(let i=0;i<n;i++){set(a,i);for(let m=0;m<moves.length;m++){const r=mp[moves[m]];for(let j=0;j<8;j++){b.cp[j]=a.cp[r.cp[j]];b.co[j]=(a.co[r.cp[j]]+r.co[j])%3;}for(let j=0;j<12;j++){b.ep[j]=a.ep[r.ep[j]];b.eo[j]=a.eo[r.ep[j]]^r.eo[j];}t[i*moves.length+m]=get(b);}}return t;}
const all=Array.from({length:18},(_,i)=>i);
const tm=moveTable(2187,all,setTw,tw),fm=moveTable(2048,all,setFl,fl),sm=moveTable(495,all,setSl,sl);
const cm=moveTable(40320,p2,(q,v)=>unrank(q.cp,0,8,v),q=>rank(q.cp,0,8));
const em=moveTable(40320,p2,(q,v)=>unrank(q.ep,0,8,v),q=>rank(q.ep,0,8));
const pm=moveTable(24,p2,(q,v)=>unrank(q.ep,8,4,v,8),q=>rank(q.ep,8,4));
function pdb(a,na,b,nb,nm){const size=na*nb,d=new Uint8Array(size);d.fill(255);const queue=new Uint32Array(size);let head=0,tail=1;d[0]=0;while(head<tail){const v=queue[head++],x=v/nb|0,y=v%nb,dep=d[v]+1;for(let m=0;m<nm;m++){const w=a[x*nm+m]*nb+b[y*nm+m];if(d[w]===255){d[w]=dep;queue[tail++]=w;}}}if(tail!==size)throw Error('Disconnected PDB '+tail+'/'+size);return d;}
const ts=pdb(tm,2187,sm,495,18),fsP=pdb(fm,2048,sm,495,18),tf=pdb(tm,2187,fm,2048,18),cp=pdb(cm,40320,pm,24,10),ep=pdb(em,40320,pm,24,10);
function get(t,i){return t[i];}
function h1(t,f,s){return Math.max(get(ts,t*495+s),get(fsP,f*495+s),get(tf,t*2048+f),get(tf,st[8][t]*2048+(sf[8][f]^so[8][s])));}
function h2(c,e,s){return Math.max(get(cp,c*24+s),get(ep,e*24+s));}
// D4h: signed permutations of x/z and an independent y reflection.
const mats=[],sym=[];for(let swap=0;swap<2;swap++)for(const x of [1,-1])for(const z of [1,-1])for(const y of [1,-1]){const m=swap?[[0,0,x],[0,y,0],[z,0,0]]:[[x,0,0],[0,y,0],[0,0,z]];mats.push(m);sym.push(mapper(m));}
const mt=sym.map(map=>mp.map(move=>{const a=decode(conjugate(encode(move),map));return mp.findIndex(q=>JSON.stringify(q)===JSON.stringify(a));}));
const st=[],sf=[],ss=[],so=[];
for(let k=0;k<16;k++){
 st[k]=new Uint16Array(2187);sf[k]=new Uint16Array(2048);ss[k]=new Uint16Array(495);so[k]=new Uint16Array(495);
 for(let v=0;v<2187;v++){const q=unit();setTw(q,v);st[k][v]=tw(decode(conjugate(encode(q),sym[k])));}
 for(let v=0;v<2048;v++){const q=unit();setFl(q,v);sf[k][v]=fl(decode(conjugate(encode(q),sym[k])));}
 for(let v=0;v<495;v++){const q=unit();setSl(q,v);const a=decode(conjugate(encode(q),sym[k]));ss[k][v]=sl(a);so[k][v]=fl(a);}
}
const group=sym.map(a=>sym.map(b=>sym.findIndex(c=>c.every((v,i)=>v===a[b[i]]))));
function same(a,b){return ['cp','co','ep','eo'].every(k=>a[k].every((v,i)=>v===b[k][i]));}
function oracle(){let count=0;function check(q){for(let k=0;k<16;k++){const a=decode(conjugate(encode(q),sym[k]));if(st[k][tw(q)]!==tw(a)||(sf[k][fl(q)]^so[k][sl(q)])!==fl(a)||ss[k][sl(q)]!==sl(a))throw Error('Sym coordinate '+k);for(let m=0;m<18;m++){if(mt[k][m]<0||!same(decode(conjugate(encode(mul(q,mp[m])),sym[k])),mul(a,mp[mt[k][m]])))throw Error('Sym move');count++;}}}check(unit());for(let m=0;m<18;m++){check(mp[m]);for(let n=0;n<18;n++)check(mul(mp[m],mp[n]));}let long=unit();for(let i=0;i<100;i++){long=mul(long,mp[(i*13+i*i)%18]);check(long);}for(let a=0;a<16;a++)for(let b=0;b<16;b++)if(group[a][b]<0)throw Error('Sym group');return count;}
const oracleCount=process.argv.includes('--oracle')?oracle():0;
const views=[mapper([[1,0,0],[0,1,0],[0,0,1]]),mapper([[0,-1,0],[1,0,0],[0,0,1]]),mapper([[1,0,0],[0,0,1],[0,-1,0]])];
const viewMove=views.map(map=>mp.map(move=>mp.findIndex(q=>same(q,decode(conjugate(encode(move),map))))));
const opts=process.argv.slice(2),audit=opts.includes('--audit'),onlyOracle=opts.includes('--oracle');
if(opts.includes('--analyze')){const hist=Array.from({length:16},()=>[0,0,0]),w=new Uint16Array(2187);for(let i=0;i<10000;i++){const t=i*739%2187,f=i*533%2048,s=i*233%495,b=get(tf,t*2048+f);for(let k=0;k<16;k++){const h=get(tf,st[k][t]*2048+(sf[k][f]^so[k][s]));hist[k][Math.sign(h-b)+1]++;}}console.log(hist);process.exit(0);}if(onlyOracle){console.log('symmetry oracle passed',oracleCount,'move conjugations; group closed');process.exit(0);}
const suffix=Array.from({length:6},()=>new Map()),power=[1,18,324,5832,104976,1889568,34012224];
const sk=new Uint32Array(1<<21),sh=new Uint32Array(1<<21),sc=new Uint32Array(1<<22),sn=new Uint32Array(1<<22);let suffixCount=0;
function suffixSlot(key){let h=key^(key>>>16);h=Math.imul(h,0x7feb352d);h^=h>>>15;let i=h&((1<<21)-1);while(sk[i]&&sk[i]!==key+1)i=(i+1)&((1<<21)-1);return i;}
function suffixList(t,f,s,d){const key=(t*2048+f)*495+s;if(d<6)return suffix[d].get(key);const slot=suffixSlot(key);let i=sh[slot];if(!i)return undefined;const list=[];while(i){list.push(sc[i]);i=sn[i];}return list.sort((a,b)=>a-b);}
function buildSuffix(t,f,s,depth,code,next){
 if(depth===6){const key=(t*2048+f)*495+s,slot=suffixSlot(key);sk[slot]=key+1;const i=++suffixCount;if(i>=sc.length)throw Error("Suffix capacity");sc[i]=code;sn[i]=sh[slot];sh[slot]=i;return;}
 if(depth){const key=(t*2048+f)*495+s,old=suffix[depth].get(key);if(old)old.push(code);else suffix[depth].set(key,[code]);}

 for(let m=0;m<18;m++){const face=m/3|0;if(!depth&&(face===0||face===3||m%3===1))continue;if(depth&&(face===next||(face>=3&&next===face-3)))continue;const nt=tm[t*18+m],nf=fm[f*18+m],ns=sm[s*18+m];if(!nt&&!nf&&!ns)continue;buildSuffix(nt,nf,ns,depth+1,((m/3|0)*3+2-m%3)*power[depth]+code,face);}
}
buildSuffix(0,0,0,0,0,-1);for(let d=1;d<=5;d++)for(const a of suffix[d].values())a.sort((a,b)=>a-b);
const twistRep=[],twistRank=new Int16Array(2187),twistSym=[];
for(let t=0;t<2187;t++){let v=2187;for(let k=0;k<16;k++)v=Math.min(v,st[k][t]);if(v===t){twistRank[t]=twistRep.length;twistRep.push(t);}twistSym[t]=[];for(let k=0;k<16;k++)if(st[k][t]===v)twistSym[t].push(k);}
function nearKey(t,f,s){let v=Infinity;const ks=twistSym[t];for(let j=0;j<ks.length;j++){const k=ks[j],w=(sf[k][f]^so[k][s])*495+ss[k][s];if(w<v)v=w;}return twistRank[st[ks[0]][t]]*2048*495+v;}
const near=new Uint8Array(Math.ceil(twistRep.length*2048*495/8));
function markNear(v){const i=v>>>3,b=1<<(v&7);if(near[i]&b)return false;near[i]|=b;return true;}
const nearQueue=new Uint32Array(1<<19);let nearTail=1,nearHead=0,nearCount=1;markNear(0);
for(let depth=0;depth<7;depth++){const end=nearTail;while(nearHead<end){const v=nearQueue[nearHead++],s=v%495,u=(v-s)/495,f=u%2048,t=twistRep[(u-f)/2048];for(let m=0;m<18;m++){const w=nearKey(tm[t*18+m],fm[f*18+m],sm[s*18+m]);if(markNear(w)){nearCount++;if(depth<6){if(nearTail===nearQueue.length)throw Error('Near capacity');nearQueue[nearTail++]=w;}}}}}
function within7(t,f,s){const v=nearKey(t,f,s);return near[v>>>3]>>(v&7)&1;}
const path1=new Int8Array(32),path2=new Int8Array(32);let permA=new Uint8Array(20),permB=new Uint8Array(20);
let total=0,phase1nodes=0,phase2nodes=0,leaves=0,ttLook=0,ttHit=0;
function forbidden(face,last){return face===last||(last>=3&&face===last-3);}
function norm(seq){let a=seq.slice(),changed=true;while(changed){changed=false;for(let i=0;i<a.length;i++){let j=i+1;if(j<a.length&&Math.floor(a[i]/3)!==Math.floor(a[j]/3)&&Math.floor(a[i]/3)%3===Math.floor(a[j]/3)%3)j++;if(j<a.length&&Math.floor(a[i]/3)===Math.floor(a[j]/3)){const p=(a[i]%3+a[j]%3+2)%4,f=a[i]/3|0;a.splice(j,1);if(p)a[i]=f*3+p-1;else a.splice(i,1);changed=true;break;}}}return a;}
const budget=Number(opts.find(x=>x.startsWith('--budget='))?.split('=')[1]||7000000);
const maxDepth=Number(opts.find(x=>x.startsWith('--depth='))?.split('=')[1]||13);
function solveView(job,allow){const owner=job.owner,root=job.cube;let used=0,call2=0,cut=false,foundLeaf=false;const prefixA=new Uint8Array(20),prefixB=new Uint8Array(20);
 function dfs2(c,e,s,d,last,ply){if(++used>allow||++call2>30000){cut=true;return false;}phase2nodes++;if(h2(c,e,s)>d)return false;if(!d)return c===0&&e===0&&s===0;for(let j=0;j<10;j++){const m=p2[j],f=m/3|0;if(forbidden(f,last))continue;path2[ply]=m;if(dfs2(cm[c*10+j],em[e*10+j],pm[s*10+j],d-1,f,ply+1))return true;if(cut)return false;}return false;}
 function leaf(ply,last,start=0,prefix=null){used+=25;leaves++;foundLeaf=true;if(prefix)permA.set(prefix);else{permA.set(root.cp);permA.set(root.ep,8);}for(let i=start;i<ply;i++){const m=mp[path1[i]];for(let j=0;j<8;j++)permB[j]=permA[m.cp[j]];for(let j=0;j<12;j++)permB[8+j]=permA[8+m.ep[j]];const z=permA;permA=permB;permB=z;}const max=Math.min(18,owner.best.length-1-ply),s=rank(permA,16,4),c=rank(permA,0,8);if(cp[c*24+s]>max)return;const e=rank(permA,8,8);call2=0;for(let d=h2(c,e,s);d<=max;d++){cut=false;if(dfs2(c,e,s,d,last,0)){let seq=[...path1.slice(0,ply),...path2.slice(0,d)];seq=seq.map(m=>viewMove[job.axis].indexOf(m));if(job.inverse)seq=seq.reverse().map(m=>(m/3|0)*3+2-m%3);seq=norm(seq);if(seq.length<owner.best.length){let q0=owner.cube;for(const m of seq)q0=mul(q0,mp[m]);if(!same(q0,unit()))throw Error('Candidate invalid');owner.best=seq;job.gains++;if(audit)console.error(owner.id,'view',job.axis*2+job.inverse,'best',seq.length,'p1',ply,'nodes',total+used);}return;}if(cut)return;}}
 function dfs1(t,f,s,d,last,ply){if(++used>allow)return 2;phase1nodes++;if(d===7&&!within7(t,f,s))return 0;if(!d){if(t===0&&f===0&&s===0){leaf(ply,last);return 1;}return 0;}if(t===0&&f===0&&s===0)return 0;
 if(d<=6){const list=suffixList(t,f,s,d);if(!list)return 0;prefixA.set(root.cp);prefixA.set(root.ep,8);for(let i=0;i<ply;i++){const m=mp[path1[i]];for(let j=0;j<8;j++)prefixB[j]=prefixA[m.cp[j]];for(let j=0;j<12;j++)prefixB[8+j]=prefixA[8+m.ep[j]];prefixA.set(prefixB);}let any=0;for(const code0 of list){let code=code0,face=-1,ok=true;for(let j=0;j<d;j++){const m=code/power[d-j-1]|0;code%=power[d-j-1];face=m/3|0;if(!j&&forbidden(face,last)){ok=false;break;}path1[ply+j]=m;}if(ok){leaf(ply+d,face,ply,prefixA);any=1;if(used>allow)return 2;}}return any;}


 let any=0;for(let m=0;m<18;m++){const face=m/3|0;if(forbidden(face,last))continue;path1[ply]=m;const nt=tm[t*18+m],nf=fm[f*18+m],ns=sm[s*18+m];if((d===8&&!within7(nt,nf,ns))||ts[nt*495+ns]>=d||fsP[nf*495+ns]>=d||tf[nt*2048+nf]>=d||tf[st[8][nt]*2048+(sf[8][nf]^so[8][ns])]>=d){used++;phase1nodes++;if(used>allow)return 2;continue;}const r=dfs1(nt,nf,ns,d-1,face,ply+1);if(r===2)return 2;any|=r;}
return any;}
 for(;job.depth<=Math.min(maxDepth,owner.best.length-2);job.depth++){
const r=dfs1(tw(root),fl(root),sl(root),job.depth,-1,0);if(r===2)break;
 }
 total+=used;return used;}
if(opts.includes('--stats')){console.log('near7 states',nearCount,'radius6 sequences',suffixCount,suffix.map(m=>[m.size,[...m.values()].reduce((a,b)=>a+b.length,0)]),process.memoryUsage());process.exit(0);}
const input=process.env.MAKEFUN_INPUT_DIR||'/input',output=process.env.MAKEFUN_OUTPUT_DIR||'/output';
const ids=fs.readdirSync(input).filter(x=>fs.existsSync(input+'/'+x+'/cube.txt')).sort();
const cubes=ids.map(id=>{const a=fs.readFileSync(input+'/'+id+'/cube.txt','utf8').trim().split(''),colors=normals.map((_,i)=>a[i*9+4]);const mapped=a.map(ch=>faces[colors.indexOf(ch)]);const cube=decode(mapped);const owner={id,cube,best:Array(40).fill(0),jobs:[]};for(let axis=0;axis<3;axis++)for(let inverse=0;inverse<2;inverse++){let q=decode(conjugate(mapped,views[axis]));if(inverse)q=inv(q);owner.jobs.push({owner,cube:q,axis,inverse,depth:h1(tw(q),fl(q),sl(q)),gains:0});}return owner;});
for(const c of cubes){for(const job of c.jobs){solveView(job,1000000);if(c.best.length<40)break;}if(c.best.length===40)solveView(c.jobs[0],20000000);}
for(const c of cubes)for(const job of c.jobs)solveView(job,1500000);
const priority=cubes.slice().sort((a,b)=>b.best.length-a.best.length||a.id.localeCompare(b.id)).slice(0,2);
for(const c of priority)for(const job of c.jobs)solveView(job,budget);
fs.mkdirSync(output,{recursive:true,mode:0o755});fs.chmodSync(output,0o755);
for(const c of cubes){if(c.best.length===40)throw Error('No solution '+c.id);const dir=output+'/'+c.id;fs.mkdirSync(dir,{recursive:true,mode:0o755});fs.chmodSync(dir,0o755);fs.writeFileSync(dir+'/solution.txt',c.best.map(m=>faces[m/3|0]+['','2',"'"][m%3]).join(' ')+'\n',{mode:0o644});fs.chmodSync(dir+'/solution.txt',0o644);}
if(audit)console.error(JSON.stringify({lengths:cubes.map(c=>c.best.length),total,phase1nodes,phase2nodes,leaves,ttLook,ttHit,memory:process.memoryUsage(),jobs:cubes.map(c=>c.jobs.map(j=>[j.depth,j.gains]))}));
