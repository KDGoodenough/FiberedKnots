const assert = require('node:assert/strict');
const fs=require('node:fs'), make=new Function(fs.readFileSync(require('node:path').join(__dirname,'..','src','torus.js'),'utf8')+';return makeTorusPage;')();
function dist(a,b){return Math.sqrt(a.reduce((s,x,k)=>s+(x-b[k])**2,0))}
function cprod(a,b){return [a[0]*b[0]-a[1]*b[1],a[1]*b[0]+a[0]*b[1]]}
function cpow(z,n){return Array.from({length:n}).reduce(x=>cprod(x,z),[1,0])}
const gcd=(p,q)=>q?gcd(q,p%q):p;
for(const [p,q] of [[2,3],[2,5],[2,2],[3,4],[3,3],[2,7],[4,7],[5,7],[2,9]]){
 const start=performance.now(),{points:V,faces:F,boundaries:B}=make(p,q);
 console.log(p,q,'vertices',V.length,'faces',F.length,'boundary rings',B.map(a=>a.length),performance.now()-start,'ms');
 let E=new Map(),G=new Map(),bound=new Set(B.flat()),A=[],Q=[],L=[];
 const add=(a,b)=>{if(!G.has(a)) G.set(a,new Set());G.get(a).add(b)};
 const ins=(a,b)=>{const key=a<b?a+','+b:b+','+a;if(!E.has(key))E.set(key,[]);E.get(key).push(a<b?1:-1);add(a,b);add(b,a)};
 for(const [a,b,c] of F){
   ins(a,b);ins(b,c);ins(c,a);
   const u=dist(V[a],V[b]),v=dist(V[b],V[c]),w=dist(V[c],V[a]),s=(u+v+w)/2,t=Math.sqrt(s*(s-u)*(s-v)*(s-w));
   A.push(t);Q.push(4*Math.sqrt(3)*t/(u*u+v*v+w*w));L.push(u,v,w)
 }
 assert.equal(V.length-E.size+F.length,p+q-p*q);
 assert.equal(B.length,gcd(p,q));
 let unused=new Set(V.map((_,i)=>i)),todo=[0];
 while(todo.length){let i=todo.pop(); if(!unused.has(i))continue;unused.delete(i);todo.push(...G.get(i));}
 assert.equal(unused.size,0);
 for(const l of B)for(const [i,x] of l.entries())ins(l[(i+1)%l.length],x);
 for(const vals of E.values())assert(vals.length===2&&vals[0]+vals[1]===0);
 let err=0;
 for(const [i,P] of V.entries()){
   const [u,v]=cpow(P.slice(0,2),p),[s,t]=cpow(P.slice(2),q);
   err=Math.max(err,Math.abs(v+t),Math.max(0,-(u+s)),Math.abs(Math.hypot(...P)-1),bound.has(i)?Math.abs(u+s):0);
   if(!bound.has(i))assert(u+s>0)
 }
 assert(err<1e-10);
 for(const Z of [A,Q,L]){
  Z.sort((a,b)=>a-b);console.log(Z===A?'area':Z===Q?'quality':'length', [0,.01,.1,.5,.9,.99,1].map(t=>Z[Math.floor((Z.length-1)*t)].toPrecision(3)).join(' '))
 }
 console.log('err',err)
}
