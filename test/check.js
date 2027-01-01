const assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path');
const src=['torus','braids','eight','weaving','cycle','books','render'].map(n=>fs.readFileSync(path.join(__dirname,'..','src',n+'.js'),'utf8')).join('\n');
const {models,getModel,value,transport,sheet}=new Function(src+';return {models,getModel,value,transport,sheet}')();
const tau=Math.PI*2;
function checkTopology(m,mesh){
  const n=mesh.points.length,edges=new Map(),link=new Map(),adj=Array.from({length:n},()=>[]);
  for(const [a,b,c] of mesh.faces){
    for(const [u,v] of [[a,b],[b,c],[c,a]]){
      const key=Math.min(u,v)*n+Math.max(u,v),sign=u<v?1:-1;
      if(edges.has(key)){assert.equal(edges.get(key),-sign,'two opposite incidences');edges.set(key,0)}
      else edges.set(key,sign);
      adj[u].push(v);adj[v].push(u);
    }
  }
  assert.equal(n-edges.size+mesh.faces.length,2-2*m.genus-m.b);
  const stack=[0],seen=new Set();
  while(stack.length){const i=stack.pop();if(!seen.has(i)){seen.add(i);stack.push(...adj[i])}}
  assert.equal(seen.size,n);
  for(const [key,d] of edges)if(d){
    const x=Math.floor(key/n),y=key%n;
    const a=d>0?x:y,b=d>0?y:x;
    assert(!link.has(a));link.set(a,b);
    assert(Math.hypot(...value(m,mesh.points[a]))<1e-7,'edge on knot');
  }
  let b=0;
  while(link.size){
    const start=link.keys().next().value;
    let j=start;
    do{const t=link.get(j);assert(link.delete(j));j=t}while(j!==start);
    b++;
  }
  assert.equal(b,m.b);
}
const gap=(p,q)=>Math.hypot(...p.map((x,i)=>x-q[i]));
for(const m of models){
  getModel(m);assert.equal(m.knot.length,m.b);
  for(const r of m.knot)for(const p of r)assert(Math.hypot(...value(m,p))<1e-10);
  let pageError=0,loopError=0,maxGap=0;
  for(let i=0;i<16;i++){
    const theta=i*tau/16,mesh=sheet(m,theta,i%2===1);
    checkTopology(m,mesh);
    for(const p of mesh.points){
      assert(Math.abs(Math.hypot(...p)-1)<1e-9);
      const [x,y]=value(m,p);
      const X=-x*Math.cos(theta)-y*Math.sin(theta),Y=x*Math.sin(theta)-y*Math.cos(theta);
      pageError=Math.max(pageError,Math.abs(Y),-X);
    }
  }
  for(let i=0;i<=180;i++){
    const theta=i*tau/180,{line,dot}=transport(m,theta);
    for(let j=0;j<line.length;j++)maxGap=Math.max(maxGap,gap(line[j],line[(j+1)%line.length]));
    for(const p of line.concat([dot])){
      assert(Math.abs(Math.hypot(...p)-1)<1e-9);
      const [x,y]=value(m,p);
      assert(Math.hypot(x,y)>1e-5);
      loopError=Math.max(loopError,Math.abs(Math.atan2(x*Math.sin(theta)-y*Math.cos(theta),-x*Math.cos(theta)-y*Math.sin(theta))));
    }
  }
  console.log(m.id,'page residual',pageError,'loop phase error',loopError,'largest sample gap',maxGap);
  assert(pageError<1e-4);
  assert(loopError<.001);
  assert(maxGap<.055);
  if(m.order){
    const start=transport(m,0);
    for(let i=1;i<=m.order;i++){
      const end=transport(m,tau*i);
      assert.equal(gap(start.dot,end.dot)<1e-8,i===m.order,'first return of marked point');
      if(i===m.order||(m.p===2&&2*i===m.order)){
        for(const p of start.line)assert(end.line.some(q=>gap(p,q)<1e-6),'loop returns as an unoriented set');
      }
    }
  }
}
// After three turns on the trefoil z changes sign and w stays fixed.
// The sampled chord then runs in reverse. Check the orientation of all
// three pairs of loops as well as the oriented return at six turns.
const trefoil=getModel(models.find(m=>m.id==='trefoil'));
for(let i=0;i<3;i++){
  const start=transport(trefoil,i*tau).line,reverse=transport(trefoil,(i+3)*tau).line;
  assert.equal(reverse.length,start.length);
  for(const [j,p] of start.entries()){
    assert(gap(p,reverse[(start.length-j)%start.length])<1e-8,'trefoil reversal');
  }
}
const initial=transport(trefoil,0).line,returned=transport(trefoil,6*tau).line;
for(const [j,p] of initial.entries())assert(gap(p,returned[j])<1e-8,'oriented trefoil return');

// For the figure-eight the expected winding pairs are powers of the
// return matrix [[2,1],[1,1]] applied to the initial class (1,0).
// Measure both entries by counting signed crossings on the 3D page.
const expected=[[1,0],[2,1],[5,3],[13,8],[34,21],[89,55]];
// The second entry is the intersection with the initial cycle itself.
// This is a transverse coordinate in a neighbourhood of the cycle.
// On Im F = yD - vE = 0, the pair (D,v) is parallel to (E,y). On the
// cycle x>0 and (D,v)=(0,0), but (E,y) never vanishes there. Testing
// just v alone would be singular at the two points with y=0.
function verifyFigureEight(m){
  const paths=theta=>transport(m,theta).line,L=1.08;
  function transverse([x,y,u,v]){
    const r=u*u+v*v,D=3*x*x-y*y-9/16*L*L*r*r;
    const E=1.5*L*L*r*u*x+L**3/8*r*u*(u*u-v*v);
    return -(E*D+y*v);
  }
  for(const [j,[,want]] of expected.entries()){
    if(j===0)continue; // At turn zero the two curves coincide.
    const line=paths(j*tau);
    let sum=0;
    for(let i=0;i<line.length;i++){
      const p=line[i],q=line[(i+1)%line.length],a=transverse(p),b=transverse(q);
      const [A,B]=m.engine.field(p);
      assert(A<-.02&&Math.abs(Math.atan2(B,-A))<.001);
      if((a<0)===(b<0))continue;
      const t=a/(a-b),[x,y,u,v]=p.map((c,k)=>c+(q[k]-c)*t);
      const D=3*x*x-y*y-9/16*L*L*(u*u+v*v)**2;
      if(x>0 && Math.abs(D)<.1 && Math.abs(v)<.1)sum+=Math.sign(b-a);
    }
    assert.equal(sum,want,'figure-eight algebraic intersection after '+j+' turns');
  }
}
// The proper arc from the figure-eight construction (w>0) gives the
// other winding number. In complex coordinates X+iY=z/(L|w|²) it goes
// from 1 down the real axis to -sqrt(3)/4, then along the branch
// 3X²-Y²=9/16, Y>0 to the knot. Locally Im F = yD - vE. A transverse
// coordinate on the real arm is Dv+Ey, on the second arm -(ED+yv).
// At their corner E<0, so max joins them with consistent coorientation.
function verifyArc(m){
  const L=1.08;
  function side([x,y,u,v]){
    const r=u*u+v*v,D=3*x*x-y*y-9/16*L*L*r*r;
    const E=1.5*L*L*r*u*x+L**3/8*r*u*(u*u-v*v);
    const a=D*v+E*y,b=-(E*D+y*v);
    return x<-.25*L*r?Math.max(a,b):a;
  }
  for(const [j,[want]] of expected.entries()){
    const line=transport(m,j*tau).line;
    let sum=0;
    for(let i=0;i<line.length;i++){
      const p=line[i],q=line[(i+1)%line.length],a=side(p),b=side(q);
      if((a<0)===(b<0))continue;
      const t=a/(a-b),[x,y,u,v]=p.map((c,k)=>c+(q[k]-c)*t);
      if(u<=0||Math.abs(v)>.04)continue;
      const X=x/(L*u*u),Y=y/(L*u*u),D=3*X*X-Y*Y-9/16;
      const onArm=X>-.44&&X<1&&Math.abs(Y)<.03;
      const onBranch=X>-.51&&X<-.40&&Y>-.025&&Math.abs(D)<.065;
      if(onArm||onBranch)sum+=Math.sign(b-a);
    }
    assert.equal(sum,want,'figure-eight proper arc intersection after '+j+' turns');
  }
}
const figureEight=getModel(models.find(m=>m.id==='eight'));
assert.equal(figureEight.limit,expected.length-1);
verifyFigureEight(figureEight);
verifyArc(figureEight);
console.log('Passed trefoil orientation and figure-eight 3D intersection checks');
for(const m of models.filter(m=>m.numeric)){
  let error=0,gap=0,mod=Infinity;
  for(let i=0;i<=m.limit*60;i++){
    const a=tau*i/60,line=transport(m,a).line;
    for(const [j,p] of line.entries()){
      const [x,y]=value(m,p);
      mod=Math.min(mod,Math.hypot(x,y));
      error=Math.max(error,Math.abs(Math.atan2(x*Math.sin(a)-y*Math.cos(a),-x*Math.cos(a)-y*Math.sin(a))));
      gap=Math.max(gap,Math.hypot(...p.map((x,k)=>x-line[(j+1)%line.length][k])));
    }
  }
  console.log(m.id,'turns',m.limit,'max phase',error,'gap',gap,'min modulus',mod);
  assert(mod>.005 && error<.001 && gap<.055);
}
