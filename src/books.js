const TAU=2*Math.PI, PI=Math.PI, {sin,cos,sqrt,abs,hypot}=Math;
const clamp=(x,l,h)=>Math.max(l,Math.min(x,h));
const models=[
  {id:'disc',title:'Unknot',genus:0,b:1,p:1,q:0,order:1,tilt:.68,yaw:.13,roll:0},
  {id:'hopf',title:'Hopf link',genus:0,b:2,p:2,q:2,order:2,tilt:-.36,yaw:.53,roll:-.75},
  {id:'trefoil',title:'Trefoil',genus:1,b:1,p:2,q:3,order:6,tilt:-.33,yaw:.16,roll:PI/6},
  {id:'eight',repeats:2,limit:5,title:'Figure-eight',genus:1,b:1,p:3,q:0,order:null,tilt:.396,yaw:.05,roll:0},
  {id:'five',title:'Cinquefoil',genus:2,b:1,p:2,q:5,order:10,tilt:-.15,yaw:.1,roll:-PI/10},
  {id:'k62',title:'Knot 6₂',genus:2,word:'aababa',tilt:.402,yaw:.227,roll:0},
  {id:'k63',title:'Knot 6₃',genus:2,word:'abbaab',tilt:.169,yaw:2.918,roll:0},
  {id:'square',title:'Square knot',genus:2,word:'abbbaa',tilt:.639,yaw:.018,roll:0},
  {id:'weave4',title:'Weaving (3, 4)',genus:3,repeats:4,tilt:.15,yaw:-.1,roll:-.28},
  {id:'weave5',title:'Weaving (3, 5)',genus:4,repeats:5,tilt:-.17,yaw:.23,roll:.32},
  {id:'weave7',title:'Weaving (3, 7)',genus:6,repeats:7,tilt:-.17,yaw:.23,roll:.32},
  {id:'seven',title:'Septafoil',genus:3,p:2,q:7,order:14,tilt:-.14,yaw:.13,roll:PI/14},
  {id:'t34',title:'Torus (3, 4)',genus:3,p:3,q:4,order:12,tilt:-.33,yaw:.24,roll:-.32},
  {id:'t35',title:'Torus (3, 5)',genus:4,p:3,q:5,order:15,tilt:.24,yaw:.28,roll:.18}
];
for(const m of models){
  m.b??=1;
  m.numeric=!!(m.word||m.repeats);
  m.limit??=m.numeric?3:Infinity;
}
function discPage(res){
  const points=[[-1,0,0,0]],faces=[],edge=[];
  const n=4*res;
  for(let i=1;i<=res;i++){
    const t=i*.5*PI/res;
    for(let j=0;j<n;j++){
      const a=j*TAU/n,k=points.length,l=k+(j===n-1?1-n:1);
      points.push([-cos(t),0,sin(t)*cos(a),sin(t)*sin(a)]);
      if(i===1)faces.push([0,k,l]);
      else faces.push([k-n,k,l],[l,l-n,k-n]);
      if(i===res)edge.push(k);
    }
  }
  return {points,faces,boundaries:[edge]};
}
function rotate4([x,y,u,v],s,t){
  return [x*cos(s)-y*sin(s),x*sin(s)+y*cos(s),u*cos(t)-v*sin(t),u*sin(t)+v*cos(t)];
}
function spin(data,P,a){return rotate4(P,a/data.p,data.q?a/data.q:0)}
function power(x,y,q){
  let a=1,b=0;
  for(let i=0;i<q;i++){const c=x*a-y*b;b=y*a+x*b;a=c}
  return [a,b];
}
function value(m,[x,y,u,v]){
  if(m.numeric)return m.engine.field([x,y,u,v]);
  if(!m.q)return [x,y];
  const [a,b]=power(u,v,m.q);
  const [c,d]=power(x,y,m.p);return [c+a,d+b];
}
function makeEngine(m,quick){
  if(m.word){
    m.recipe??=homogeneousBraid(m.word);
    return braidEngine(quick?14:16,m.recipe);
  }
  return weavingEngine(quick?12:16,1.08,m.repeats);
}
function getModel(m){
  if(m.knot)return m;
  if(m.numeric){
    m.engine=makeEngine(m,false);m.knot=m.engine.boundaries;
  }else{
    m.mesh=m.q?makeTorusPage(m.p,m.q,m.q>3?31:36):discPage(32);
    if(m.q)m.mesh.points=m.mesh.points.map(v=>spin(m,v,PI));
    m.knot=m.mesh.boundaries.map(r=>r.map(i=>m.mesh.points[i]));
    m.mesh.level=m.mesh.points.map(v=>hypot(...value(m,v)));
  }
  return m;
}
function sheet(m,angle,quick=false){
  if(m.numeric){
    if(quick&&!m.fast)m.fast=makeEngine(m,true);
    const mesh=(quick?m.fast:m.engine).page(angle+PI);
    if(!mesh.level)mesh.level=mesh.points.map(v=>hypot(...m.engine.field(v)));
    return mesh;
  }
  if(quick&&!m.fast){
    m.fast=m.q?makeTorusPage(m.p,m.q,m.q>3?17:20):discPage(18);
    if(m.q)m.fast.points=m.fast.points.map(v=>spin(m,v,PI));
    m.fast.level=m.fast.points.map(v=>hypot(...value(m,v)));
  }
  const mesh=quick?m.fast:m.mesh;
  return {points:mesh.points.map(v=>spin(m,v,angle)),faces:mesh.faces,level:mesh.level};
}
// A closed curve in the affine Milnor fibre Z^p+W^q=1, carried to S³ by
// positive weighted dilation. W runs back and forth along a branch chord.
function curvePoint(m,t){
  if(m.id==='disc')return [-.8,0,.6*cos(t),.6*sin(t)];
  const q=m.q,a=PI/q,h=cos(a),c=cos(t),b=sin(a)*(m.p===3?(3*c-c**3)*.5:c);
  const x=h*cos(a)-b*sin(a),y=h*sin(a)+b*cos(a);
  const [X,Y]=power(x,y,q),u=1-X,v=-Y,w2=x*x+y*y,z2=abs(sin(t))<1e-12?0:hypot(u,v);
  let lo=0,hi=1;
  for(let i=0;i<37;i++){
    const k=(lo+hi)*.5;
    if((k**q*z2)**(2/m.p)+k*k*w2>1)hi=k;else lo=k;
  }
  const r=z2**(1/m.p)*hi**(q/m.p),phi=(Math.atan2(v,u)+(sin(t)<0?TAU:0))/m.p;
  return spin(m,[r*cos(phi),r*sin(phi),x*hi,y*hi],PI);
}
function transport(m,theta){
  if(m.numeric){
    m.paths??=loopPaths(m.engine,m.id==='eight');
    const line=m.paths(theta);
    return {line,dot:line[0]};
  }
  m.cycle??=Array.from({length:336},(_,i)=>spin(m,curvePoint(m,i*TAU/336),m.id==='trefoil'?TAU:0));
  return {line:m.cycle.map(p=>spin(m,p,theta)),dot:spin(m,m.cycle[48],theta)};
}
// Center the initial view on the projected knot. Keep the camera fixed
// as the angle changes, so the common boundary does not drift on screen.
function frame(m){
  if(m.frame)return m.frame;
  const P=projector(0,0,{...m,k:1,panX:0,panY:0}),pts=m.knot.flat().map(P);
  const x=pts.map(p=>p[0]),y=pts.map(p=>p[1]);
  const l=Math.min(...x),r=Math.max(...x),b=Math.max(...y),t=Math.min(...y);
  return m.frame={x:(l+r)/2,y:(b+t)/2,w:r-l,h:b-t};
}
