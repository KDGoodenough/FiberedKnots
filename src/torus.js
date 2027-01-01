/*
 * A page of arg(z^p + w^q), on |z|²+|w|²=1. Each pair of roots
 * labels two patches, one with Im z^p positive and one negative.
 * For a positive patch take a=arg z^p and b=-arg w^q, a,b>0.
 * Im F=0 gives |z|^p / |w|^q = sin b / sin a. Re F>=0 is
 * equivalent to a+b<=π, with equality on the knot.
 */
function makeTorusPage(p,q,res=30) {
  if(!Number.isInteger(p)||!Number.isInteger(q)||p<2||q<2)
    throw new RangeError("Use integer powers at least two.");
  const PI=Math.PI, {sin,cos}=Math;
  const nx=Math.max(6,Math.round(res*.8)), ny=Math.max(4,Math.round(res*.46));
  // Solve the monotone equation sin(t)^p = ratio cos(t)^q.
  function radii(ratio){
    let lo=0, hi=PI/2;
    for(let i=0;i<52;i++){
      const t=(lo+hi)*.5;
      if(sin(t)**p < ratio*cos(t)**q) lo=t;
      else hi=t;
    }
    const t=(lo+hi)*.5;
    return [sin(t),cos(t)];
  }
  // Weighted angular interpolation regularises the order-p and order-q
  // roots at the two axis vertices. x runs from the w to the z axis.
  // y=0 is the positive-real seam and y=1 is the knot.
  function chart(i,j){
    const x=i/nx, u=1-x, y=j/ny;
    if(j===0 && i===0)return [0,1,0,0];
    if(j===0 && i===nx)return [1,0,0,0];
    if(i===0)return [...radii(y**p),PI,0];
    if(i===nx)return [...radii(1/y**q),0,PI];
    if(j===ny)return [...radii(1),u*PI,x*PI];
    const A=sin(x*PI/p), B=sin(u*PI/p), C=sin(u*PI/q), D=sin(x*PI/q);
    const L=B*(u+x*y)**(q-2), R=D*(x+u*y)**(p-2);
    if(j===0) return [...radii(q*sin(PI/q)*R*A/(p*sin(PI/p)*L*C)),0,0];
    const a=p*Math.atan2(y*L*sin(PI/p),A+y*L*cos(PI/p));
    const b=q*Math.atan2(y*R*sin(PI/q),C+y*R*cos(PI/q));
    return [...radii(sin(b)/sin(a)),a,b];
  }
  const base=Array.from({length:ny+1},(_,j)=>Array.from({length:nx+1},(_,i)=>chart(i,j)));
  const points=[],faces=[],ids=new Map(),edges=new Map();
  function add(P){
    const key=P.map(v=>Math.round(v*1e10)).join(',');
    if(!ids.has(key)) {ids.set(key,points.length); points.push(P)}
    return ids.get(key);
  }
  for(let m=0;m<p;m++) for(let n=0;n<q;n++) for(const sign of [1,-1]){
    const grid=base.map(row=>row.map(([r,s,a,b])=>{
      const alpha=(2*PI*m+sign*a)/p, beta=(2*PI*n-sign*b)/q;
      return add([r*cos(alpha),r*sin(alpha),s*cos(beta),s*sin(beta)]);
    }));
    for(let j=0;j<ny;j++)for(let i=0;i<nx;i++){
      const a=grid[j][i],b=grid[j][i+1],c=grid[j+1][i+1],d=grid[j+1][i];
      const h=sign>0?[a,b,c,d]:[a,d,c,b];
      // Choose the shorter diagonal in the metric of the ambient S³.
      const distance=(i,j)=>points[i].reduce((r,x,t)=>r+(x-points[j][t])**2,0);
      if(distance(a,c)>distance(b,d))h.push(h.shift());
      faces.push([h[0],h[1],h[2]],[h[0],h[2],h[3]]);
    }
    for(let i=0;i<nx;i++){
      const a=grid[ny][i],b=grid[ny][i+1];
      if(sign>0)edges.set(b,a);else edges.set(a,b);
    }
  }
  const boundaries=[];
  while(edges.size){
    const start=edges.keys().next().value,loop=[];
    let i=start;
    do{
      if(!edges.has(i))throw new Error('Unclosed knot');
      loop.push(i);const j=edges.get(i);edges.delete(i);i=j;
    }while(i!==start);
    boundaries.push(loop);
  }
  return {points,faces,boundaries};
}
