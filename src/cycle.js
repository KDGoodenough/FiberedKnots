// A non-separating curve in the initial figure-eight page, arg(F)=π.
// For w real, u=z/(L|w|²) satisfies 3(Re u)²−(Im u)²=9/16, Re u>0.
// Re(u³−9u/16−7/16)<0, Im=0. The limits at w=0 agree on both sides.
function eightCycle(t,L=1.08){
  const s=Math.sin(t),c=Math.cos(t),a=L*Math.sqrt((s*s+9/16*c**4)/3),b=L*s;
  const k=2/(c*c+Math.sqrt(c**4+4*(a*a+b*b)));
  return [k*a,k*b,c*Math.sqrt(k),0];
}
// The round-metric lift by itself can make very long
// backtracking folds. After each short RK4 advance we straighten the
// representative *within* its page, preserving the homology class. The
// bead marks sample zero of this smoothed curve. It is not a passive tracer.
function loopPaths(engine,isEight=false,L=1.08){
  const samples=isEight?80:120,spacing=isEight?.051:.023,amount=isEight?10:3;
  const TAU=2*Math.PI,K=L*L,J=K*L,step=TAU/samples;
  const s2=spacing*spacing;
  const cache=[];
  const dist2=(a,b)=>{
    const x=a[0]-b[0],y=a[1]-b[1],u=a[2]-b[2],v=a[3]-b[3];
    return x*x+y*y+u*u+v*v;
  };
  // Equivalent to the m=2 lemniscate field, expanded in Cartesian
  // coordinates for the many short evaluations inside the integrator.
  function fastVelocity(p,d,c=0,s=0){
    const x=p[0],y=p[1],u=p[2],v=p[3];
    const r=u*u+v*v,U=u*u-v*v,V=2*u*v;
    const a=K*(9/16)*r*r,b=K*.75*r*V;
    const A=x*(x*x-3*y*y)-a*x+b*y-J*(7/16)*r*r*U;
    const B=y*(3*x*x-y*y)-a*y-b*x-J*(1/16)*r*U*V;
    const dx=3*(x*x-y*y)-a,dy=6*x*y-b;
    const au=K*2.25*r*u,av=K*2.25*r*v;
    const bu=K*1.5*(V*u+r*v),bv=K*1.5*(V*v+r*u);
    let g=A*dy-B*dx,h=A*dx+B*dy,
      j=A*(-au*y-bu*x-J/8*(u*U*V+r*u*V+r*U*v))-B*(-au*x+bu*y-J*(7/8)*r*u*(2*U+r)),
      k=A*(-av*y-bv*x-J/8*(v*U*V-r*v*V+r*U*u))-B*(-av*x+bv*y-J*(7/8)*r*v*(2*U-r));
    const dot=g*x+h*y+j*u+k*v;
    g-=x*dot;h-=y*dot;j-=u*dot;k-=v*dot;
    const f=(A*A+B*B)/(g*g+h*h+j*j+k*k);
    d[0]=f*g;d[1]=f*h;d[2]=f*j;d[3]=f*k;
    return (c||s)?(s*A-c*B)/(c*A+s*B):0;
  }
  // The other braid fields supply ambient derivatives. Project their
  // angular gradient into the tangent plane of S³, then normalise speed.
  function generic(p,d,c=0,s=0){
    const g=engine.deriv(p[0],p[1],p[2],p[3]),A=g[0],B=g[1],f=A*A+B*B;
    let h=0,l=0;
    for(let i=0;i<4;i++){d[i]=A*g[6+i]-B*g[2+i];h+=p[i]*d[i]}
    for(let i=0;i<4;i++){d[i]-=p[i]*h;l+=d[i]*d[i]}
    for(let i=0;i<4;i++)d[i]*=f/l;
    return (c||s)?(s*A-c*B)/(c*A+s*B):0;
  }
  const velocity=isEight?fastVelocity:generic;
  const k1=[0.,0.,0.,0.],k2=k1.slice(),k3=k1.slice(),k4=k1.slice(),tmp=k1.slice();
  function normalize(p){
    const u=1/Math.sqrt(p[0]*p[0]+p[1]*p[1]+p[2]*p[2]+p[3]*p[3]);
    p[0]*=u;p[1]*=u;p[2]*=u;p[3]*=u;return p;
  }
  function stage(p,k,h,out){
    for(let i=0;i<4;i++)tmp[i]=p[i]+h*k[i];
    velocity(normalize(tmp),out);
  }
  function advance(p,h){
    const n=Math.ceil(Math.abs(h)/.04);h/=n;
    let q=[p[0],p[1],p[2],p[3]];
    for(let l=0;l<n;l++){
      velocity(q,k1);stage(q,k1,h*.5,k2);stage(q,k2,h*.5,k3);stage(q,k3,h,k4);
      for(let i=0;i<4;i++)q[i]+=h/6*(k1[i]+2*(k2[i]+k3[i])+k4[i]);
      normalize(q);
    }return q;
  }
  // One Newton update along the normalized phase gradient pulls a
  // nearby point back to the desired page on the unit three-sphere.
  function correct(p,c,s){
    const delta=velocity(normalize(p),k1,c,s);
    for(let i=0;i<4;i++)p[i]+=delta*k1[i];
    return normalize(p);
  }
  function resample(line,theta,weight){
    const n=line.length,out=[line[0]],c=-Math.cos(theta),s=-Math.sin(theta);
    for(let i=0;i<n;i++){
      const p=line[i],q=line[(i+1)%n],len=dist2(p,q);
      if(len>s2){
        const prev=line[(i+n-1)%n],next=line[(i+2)%n],l=Math.sqrt(dist2(prev,p)/len),r=Math.sqrt(dist2(q,next)/len);
        const mid=[0.,0.,0.,0.];
        // Nonuniform cubic interpolation in chord length.
        const wa=-.25/((l+r+1)*l*(l+1))*(.5+r),
          wb=.5*(.5+l)*(.5+r)/(l*(1+r)),
          wc=.5*(.5+l)*(.5+r)/((1+l)*r),
          wd=-.25/((l+r+1)*r*(r+1))*(.5+l);
        for(let j=0;j<4;j++)mid[j]=wa*prev[j]+wb*p[j]+wc*q[j]+wd*next[j];
        out.push(correct(mid,c,s));
      }
      if(i+1<n){
        if(len<s2*.08&&dist2(out[out.length-1],line[(i+2)%n])<s2*.72)continue;
        out.push(q);
      }
    }
    // Shorten bends by a few local weighted averages, projected back
    // to the current page. Fractional steps use fractional smoothing.
    const len=out.length,a=[0.,0.,0.,0.],last=a.slice(),m=a.slice();
    for(let round=0;round<amount*weight;round++){
      const w=.25*Math.min(1,amount*weight-round);
      for(let j=0;j<4;j++){a[j]=out[0][j];last[j]=out[len-1][j]}
      for(let i=0;i<len;i++){
        const q=out[i],r=i+1===len?a:out[i+1];
        for(let j=0;j<4;j++){
          m[j]=q[j]+w*(last[j]+r[j]-2*q[j]);
          last[j]=q[j];
        }
        correct(m,c,s);
        for(let j=0;j<4;j++)q[j]=m[j];
      }
    }
    return out;
  }
  function pack(line){
    const out=new Float32Array(4*line.length);
    for(let i=0;i<line.length;i++)for(let j=0;j<4;j++)out[i*4+j]=line[i][j];
    return out;
  }
  function unpack(row){
    const out=[];
    for(let i=0;i<row.length;i+=4)out.push(normalize([row[i],row[i+1],row[i+2],row[i+3]]));
    return out;
  }
  const seed=Array.from({length:220},(_,i)=>isEight?eightCycle(.39+TAU*i/220,L):engine.cycle(.39+TAU*i/220));
  let last=seed;
  cache.push(pack(last));
  const maxTurns=isEight?5:3;
  const index=theta=>Math.floor(theta/step+1e-8);
  function prepare(theta,budget=6){
    const end=performance.now()+budget,k=Math.min(maxTurns*samples,index(theta));
    while(cache.length<=k){
      const line=last.map(p=>advance(p,step));
      last=resample(line,cache.length*step,1);
      cache.push(pack(last));
      if(performance.now()>=end)break;
    }
    return cache.length>k;
  }
  function lineAt(theta){
    if(theta<1e-8)return seed;
    theta=Math.min(theta,maxTurns*TAU);
    const k=index(theta),diff=theta-k*step;
    prepare(theta,Infinity);
    const row=k===cache.length-1?last:unpack(cache[k]);
    if(diff<1e-8)return row;
    return resample(row.map(p=>advance(p,diff)),theta,diff/step);
  }
  // Optional budgeted preparation for scrubbing ahead or jumping to
  // a later turn. All checkpoints are shared with normal playback.
  lineAt.prepare=prepare;
  return lineAt;
}
