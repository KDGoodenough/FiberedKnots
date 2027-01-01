// Three-strand weaving knot W(3,m) in the chart (z/(L*g),arg w).
// g=s for the original figure-eight and g=s*exp(b-b/s) otherwise,
// s=|w|². The flat factor guarantees smoothness on w=0 for any m.
const weavingEngine = (n=16,L=1.08,m=2)=>{
  if(!Number.isInteger(m)||m<2||m%3===0)throw new Error('Expected m≥2 coprime to 3');
  const TAU=2*Math.PI,K=L*L,J=K*L,beta=m===2?0:.012,unit=p=>{
    const d=1/Math.sqrt(p[0]*p[0]+p[1]*p[1]+p[2]*p[2]+p[3]*p[3]);
    return [p[0]*d,p[1]*d,p[2]*d,p[3]*d];
  };
  function scale(s){return beta===0?s:s>0?s*Math.exp(beta-beta/s):0}
  // F=z³−(a+ib)z−(C+iD).
  function field([x,y,u,v]){
    const s=u*u+v*v,h=m*Math.atan2(v,u),S=Math.sin(h),Q=Math.cos(h);
    const g=scale(s),p=K*g*g,q=J*g*g*g;
    const a=9/16*p,b=.75*p*S;
    return [x*(x*x-3*y*y)-a*x+b*y-7/16*q*Q,y*(3*x*x-y*y)-a*y-b*x-1/16*q*S*Q];
  }
  // Returns [Re F, Im F, ∇Re F, ∇Im F]. Gradients in ambient R⁴.
  function deriv(x,y,u,v){
    const s=u*u+v*v,h=m*Math.atan2(v,u),S=Math.sin(h),Q=Math.cos(h);
    const g=scale(s),p=K*g*g,q=J*g*g*g,inv=s>1e-40?1/s:0;
    const a=9/16*p,b=.75*p*S,C=7/16*q*Q,D=1/16*q*S*Q;
    const A=x*(x*x-3*y*y)-a*x+b*y-C,B=y*(3*x*x-y*y)-a*y-b*x-D;
    const dx=3*(x*x-y*y)-a,dy=6*x*y-b,dg=2*inv*(1+beta*inv);
    const R=dg*(-2*a*x+2*b*y-3*C),I=dg*(-2*a*y-2*b*x-3*D);
    const U=m*inv*(.75*p*Q*y+7/16*q*S),V=m*inv*(-.75*p*Q*x-1/16*q*(Q*Q-S*S));
    return [A,B,dx,-dy,u*R-v*U,v*R+u*U,dy,dx,u*I-v*V,v*I+u*V];
  }
  // Convert the unscaled angular chart (z0,w0) to S³, preserving the
  // ratios z/g and arg(w). Solve |z|²+|w|²=1 by monotonicity.
  function place(x,y,u,v){
    const r0=u*u+v*v,abs=Math.hypot(x,y);
    if(r0<1e-22)return [x/abs,y/abs,0,0];
    const a=abs/r0;let lo=0,hi=1;
    for(let i=0;i<48;i++){
      const s=(lo+hi)*.5;
      if(s+(a*scale(s))**2>1)hi=s;else lo=s;
    }
    const r=Math.sqrt(hi/r0),k=abs===0?0:Math.sqrt(1-hi)/abs;
    return [x*k,y*k,r*u,r*v];
  }
  function knot(t){
    const h=m*t/3;
    return place(L*Math.cos(h),.5*L*Math.sin(2*h),Math.cos(t),Math.sin(t));
  }
  // Two arcs in the initial page, arg(F)=π. On each, sin(m arg w)=0
  // and cos(m arg w)=1. They close at w=0 through the common endpoints.
  function cycle(t){
    const s=Math.sin(t),c=Math.cos(t);
    if(m===2){
      const a=L*Math.sqrt((s*s+9/16*c**4)/3),b=L*s;
      const k=2/(c*c+Math.sqrt(c**4+4*(a*a+b*b)));
      return [k*a,k*b,c*Math.sqrt(k),0];
    }
    const h=c<0?TAU/m:0,y=Math.sqrt(.75)*s;
    let lo=0,hi=c*c;
    for(let i=0;i<48;i++){
      const r=(lo+hi)*.5;
      if(r+3*K*scale(r)**2/16>c*c)hi=r;else lo=r;
    }
    const x=Math.sqrt(y*y/3+3*K*scale(hi)**2/16),w=Math.sqrt(hi);
    return [x,y,w*Math.cos(h),w*Math.sin(h)];
  }
  const count=360*m+240;
  const boundaries=[Array.from({length:count},(_,i)=>knot(3*TAU*i/count))];
  // Regard S³ as the join of the z and w circles. Mesh a single sector
  // of arg(w) and rotate its copies to preserve the m-fold symmetry.
  const Z=Math.round(n*2.7),T=n,H=Math.round(n*.78),stride=Z*(T+1),cap=(H+1)*stride;
  const samples=new Array(cap),A=new Float64Array(cap),B=new Float64Array(cap),arg=new Float64Array(cap);
  const index=(k,i,j)=>k*stride+(k>0?j*Z:0)+(k<H?i%Z:0);
  for(let k=0;k<=H;k++)for(let i=0;i<(k===H?1:Z);i++)for(let j=0;j<=(k===0?0:T);j++){
    const id=index(k,i,j),psi=Math.PI*.5*k/H,lambda=TAU*(i+.2199)/Z,t=TAU*(j+.3021)/(T*m);
    const z=k===H?0:Math.cos(psi),w=Math.sin(psi);
    const p=samples[id]=[z*Math.cos(lambda),z*Math.sin(lambda),w*Math.cos(t),w*Math.sin(t)];
    if(j===T){
      const o=index(k,i,0);A[id]=A[o];B[id]=B[o];
    }else{
      const f=field(p);A[id]=f[0];B[id]=f[1];
    }
    arg[id]=(Math.atan2(B[id],A[id])/TAU+1)%1;
  }
  const bins=96,sets=Array.from({length:bins},()=>[]);
  const tetrahedra=new Uint32Array(24*H*Z*T);
  let numIndices=0;
  function add(a,b,c,d){
    if(a===b||a===c||a===d||b===c||b===d||c===d)return;
    const p=arg[a];
    let x=arg[b]-p,y=arg[c]-p,z=arg[d]-p;
    x-=Math.round(x);y-=Math.round(y);z-=Math.round(z);
    const lo=Math.min(x,y,z,0),hi=Math.max(x,y,z,0);
    const j0=hi-lo>=.5?0:Math.floor((p+lo)*bins);
    const j1=hi-lo>=.5?bins-1:Math.floor((p+hi)*bins);
    tetrahedra[numIndices]=a;tetrahedra[numIndices+1]=b;tetrahedra[numIndices+2]=c;tetrahedra[numIndices+3]=d;
    for(let j=j0;j<=j1;j++)sets[(j+bins)%bins].push(numIndices);
    numIndices+=4;
  }
  for(let k=0;k<H;k++)for(let i=0;i<Z;i++)for(let j=0;j<T;j++){
    const a=index(k,i,j),l=index(k+1,i,j),r=index(k,i+1,j),v=index(k,i,j+1);
    const lr=index(k+1,i+1,j),lv=index(k+1,i,j+1),rv=index(k,i+1,j+1),d=index(k+1,i+1,j+1);
    add(a,l,lr,d);add(a,lv,l,d);add(a,r,rv,d);add(a,lr,r,d);add(a,v,lv,d);add(a,rv,v,d);
  }
  // Cases indexed by the 4-bit mask of the signs at the corners.
  const cases=[[],[0,1,0,2,0,3],[1,0,1,3,1,2],[0,2,0,3,1,3,1,2],
    [2,0,2,1,2,3],[0,3,0,1,2,1,2,3],[1,0,1,3,2,3,2,0],[3,0,3,1,3,2]];
  for(let i=8;i<16;i++)cases[i]=cases[15-i].slice().reverse();
  // Project cut points to the exact smooth sheet. Also correct the radial
  // component near F=0 to avoid sliding interface points off the knot.
  function project(p,c,s,target){
    let x=p[0],y=p[1],u=p[2],v=p[3],W=target<.06?.5+.5*Math.cos(target*Math.PI/.06):0;
    for(let i=0;i<3;i++){
      const g=deriv(x,y,u,v),q=c*g[1]-s*g[0],r=c*g[0]+s*g[1]-target;
      if(Math.abs(q)<1e-10 && (!W||Math.abs(r)<1e-10))break;
      let ax=c*g[6]-s*g[2],ay=c*g[7]-s*g[3],au=c*g[8]-s*g[4],av=c*g[9]-s*g[5];
      const da=x*ax+y*ay+u*au+v*av;
      ax-=x*da;ay-=y*da;au-=u*da;av-=v*da;
      const aa=ax*ax+ay*ay+au*au+av*av;
      let d=q/aa;
      if(W){
        let bx=s*g[6]+c*g[2],by=s*g[7]+c*g[3],bu=s*g[8]+c*g[4],bv=s*g[9]+c*g[5];
        const db=x*bx+y*by+u*bu+v*bv;
        bx-=x*db;by-=y*db;bu-=u*db;bv-=v*db;
        const ab=bx*ax+by*ay+bu*au+bv*av,bb=bx*bx+by*by+bu*bu+bv*bv;
        const det=aa*bb-ab*ab;
        if(det>1e-7*aa){
          const e=W*(aa*r-ab*q)/det;
          d-=ab*e/aa;
          x-=e*bx;y-=e*by;u-=e*bu;v-=e*bv;
        }
      }
      x-=d*ax;y-=d*ay;u-=d*au;v-=d*av;
      const k=1/Math.sqrt(x*x+y*y+u*u+v*v);
      x*=k;y*=k;u*=k;v*=k;
    }
    p[0]=x;p[1]=y;p[2]=u;p[3]=v;
    return p;
  }
  // Paired seam vertices are identified by their underlying cut edges
  // (cut triangles on the knot), so no floating-point welding is needed.
  const sides=new Uint8Array(cap);
  for(let i=0;i<Z;i++)sides[i]=3;
  for(let k=1;k<=H;k++)for(let i=0;i<Z;i++){
    sides[index(k,i,0)]=1;sides[index(k,i,T)]=2;
  }
  const lookup=new Map(),edges=[];
  const idKey=v=>Math.floor(v/stride)*Z+v%Z;
  function page(theta){
    const bin=sets[Math.floor((theta/TAU%1+1)%1*bins)],c=Math.cos(theta),s=Math.sin(theta);
    const points=[],faces=[],poly=[],ring=[],cuts=new Map();let total=0;
    const axis=[],left=new Map(),right=new Map();
    function seam(id,a,b,c,d){
      const mask=sides[a]&sides[b]&sides[c]&sides[d];
      if(!mask)return;
      if(mask===3){axis.push(id);return}
      const key=[...new Set([a,b,c,d].map(idKey))].sort((a,b)=>a-b).join(',');
      (mask===1?left:right).set(key,id);
    }
    function cut(a,b){
      const key=a<b?a*cap+b:b*cap+a;
      let id=lookup.get(key);
      if(id===undefined){
        const p=samples[a],q=samples[b],h=c*B[a]-s*A[a],k=c*B[b]-s*A[b];
        const f=h/(h-k),g=1-f;
        id=total++;lookup.set(key,id);
        let e=edges[id];if(!e)e=edges[id]=[0.,0.,0.,0.,0.,0.,0.,0.];
        e[0]=g*p[0]+f*q[0];e[1]=g*p[1]+f*q[1];e[2]=g*p[2]+f*q[2];e[3]=g*p[3]+f*q[3];
        e[4]=c*(g*A[a]+f*A[b])+s*(g*B[a]+f*B[b]);e[5]=-1;
        e[6]=a;e[7]=b;
      }
      return id;
    }
    function boundary(i,j){
      const key=i<j?i*1000000+j:j*1000000+i;
      let id=cuts.get(key);
      if(id===undefined){
        const a=edges[i],b=edges[j],t=a[4]/(a[4]-b[4]),r=1-t;
        id=points.length;cuts.set(key,id);seam(id,a[6],a[7],b[6],b[7]);
        points.push(project(unit([a[0]*r+b[0]*t,a[1]*r+b[1]*t,a[2]*r+b[2]*t,a[3]*r+b[3]*t]),c,s,0));
      }
      return id;
    }
    const ids=tetrahedra;
    for(let l=0;l<bin.length;l++){
      const h=bin[l];
      let mask=0;
      for(let j=0;j<4;j++){const i=ids[h+j];if(B[i]*c>A[i]*s)mask|=1<<j}
      if(!mask||mask===15)continue;
      const m=cases[mask];ring.length=0;poly.length=0;
      for(let j=0;j<m.length;j+=2)ring.push(cut(ids[h+m[j]],ids[h+m[j+1]]));
      let i=ring[ring.length-1];
      for(const j of ring){
        const a=edges[i],b=edges[j];
        if((a[4]<0)!==(b[4]<0))poly.push(boundary(i,j));
        if(b[4]>=0){
          if(b[5]===-1){
            b[5]=points.length;seam(b[5],b[6],b[7],b[6],b[7]);
            points.push(project(unit(b),c,s,b[4]));
          }
          poly.push(b[5]);
        }
        i=j;
      }
      if(poly.length===4){
        const p=points[poly[0]],q=points[poly[1]],r=points[poly[2]],t=points[poly[3]];
        let x=0,y=0;
        for(let l=0;l<4;l++){x+=(p[l]-r[l])**2;y+=(q[l]-t[l])**2}
        if(y<x)poly.push(poly.shift());
      }
      for(let j=2;j<poly.length;j++)faces.push([poly[0],poly[j-1],poly[j]]);
    }
    lookup.clear();
    const vertices=[],triangles=[],N=points.length;
    const indices=new Int32Array(m*N).fill(-1);
    for(let i=0;i<m;i++){
      const offset=N*i,sin=Math.sin(TAU*i/m),cos=Math.cos(TAU*i/m);
      if(i)for(const id of axis)indices[offset+id]=indices[id];
      for(const id of right.values())indices[offset+id]=-2;
      for(let j=0;j<N;j++)if(indices[offset+j]===-1){
        const [x,y,u,v]=points[j];
        indices[offset+j]=vertices.length;
        vertices.push([x,y,cos*u-sin*v,sin*u+cos*v]);
      }
    }
    for(let i=0;i<m;i++){
      const offset=N*i,next=N*((i+1)%m);
      for(const [key,id] of right)indices[offset+id]=indices[next+left.get(key)];
      for(const [a,b,c] of faces)triangles.push([indices[offset+a],indices[offset+b],indices[offset+c]]);
    }
    return {points:vertices,faces:triangles};
  }
  return {page,boundaries,field,cycle,deriv};
};
