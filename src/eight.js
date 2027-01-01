// Phase mesher for general three-strand braid fields.
const braidEngine = (n,recipe)=>{
  const TAU=2*Math.PI,N=n+1,unit=p=>{
    const d=1/Math.sqrt(p[0]*p[0]+p[1]*p[1]+p[2]*p[2]+p[3]*p[3]);
    return [p[0]*d,p[1]*d,p[2]*d,p[3]*d];
  };
  const {field,deriv,boundaries,cycle}=recipe;
  // Freudenthal triangulation of all eight cubic facets of a four-cube.
  // Shared lattice indices and increasing coordinate directions give
  // identical diagonals on common faces. Rotate the sampling mesh slightly
  // to avoid aligning entire edges with axes of the phase map.
  const strides=[1,N,N*N,N*N*N],cap=N**4;
  const samples=new Array(cap),A=new Float64Array(cap),B=new Float64Array(cap),arg=new Float64Array(cap);
  const twist=[[0,1,.153],[2,3,.253],[0,2,.271],[1,3,.1],[0,3,-.153],[1,2,-.179]];
  for(let id=0;id<cap;id++){
    let f=id,cube=false;const p=[0,0,0,0];
    for(let i=0;i<4;i++){
      const j=f%N;f=(f-j)/N;
      if(j===0||j===n)cube=true;
      p[i]=j-n*.5;
    }
    if(!cube)continue;
    for(const [a,b,t] of twist){
      const x=p[a],y=p[b],c=Math.cos(t),s=Math.sin(t);
      p[a]=x*c-y*s;p[b]=x*s+y*c;
    }
    const v=samples[id]=unit(p),z=field(v);
    A[id]=z[0];B[id]=z[1];arg[id]=(Math.atan2(z[1],z[0])/TAU+1)%1;
  }
  // A tetrahedron can contribute only when the phase ray hits the convex
  // hull of the four sampled complex values. Use angular bins to cull it.
  const bins=96,sets=Array.from({length:bins},()=>[]);
  const tetrahedra=new Uint32Array(8*6*4*n*n*n);
  let numIndices=0;
  function add(a,b,c,d){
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
  for(let axis=0;axis<4;axis++)for(let side=0;side<=1;side++){
    const [x,y,z]=strides.filter((_,i)=>i!==axis);
    for(let i=0;i<n;i++)for(let j=0;j<n;j++)for(let k=0;k<n;k++){
      const a=side*strides[axis]*n+i*x+j*y+k*z,d=a+x+y+z;
      const lo=(axis+side)%2===0?a:d,hi=lo===a?d:a;
      // The alternating combinatorial orientations are adjusted so that
      // A,B,C,D is consistently oriented along the entire cubical shell.
      add(lo,a+x,a+x+y,hi); add(lo,a+x+z,a+x,hi);
      add(lo,a+y,a+y+z,hi); add(lo,a+x+y,a+y,hi);
      add(lo,a+z,a+x+z,hi); add(lo,a+y+z,a+z,hi);
    }
  }
  // Cases indexed by the 4-bit mask of the signs at the corners.
  const cases=[[],[0,1,0,2,0,3],[1,0,1,3,1,2],[0,2,0,3,1,3,1,2],
    [2,0,2,1,2,3],[0,3,0,1,2,1,2,3],[1,0,1,3,2,3,2,0],[3,0,3,1,3,2]];
  for(let i=8;i<16;i++)cases[i]=cases[15-i].slice().reverse();
  // Project cut points to the exact smooth sheet. Also correct the radial
  // component near F=0 to avoid sliding interface points off the knot.
  function project(p,c,s,target){
    let x=p[0],y=p[1],u=p[2],v=p[3],W=target<.06?.5+.5*Math.cos(target*Math.PI/.06):0;
    for(let i=0;i<6;i++){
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
  // An edge goes from a lattice point in one of 15 possible directions.
  // Direct lookup avoids per-frame Map allocations for the dense cut mesh.
  const dirs=new Uint8Array(cap);
  for(let i=1;i<16;i++){
    let j=0;for(let t=0;t<4;t++)if(i&(1<<t))j+=strides[t];
    dirs[j]=i;
  }
  const lookup=new Uint32Array(16*cap);
  const hits=[],edges=[];
  function page(theta){
    const bin=sets[Math.floor((theta/TAU%1+1)%1*bins)],c=Math.cos(theta),s=Math.sin(theta);
    const points=[],faces=[],poly=[],ring=[],cuts=new Map();let total=0;
    function cut(a,b){
      const key=16*Math.min(a,b)+dirs[Math.abs(a-b)];
      let id=lookup[key]-1;
      if(id<0){
        const p=samples[a],q=samples[b],h=c*B[a]-s*A[a],k=c*B[b]-s*A[b];
        const f=h/(h-k),g=1-f;
        id=total++; lookup[key]=id+1;hits[id]=key;
        let e=edges[id];if(!e)e=edges[id]=[0.,0.,0.,0.,0.,0.];
        e[0]=g*p[0]+f*q[0];e[1]=g*p[1]+f*q[1];e[2]=g*p[2]+f*q[2];e[3]=g*p[3]+f*q[3];
        e[4]=c*(g*A[a]+f*A[b])+s*(g*B[a]+f*B[b]);e[5]=-1;
      }
      return id;
    }
    function boundary(i,j){
      const key=i<j?i*1000000+j:j*1000000+i;
      let id=cuts.get(key);
      if(id===undefined){
        const a=edges[i],b=edges[j],t=a[4]/(a[4]-b[4]),r=1-t;
        id=points.length;cuts.set(key,id);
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
            b[5]=points.length;
            points.push(project(unit(b),c,s,b[4]));
          }
          poly.push(b[5]);
        }
        i=j;
      }
      for(let j=2;j<poly.length;j++)faces.push([poly[0],poly[j-1],poly[j]]);
    }
    for(let i=0;i<total;i++)lookup[hits[i]]=0;
    return {points,faces};
  }
  return {page,boundaries,field,cycle,deriv};
};
