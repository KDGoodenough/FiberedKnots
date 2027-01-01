// Orthographic camera after stereographic projection, smoothly compressing
// large radii. One projection pole is omitted. The strand is always fixed.
const pageColors=[[12,31,86],[14,157,191],[151,255,234]];
const pageOpacity=0.90;
const renderScale=2;
function projector(W,H,cam){
  const cc=cos(cam.roll),ss=sin(cam.roll),ca=cos(cam.yaw),sa=sin(cam.yaw),cb=cos(cam.tilt),sb=sin(cam.tilt);
  const K=cam.k, mx=W/2+cam.panX,my=H/2+cam.panY;
  return ([pole,z,x,y])=>{
    const d=1-pole,s=K/sqrt(Math.max(1e-8,d*(d+(1+pole)/5.76)));
    const u=(cc*x-ss*y)*s,v=(ss*x+cc*y)*s,j=z*s,l=ca*j-sa*u;
    return [mx+ca*u+sa*j,my-cb*v+sb*l,cb*l+sb*v,clamp((.997-pole)/.12,0,1)];
  };
}
function projectSheet(P,mesh,strokes){
  const pts=mesh.points.map(P),normals=new Float32Array(pts.length*3);
  for(const [a,b,c] of mesh.faces){
    const p=pts[a],q=pts[b],r=pts[c];
    if(!p||!q||!r||Math.min(p[3],q[3],r[3])<=0)continue;
    const ax=q[0]-p[0],ay=q[1]-p[1],az=q[2]-p[2],bx=r[0]-p[0],by=r[1]-p[1],bz=r[2]-p[2];
    let x=ay*bz-az*by,y=az*bx-ax*bz,z=ax*by-ay*bx;
    for(const i of [3*a,3*b,3*c]){normals[i]+=x;normals[i+1]+=y;normals[i+2]+=z}
  }
  const [low,mid,high]=pageColors;
  for(let i=0;i<pts.length;i++){
    const p=pts[i],j=i*3;
    let x=normals[j],y=normals[j+1],z=normals[j+2];
    const d=(z<0?-1:1)/Math.max(1e-9,sqrt(x*x+y*y+z*z));
    x*=d;y*=d;z*=d;
    const l=clamp(-.36*x-.74*y+.47*z,-1,1);
    const band=clamp(.64+.88*l+.12*x,0,1.52);
    const edge=(1-z)**3.6;
    const gloss=Math.max(0,-.35*x-.46*y+.815*z)**28;
    const shine=.78*edge+.54*gloss+.15*Math.max(0,.35*x+.81*y-.47*z);
    const hi=clamp(band-1+shine,0,1),base=Math.max(0,1-band)*(1-hi);
    for(let k=0;k<3;k++)p[4+k]=low[k]*base+mid[k]*(1-base-hi)+high[k]*hi;
    p[7]=strokes?mesh.level[i]*10.5:0;
    p[8]=.79+.17*edge+.04*gloss;
  }
  return {pts,mesh};
}
function raster(ctx,W,H){
  // Keep the depth and colour layers in a reusable horizontal strip.
  // Both projections and coverage still use the full image coordinates.
  const rows=Math.min(H,Math.max(1,Math.floor(1048576/W)));
  const n=W*rows,rgba=ctx.createImageData(W,rows),buffer=rgba.data;
  let first,last;
  const depth=new Float32Array(n),back=new Float32Array(n),strand=new Float32Array(n);
  const top=new Uint32Array(n),under=new Uint32Array(n),solid=new Uint32Array(n);
  const marker=new Uint8Array(n);
  const empty=-1e7;
  function clear(){
    depth.fill(empty);back.fill(empty);strand.fill(empty);marker.fill(0);
  }
  function page(geo,opacity,contours){
    const {mesh,pts}=geo;
    for(let j=0;j<mesh.faces.length;j++){
      const f=mesh.faces[j],p=pts[f[0]],q=pts[f[1]],r=pts[f[2]];
      if(Math.min(p[3],q[3],r[3])===0)continue;
      const x=p[0],y=p[1],u=q[0],v=q[1],a=r[0],b=r[1];
      const miny=Math.max(first,Math.ceil(Math.min(y,v,b))),maxy=Math.min(last,Math.floor(Math.max(y,v,b)));
      if(maxy<miny)continue;
      const minx=Math.max(0,Math.ceil(Math.min(x,u,a))),maxx=Math.min(W-1,Math.floor(Math.max(x,u,a)));
      if(maxx<minx)continue;
      const det=(u-x)*(b-y)-(a-x)*(v-y);
      if(abs(det)<1e-6)continue;
      const dx=(b-y)/det,dy=(x-a)/det,ex=(y-v)/det,ey=(u-x)/det;
      const pu=q[7]-p[7],pv=r[7]-p[7],sx=dx*pu+ex*pv,sy=dy*pu+ey*pv;
      const fw=renderScale*sqrt(sx*sx+sy*sy),vis=contours?clamp((.65-fw)*2.6,0,1):0;
      const line=Math.max(fw*1.25,.017),invline=1/line;
      for(let h=miny;h<=maxy;h++){
        let A=(minx-x)*dx+(h-y)*dy,B=(minx-x)*ex+(h-y)*ey,offset=(h-first)*W+minx;
        for(let i=minx;i<=maxx;i++,offset++,A+=dx,B+=ex){
          const C=1-A-B;
          if(A<-.00001||B<-.00001||C<-.00001)continue;
          const z=p[2]*C+q[2]*A+r[2]*B;
          if(z<back[offset]||abs(depth[offset]-z)<1e-4)continue;
          let R=C*p[4]+A*q[4]+B*r[4],G=C*p[5]+A*q[5]+B*r[5],B0=C*p[6]+A*q[6]+B*r[6];
          let l=0;
          if(vis){
            const t=p[7]+pu*A+pv*B;
            l=vis*Math.max(0,1-abs(t-Math.round(t))*invline);
            R+=(216-R)*l*.56;G+=(255-G)*l*.57;B0+=(255-B0)*l*.54;
          }
          const a0=(C*p[8]+A*q[8]+B*r[8]+l*.09)*opacity*(C*p[3]+A*q[3]+B*r[3]);
          const packed=(R|0)|((G|0)<<8)|((B0|0)<<16)|(Math.min(255,a0*255)<<24);
          if(z>depth[offset]){
            back[offset]=depth[offset];under[offset]=top[offset];top[offset]=packed;depth[offset]=z;
          }else{back[offset]=z;under[offset]=packed}
        }
      }
    }
  }
  // Rasterise the union of spherical caps swept along each segment. The
  // z-buffer resolves crossings as the model is rotated, even edge on.
  function tube(line,r,kind,closed=true){
    const rr=r*r,inv=1/r;
    for(let j=0;j<(closed?line.length:line.length-1);j++){
      const p=line[j],q=line[(j+1)%line.length];
      if(p[3]<.12||q[3]<.12)continue;
      const x=p[0],y=p[1],z=p[2],dx=q[0]-x,dy=q[1]-y,dz=q[2]-z;
      const y1=Math.max(first,Math.ceil(Math.min(y,q[1])-r)),y2=Math.min(last,Math.floor(Math.max(y,q[1])+r));
      if(y1>y2)continue;
      const s2=dx*dx+dy*dy,len=sqrt(s2+dz*dz);
      const ix=1/Math.max(1e-16,s2),v0=dz/Math.max(1e-9,len);
      const x1=Math.max(0,Math.ceil(Math.min(x,q[0])-r)),x2=Math.min(W-1,Math.floor(Math.max(x,q[0])+r));
      for(let b=y1;b<=y2;b++){
        let off=(b-first)*W+x1;
        const Y=b-y;
        for(let a=x1;a<=x2;a++,off++){
          const X=a-x;
          let t=0;
          if(s2>1e-10){
            const D=X*dy-Y*dx,d=rr-D*D*ix;
            if(d<=0)continue;
            t=clamp((X*dx+Y*dy)*ix+v0*sqrt(d*ix),0,1);
          }else if(dz>0)t=1;
          const rx=X-dx*t,ry=Y-dy*t,k=rr-rx*rx-ry*ry;
          if(k<=0)continue;
          const rz=sqrt(k),Z=z+t*dz+rz;
          if(Z<=strand[off])continue;
          strand[off]=Z;marker[off]=kind;
          const nx=rx*inv,ny=ry*inv,nz=rz*inv;
          const l=clamp(.5+.47*(-.42*nx-.77*ny+.51*nz),.03,1);
          const edge=(1-nz)**2, shine=Math.max(0,-.26*nx-.46*ny+.849*nz)**16;
          const rim=clamp(.68*edge+.89*shine,0,1);
          let R,G,B;
          if(kind===1){
            R=148+117*l;G=52+146*l;B=14+80*l;
            R+=(255-R)*rim;G+=(248-G)*rim;B+=(204-B)*rim;
          }else if(kind===2){R=249;G=38+48*l+94*rim;B=109+60*l+61*rim}
          else if(kind===3){R=254;G=198+54*l;B=244+11*rim}
          else {R=254;G=64+55*l+93*rim;B=140+39*l+65*rim}
          solid[off]=Math.min(255,R)|(G<<8)|(B<<16);
        }
      }
    }
  }
  function finish(){
    const count=(last-first+1)*W;
    for(let i=0;i<count;i++){
      const k=i*4,t=depth[i],z=strand[i],m=marker[i];
      if(z===empty&&t===empty){buffer[k+3]=0;continue}
      const rgb=solid[i];
      let R=rgb&255,G=(rgb>>8)&255,B=(rgb>>16)&255,A=1;
      if(t>z){
        const c=top[i];let a=(c>>>24)/255;
        const u=under[i],v=back[i]>z?(u>>>24)/255:0;
        if(!m){
          A=a+v*(1-a);
          if(A<.002){buffer[k+3]=0;continue}
          R=u&255;G=(u>>8)&255;B=(u>>16)&255;a/=A;
        }else{
          // Keep the knot and carried material readable through the silk.
          a*=m===1?.57:m===3?.16:.38;
          const f=1-.27*v;R*=f;G*=f;B*=f;
        }
        R+=((c&255)-R)*a;G+=(((c>>8)&255)-G)*a;B+=(((c>>16)&255)-B)*a;
      }
      buffer[k]=R;buffer[k+1]=G;buffer[k+2]=B;buffer[k+3]=A*255;
    }
    ctx.putImageData(rgba,0,first,0,0,W,last-first+1);
  }
  function draw(geo,contours,strokes){
    for(first=0;first<H;first+=rows){
      last=Math.min(H,first+rows)-1;
      clear();
      page(geo,pageOpacity,contours);
      for(const stroke of strokes)tube(...stroke);
      finish();
    }
  }
  return {draw};
}
function renderBook(ras,W,H,m,cam,options){
  const P=projector(W,H,cam),k=cam.k;
  const mesh=sheet(m,options.angle,options.quick);
  const geo=projectSheet(P,mesh,options.contours);
  const strokes=m.knot.map(ring=>[ring.map(P),clamp(k*.045,renderScale*3.2,Math.min(W,H)*.028),1]);
  if(options.reference){
    const path=options.reference.line.map(P);
    const [x,y,z,a]=P(options.reference.dot),r=Math.max(renderScale*6,k*.064);
    const circle=Array.from({length:32},(_,i)=>[x+r*cos(TAU*i/32),y+r*sin(TAU*i/32),z+r*.5,a]);
    strokes.push([circle,Math.max(renderScale*1.05,k*.009),3]);
    for(let i=0;i<path.length;i+=7)strokes.push([path.slice(i,i+5),Math.max(renderScale*1.1,k*.007),3,false]);
  }
  if(options.line?.length)strokes.push([options.line.map(P),Math.max(renderScale*1.7,k*.013),2]);
  if(options.dot){
    const d=P(options.dot);
    strokes.push([[d],Math.max(renderScale*4,k*.048),4]);
    strokes.push([[[d[0],d[1],d[2]+k*.04,d[3]]],Math.max(renderScale*2,k*.026),3]);
  }
  ras.draw(geo,options.contours,strokes);
}
