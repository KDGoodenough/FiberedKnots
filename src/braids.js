// Homogeneous three-braids. 'a' is a positive σ₂ and 'b' is a negative σ₁.
// In u = z/(L |w|²) use the cubic u³ − 3 a(t)² u + b(t). Its critical
// values are −2(1+zeta)e^(ipt) and 2(1−zeta)e^(−iqt), where p and q count
// the two kinds of crossings. Their phases turn strictly monotonically.
// The smaller modulus at each equal-angle event encodes the braid letter.
// We use the three words aababa (6₂), abbaab (6₃) and abbbaa (square).
// The marked loop uses two real slices special to these cyclic shifts.
function homogeneousBraid(word='aababa',L=.52,d=.42){
  const n=word.length,pi=Math.PI,period=2*pi,h=n/2,signs=[...word].map(x=>x==='a'?-1:1);
  const cumulative=[0];
  for(let i=0;i<n;i++)cumulative.push(cumulative[i]+signs[i]);
  const k=-cumulative[n]*.5;
  // Trig interpolant of the heights at the crossing events.
  const cos=[],sin=[];
  for(let j=0;j<=h;j++){
    const scale=d*((j===0||j===h)?1:2)/n;
    cos[j]=sin[j]=0;
    for(let i=0;i<n;i++){
      const a=period*(i+.5)*j/n;
      cos[j]+=scale*signs[i]*Math.cos(a);
      sin[j]+=scale*signs[i]*Math.sin(a);
    }
  }
  function exact(t){
    if(t<0)t+=period;
    const j=Math.round(n*t/period),a=h*t-pi*j,u=Math.cos(a),v=Math.sin(a);
    let z=cos[0],Z=0;
    const c=Math.cos(t),s=Math.sin(t);
    for(let m=1,x=c,y=s;m<=h;m++){
      z+=x*cos[m]+y*sin[m]; Z+=m*(x*sin[m]-y*cos[m]);
      const tmp=x*c-y*s;y=x*s+y*c;x=tmp;
    }
    const r=u*u+z*z*v*v,beta=2/3*(k*t+pi*cumulative[j]+Math.atan2(z*v,u));
    const R=3*L*L*Math.cbrt(r),X=R*Math.cos(beta),Y=R*Math.sin(beta);
    const dr=2/3*v*(h*u*(z*z-1)+z*Z*v)/r,db=2/3*(k+(h*z+u*v*Z)/r);
    const p=(j%2?-1:1)*2*L*L*L,C=p*Math.cos(k*t),S=p*Math.sin(k*t);
    const b=C*z*u-S*v,e=S*z*u+C*v,du=Z*u-h*z*v;
    return [X,Y,b,e,X*dr-Y*db,X*db+Y*dr,C*du-S*h*u-k*e,S*du+C*h*u+k*b];
  }
  // Periodic cubic Hermite table for the coefficients and their angular
  // derivatives. The table excludes the radial factor |w|⁶ of the field.
  const chunks=1536,step=period/chunks,factor=1/step;
  const table=new Float64Array(8*(chunks+1));
  for(let i=0;i<chunks;i++)table.set(exact(i*step),8*i);
  table.set(table.subarray(0,8),8*chunks);
  const out=new Float64Array(8);
  function coefficients(t){
    if(t<0)t+=period;
    const x=t*factor,l=Math.min(chunks-1,x|0),i=8*l,f=x-l,h=1-f,b=f*f*(3-2*f);
    const c=step*f*h*h,d=-step*f*f*h,e=6*f*h*factor,g=h*(1-3*f),j=f*(3*f-2);
    for(let n=0;n<4;n++){
      const m=i+n,r=table[m],s=table[m+8]-r;
      out[n]=r+b*s+c*table[m+4]+d*table[m+12];
      out[n+4]=e*s+g*table[m+4]+j*table[m+12];
    }
    return out;
  }
  function deriv(x,y,u,v){
    const r=u*u+v*v,w=r*r,g=coefficients(Math.atan2(v,u));
    const A=g[0],B=g[1],C=g[2],D=g[3],H=g[4],I=g[5],J=g[6],K=g[7];
    const a=3*(x*x-y*y)-A*w,b=6*x*y-B*w;
    const U=A*x-B*y,V=A*y+B*x;
    const M=r*(4*U+6*r*C),N=r*(4*V+6*r*D);
    const P=r*(H*x-I*y+J*r),Q=r*(H*y+I*x+K*r);
    return [x*(x*x-3*y*y)-w*(U+r*C),y*(3*x*x-y*y)-w*(V+r*D),
      a,-b,-u*M+v*P,-v*M-u*P,b,a,-u*N+v*Q,-v*N-u*Q];
  }
  function field(p){
    const x=p[0],y=p[1],u=p[2],v=p[3],g=coefficients(Math.atan2(v,u));
    const r=u*u+v*v,w=r*r;
    return [x*(x*x-3*y*y)-w*(g[0]*x-g[1]*y+r*g[2]),y*(3*x*x-y*y)-w*(g[0]*y+g[1]*x+r*g[3])];
  }
  // Continue the three roots of the cubic one sample at a time.
  const count=384,boundaries=[],visited=new Set(),roots=[];
  let [A,B,C,D]=coefficients(0);
  for(let i=0;i<3;i++){
    const a=(Math.acos(Math.max(-1,Math.min(1,C/(2*L**3))))+2*pi*i)/3;
    roots.push([2*L*Math.cos(a),0]);
  }
  for(let i=0;i<3;i++){
    if(visited.has(i))continue;
    const line=[];boundaries.push(line);
    let [x,y]=roots[i],l=i;
    while(!visited.has(l)){
      visited.add(l);
      for(let j=0;j<count;j++){
        const t=period*j/count,[A,B,C,D]=coefficients(t);
        for(let h=0;h<5;h++){
          const a=x*(x*x-3*y*y)-A*x+B*y-C,b=y*(3*x*x-y*y)-A*y-B*x-D;
          const c=3*(x*x-y*y)-A,s=6*x*y-B,r=c*c+s*s;
          x-=(a*c+b*s)/r;y-=(b*c-a*s)/r;
        }
        const q=2/(1+Math.sqrt(1+4*(x*x+y*y))),w=Math.sqrt(q);
        line.push([q*x,q*y,w*Math.cos(t),w*Math.sin(t)]);
      }
      const distance=roots.map(([X])=>Math.abs(X-x));l=distance.indexOf(Math.min(...distance));
    }
  }
  // In each selected slice, Im G = 0 on 3(Re u)²−(Im u)²=3,
  // Re u > 0. Lift one copy in each slice and join them at w=0.
  function cycle(t){
    const c=Math.cos(t),s=Math.sin(t),a=L*Math.sqrt(s*s/3+c**4),b=L*s;
    const r=2/(c*c+Math.sqrt(c**4+4*(a*a+b*b))),w=Math.abs(c)*Math.sqrt(r);
    const h=c>0?0:Math.PI*2*(k===0?2:3)/n;
    return [a*r,b*r,w*Math.cos(h),w*Math.sin(h)];
  }
  return {field,deriv,boundaries,cycle,coefficients};
}
