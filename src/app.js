'use strict';
const $=id=>document.getElementById(id);
const canvas=$('scene'),ctx=canvas.getContext('2d',{alpha:true});
let current=getModel(models[2]),camera={},zoom=1,angle=0,playing=false,stopAt=null;
let ras=null,W=0,H=0,dirty=false,animating=false,lastFrame=0,qualityTimer,frameRequest,safetyTimer;
let refining=false,activeTrack=false;
const pointerMap=new Map();
const gallery=$('gallery');
const neutral=()=>{camera={tilt:current.tilt,yaw:current.yaw,roll:current.roll};zoom=1};
function setZoom(z){zoom=clamp(z,.38,3.8);invalidate(true)}
function drawIcon(c,m){
  const s=128;
  c.width=s;c.height=s;
  // The larger halo suppresses only distant strands at undercrossings.
  const g=c.getContext('2d');
  const P=projector(0,0,{...m,k:1,panX:0,panY:0}),rings=m.knot.map(r=>r.map(P)),pts=rings.flat();
  const x=pts.map(p=>p[0]),y=pts.map(p=>p[1]),a=Math.min(...x),b=Math.max(...x),d=Math.min(...y),e=Math.max(...y);
  const k=102/Math.max(b-a,e-d),ink=new Float32Array(s*s),halo=new Float32Array(s*s);
  ink.fill(-1e3);halo.fill(-1e3);
  for(const r of rings)for(let j=0;j<r.length;j++){
    const p=r[j],q=r[(j+1)%r.length];
    const x=(p[0]-(a+b)/2)*k+64,y=(p[1]-(d+e)/2)*k+64;
    const dx=k*(q[0]-p[0]),dy=k*(q[1]-p[1]),steps=Math.max(1,Math.ceil(hypot(dx,dy)));
    for(let i=0;i<steps;i++){
      const u=x+dx*i/steps,v=y+dy*i/steps,z=p[2]+(q[2]-p[2])*i/steps;
      for(let xx=Math.floor(u)-8;xx<=u+8;xx++)for(let yy=Math.floor(v)-8;yy<=v+8;yy++){
        const d=(xx-u)**2+(yy-v)**2,l=yy*s+xx;
        if(d<=59)halo[l]=Math.max(halo[l],z);
        if(d<=13)ink[l]=Math.max(ink[l],z);
      }
    }
  }
  g.fillStyle='#73f2e3';
  for(let i=0;i<ink.length;i++)if(ink[i]>-999&&halo[i]-ink[i]<.38)g.fillRect(i%s,Math.floor(i/s),1,1);
}
// Draw the chooser only once. The numerical knots need just their outlines.
function buildCatalog(){
  for(const m of models){
    const button=document.createElement('button');
    button.innerHTML='<canvas aria-hidden="true"></canvas><span></span><svg aria-hidden="true"><use href="#i-check"/></svg>';
    button.querySelector('span').textContent=m.title;
    button.onclick=()=>{
      gallery.close();
      if(current!==m)selectModel(m);
    };
    m.tile=button;
    $('catalog').append(button);
    let knot=m.knot;
    if(!knot){
      if(m.word)knot=(m.recipe??=homogeneousBraid(m.word)).boundaries;
      else if(m.repeats)knot=weavingEngine(10,1.08,m.repeats).boundaries;
      else knot=getModel(m).knot;
    }
    drawIcon(button.querySelector('canvas'),{...m,knot});
  }
}
function selectModel(m){
  pause();
  if(current!==m&&current.numeric)current.paths=null;
  current=getModel(m);angle=0;neutral();scrubBase=null;
  $('name').textContent=m.title;
  canvas.setAttribute('aria-label',m.title+'. Drag to rotate and pinch or scroll to zoom.');
  invalidate();
}
function progress(el){el.style.setProperty('--t',(el.value/el.max*100)+'%')}
function atEnd(){return activeTrack&&angle>=current.limit*360-1e-6}
function turnNumber(){return Math.floor((angle+1e-7)/360)}
function within(){return angle>0&&angle%360===0?360:angle%360}
function showTrack(v){
  activeTrack=$('trace').checked=v;
  if(v&&angle>current.limit*360)angle=within();
  invalidate();
}
function updateLabels(){
  const a=within(),n=turnNumber();
  $('phase').value=a;
  const actual=a%1===.5&&!playing?a:Math.round(a);
  $('degrees').textContent=actual+'°';
  progress($('phase'));
  $('turns').hidden=!activeTrack;
  const turns=n+(n===1?' turn':' turns');
  if($('turns').textContent!==turns)$('turns').textContent=turns;
  const action=atEnd()?'Replay':'One turn';
  if($('turn').lastChild.textContent!==action){
    $('turn').lastChild.textContent=action;
    $('turn').title=atEnd()?'Start over and follow the first turn':'Animate to the next return';
  }
}
function render(quick){
  updateLabels();
  const box=canvas.getBoundingClientRect();
  const upper=$('choose').getBoundingClientRect().bottom;
  const lower=document.querySelector('footer').getBoundingClientRect().top;
  const h=Math.max(65,lower-upper),w=box.width;
  const scale=Math.min(quick?1.12:2.6,Math.max(1,window.devicePixelRatio)*(quick?1:1.36),
    Math.sqrt((quick?540000:2600000)/(box.width*box.height)));
  const width=Math.max(1,Math.round(box.width*scale)),height=Math.max(1,Math.round(box.height*scale));
  if(!ras||W!==width||H!==height){
    canvas.width=W=width;canvas.height=H=height;
    ras=raster(ctx,W,H);
  }
  const f=frame(current);
  const k=Math.min(w*(w<610?.855:.824)/f.w,h*.9/f.h)*scale*zoom;
  const cam={...camera,k,panX:-k*f.x,panY:(upper+h/2)*scale-H/2-k*f.y};
  const opt={quick,angle:(angle%360)*PI/180,contours:$('contours').checked};
  if(activeTrack){
    const mark=transport(current,angle*PI/180);
    opt.line=mark.line;opt.dot=mark.dot;
    if(within()===360)opt.reference=transport(current,0);
  }
  renderBook(ras,W,H,current,cam,opt);
}
function schedule(){
  if(animating)return;
  animating=true;
  // Coalesce pointer events. Some embedded previews throttle frame callbacks.
  frameRequest=requestAnimationFrame(tick);
  safetyTimer=setTimeout(tick,55);
}
function invalidate(quick=false){
  dirty=true;refining=quick;
  clearTimeout(qualityTimer);
  if(quick&&!playing)qualityTimer=setTimeout(()=>invalidate(),145);
  schedule();
}
function tick(){
  cancelAnimationFrame(frameRequest);clearTimeout(safetyTimer);animating=false;
  if(document.hidden)return;
  if(playing){
    const now=performance.now();
    const delta=clamp((now-lastFrame)*.001,0,.24);lastFrame=now;
    angle+=delta*45*(+$('speed').value);
    let goal=stopAt;
    if(activeTrack&&current.numeric)goal=Math.min(goal??Infinity,current.limit*360);
    if(goal!==null&&angle>=goal){angle=goal;pause()}
    dirty=true;
  }
  if(dirty){dirty=false;render(playing||refining)}
  if(playing)schedule();
}
function playIcon(){
  $('play').querySelector('use').setAttribute('href',playing?'#i-pause':'#i-play');
  $('play').setAttribute('aria-label',playing?'Pause':'Play');
}
function pause(){
  playing=false;stopAt=null;refining=false;
  playIcon();invalidate();
}
function start(target=null){
  if(atEnd())angle=0;
  stopAt=target;lastFrame=performance.now();playing=true;playIcon();schedule();
}
function oneTurn(){
  if(!activeTrack)showTrack(true);
  if(atEnd())angle=0;
  start(360*(turnNumber()+1));
}
function resetPhase(){pause();angle=0;invalidate()}
function togglePlay(){if(playing)pause();else start()}
$('play').onclick=togglePlay;$('rewind').onclick=resetPhase;$('turn').onclick=oneTurn;
let scrubBase=null;
$('phase').oninput=e=>{
  pause();
  scrubBase??=Math.max(0,Math.ceil(angle/360)-1)*360;
  angle=scrubBase+Number(e.target.value);
  invalidate(true);
};
$('phase').onchange=()=>{scrubBase=null;invalidate()};
$('contours').onchange=()=>invalidate();
$('trace').onchange=e=>showTrack(e.target.checked);
$('choose').onclick=()=>{
  pause();
  if(!$('catalog').childElementCount)buildCatalog();
  for(const m of models)m.tile.setAttribute('aria-pressed',String(m===current));
  gallery.showModal();
  gallery.scrollTop=0;
  current.tile.focus({preventScroll:true});
};
$('galleryClose').onclick=()=>gallery.close();
gallery.onclick=e=>{
  if(e.target!==gallery)return;
  const r=gallery.getBoundingClientRect();
  if(e.clientX<r.left||e.clientX>r.right||e.clientY<r.top||e.clientY>r.bottom)gallery.close();
};
$('zoomIn').onclick=()=>setZoom(zoom*1.22);
$('zoomOut').onclick=()=>setZoom(zoom/1.22);
function resetView(){neutral();invalidate()}
$('home').onclick=resetView;canvas.ondblclick=resetView;
if(!document.fullscreenEnabled)$('expand').hidden=true;
$('expand').onclick=async()=>{
  try{if(document.fullscreenElement)await document.exitFullscreen();else await document.documentElement.requestFullscreen()}
  catch{$('expand').hidden=true}
};
document.onfullscreenchange=()=>{
  $('expand').querySelector('use').setAttribute('href',document.fullscreenElement?'#i-min':'#i-max');
  $('expand').setAttribute('aria-label',document.fullscreenElement?'Exit full screen':'Full screen');
  invalidate();
};
function rotate(dx,dy){
  camera.yaw+=dx*.008;
  camera.tilt+=dy*.008;
  invalidate(true);
}
function gap(){
  const [a,b]=pointerMap.values();return a&&b?Math.max(.5,hypot(a.x-b.x,a.y-b.y)):0;
}
canvas.onpointerdown=e=>{
  canvas.setPointerCapture(e.pointerId);
  pointerMap.set(e.pointerId,{x:e.clientX,y:e.clientY});
  canvas.classList.add('drag');
};
canvas.onpointermove=e=>{
  const p=pointerMap.get(e.pointerId);if(!p)return;
  const d=gap(),x=e.clientX,y=e.clientY;
  pointerMap.set(e.pointerId,{x,y});
  if(d)setZoom(zoom*gap()/d);else rotate(x-p.x,y-p.y);
};
canvas.onlostpointercapture=canvas.onpointerup=canvas.onpointercancel=e=>{
  pointerMap.delete(e.pointerId);if(!pointerMap.size){canvas.classList.remove('drag');invalidate()}
};
canvas.addEventListener('wheel',e=>{e.preventDefault();setZoom(zoom*Math.exp(-.0014*e.deltaY*(e.deltaMode===1?15:1)))},{passive:false});
window.addEventListener('keydown',e=>{
  if(gallery.open)return;
  if(e.target.matches('input,select,button,a'))return;
  if(e.code==='Space'){togglePlay();e.preventDefault()}
  if(e.key.toLowerCase()==='r')resetView();
  if(e.key==='+'||e.key==='=')setZoom(zoom*1.15);
  if(e.key==='-')setZoom(zoom/1.15);
  if(e.key.startsWith('Arrow')){
    const d=e.key==='ArrowLeft'||e.key==='ArrowUp'?-14:14;
    if(e.key==='ArrowLeft'||e.key==='ArrowRight')rotate(d,0);else rotate(0,d);
    e.preventDefault();
  }
});
window.addEventListener('resize',()=>invalidate());
document.addEventListener('visibilitychange',()=>{lastFrame=performance.now();invalidate()});
drawIcon($('logo'),current);
selectModel(current);
