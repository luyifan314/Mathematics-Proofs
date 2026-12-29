/* The band is a schematic parametrised surface, not the isometric construction in the proof. */
(()=>{
 const c=document.querySelector('canvas[data-band]');
 if(c){
  const ctx=c.getContext('2d'), btn=[...document.querySelectorAll('[data-twists]')];
  let k=3,angle=-0.26,axis=.49,drag;
  function draw(){
   const {cos,sin,PI,abs,min,max}=Math;
   const W=c.clientWidth,H=c.clientHeight;
   if(!W||!H)return;
   const density=max(2,min(window.devicePixelRatio||1,3));
   c.width=W*density;c.height=H*density;
   const N=336, count=29, R=1, width=.407;
   const pts=[], bands=[];
   let x0=99,x1=-99,y0=99,y1=-99;
   function pt(t,v){
    const b=t*k/2+angle, r=R+v*cos(b);
    const x=r*cos(t), y=r*sin(t), z=v*sin(b);
    const py=y*sin(axis)+z*cos(axis),d=z*sin(axis)-y*cos(axis);
    const px=x*.991+py*.134,yy=-x*.134+py*.991;
    x0=min(x0,px);x1=max(x1,px);y0=min(y0,yy);y1=max(y1,yy);
    return [px,yy,d];
   }
   for(let i=0;i<=N;i++){
    const t=i*2*PI/N;
    pts.push([pt(t,-width),pt(t,width)]);
   }
   const sc=min((W-8)/(x1-x0),(H-8)/(y1-y0));
   const delta=[W*.5-(x1+x0)*sc*.5,H*.5-(y1+y0)*sc*.5];
   for(const p of pts)for(const a of p){a[0]=a[0]*sc+delta[0];a[1]=a[1]*sc+delta[1]}
   for(let i=0;i<N;i++)bands.push(i);
   bands.sort((i,j)=>(pts[i][0][2]+pts[i][1][2])-(pts[j][0][2]+pts[j][1][2]));
   ctx.setTransform(density,0,0,density,0,0);
   const mix=(a,b,u)=>[a[0]+u*(b[0]-a[0]),a[1]+u*(b[1]-a[1])];
   const line=(p,q)=>{ctx.moveTo(p[0],p[1]);ctx.lineTo(q[0],q[1])};
   const join=(p,q)=>line(mix(p,q,-.11),mix(p,q,1.11));
   const ink='#183f92';
   ctx.lineJoin='round';
   for(const i of bands){
    const [a,b]=pts[i],[d,e]=pts[i+1],t=PI*(2*i+1)/N;
    const co=cos(t*k/2+angle),si=sin(t*k/2+angle);
    const normal=abs(co*sin(axis)+si*sin(t)*cos(axis));
    const shade=(1-normal)*.6+.2*(1+sin(t-.2));
    const color='rgb('+Math.round(239-shade*93)+','+Math.round(246-shade*77)+','+Math.round(255-shade*39)+')';
    ctx.beginPath();line(a,b);ctx.lineTo(e[0],e[1]);ctx.lineTo(d[0],d[1]);ctx.closePath();
    ctx.fillStyle=color;ctx.strokeStyle=color;ctx.lineWidth=1.22;ctx.fill();ctx.stroke();
    if(i%3===0){ctx.beginPath();line(a,b);ctx.lineWidth=.42;ctx.strokeStyle='rgba(17,63,156,.68)';ctx.stroke()}
    ctx.beginPath();
    for(let j=1;j<count;j++)join(mix(a,b,j/count),mix(d,e,j/count));
    ctx.lineWidth=.68;ctx.strokeStyle='rgba(26,70,160,.86)';ctx.stroke();
    ctx.beginPath();join(a,d);join(b,e);ctx.strokeStyle=ink;ctx.lineWidth=1.32;ctx.stroke();
   }
  }
  function choose(n){k=n;angle=-.26;axis=.49;btn.forEach(b=>b.setAttribute('aria-pressed',String(+b.dataset.twists===k)));draw()}
  btn.forEach(b=>b.addEventListener('click',()=>choose(+b.dataset.twists)));
  c.addEventListener('pointerdown',e=>{c.setPointerCapture(e.pointerId);drag={x:e.clientX,y:e.clientY,a:angle,u:axis};});
  c.addEventListener('pointermove',e=>{if(!drag)return;angle=drag.a+(e.clientX-drag.x)*.012;axis=Math.min(1.45,Math.max(-.6,drag.u+(e.clientY-drag.y)*.009));draw()});
  c.addEventListener('lostpointercapture',()=>drag=null);
  c.addEventListener('keydown',e=>{if(e.key==='ArrowLeft')angle-=.14;else if(e.key==='ArrowRight')angle+=.14;else if(e.key==='Home')choose(k);else return;e.preventDefault();draw()});
  new ResizeObserver(draw).observe(c);draw();
 }
 const tabs=[...document.querySelectorAll('[data-filter]')],rows=[...document.querySelectorAll('[data-area]')];
 tabs.forEach(b=>b.addEventListener('click',()=>{
    const key=b.dataset.filter;
    tabs.forEach(t=>t.setAttribute('aria-pressed',String(b===t)));
    rows.forEach(r=>r.hidden=key!=='all'&&key!==r.dataset.area);
    document.getElementById('count').textContent=rows.filter(r=>!r.hidden).length;
 }));
 const jump=document.querySelector('[data-show]');
 if(jump)jump.onclick=()=>tabs[0].click();
 for(const b of document.querySelectorAll('button[data-copy]')){
   b.addEventListener('click',async()=>{
    const node=document.getElementById(b.dataset.copy),old=b.textContent;
    try{await navigator.clipboard.writeText(node.innerText);b.textContent=b.dataset.done}
    catch{const sel=window.getSelection(),r=document.createRange();r.selectNodeContents(node);sel.removeAllRanges();sel.addRange(r);b.textContent=b.dataset.manual}
    setTimeout(()=>b.textContent=old,2200)
   });
 }
})();
