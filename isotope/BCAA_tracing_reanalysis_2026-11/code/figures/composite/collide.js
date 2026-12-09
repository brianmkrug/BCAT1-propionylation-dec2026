const {chromium}=require('playwright');const fs=require('fs');
(async()=>{const b=await chromium.launch();const pg=await b.newPage({viewport:{width:1500,height:1700}});
 for(const spec of process.argv.slice(2)){
  const [f,rg]=spec.split('@');
  const LO=rg&&!rg.startsWith('-')?Number(rg):null, HI=rg&&rg.startsWith('-')?Number(rg.slice(1)):null;
  await pg.setContent('<!doctype html><meta charset="utf-8"><link rel="stylesheet" href="https://fonts.googleapis.com/css2?family=Source+Serif+4:opsz,wght@8..60,500;8..60,650&family=IBM+Plex+Sans:wght@400;500;600&family=IBM+Plex+Mono:wght@400;500&display=swap"><body style="margin:0">'+fs.readFileSync(f,'utf8')+'</body>');
  await pg.waitForTimeout(1300);
  const r=await pg.evaluate(([LO,HI])=>{
   const s=document.querySelector('svg');const R=s.getBoundingClientRect();
   const vb=s.getAttribute('viewBox').split(/\s+/).map(Number);const k=R.width/vb[2];
   const T=[...s.querySelectorAll('text')].map(e=>{const b=e.getBoundingClientRect();
     return {t:(e.textContent||'').trim().slice(0,26),x0:b.left,x1:b.right,y0:b.top,y1:b.bottom};})
     .filter(e=>e.x1>e.x0)
     .filter(e=>{const t=(e.y0-R.top)/k+vb[1], b2=(e.y1-R.top)/k+vb[1];
                 if(LO!==null&&t<LO)return false; if(HI!==null&&b2>HI)return false; return true;});
   const hit=[];
   for(let i=0;i<T.length;i++)for(let j=i+1;j<T.length;j++){
     const a=T[i],c=T[j];const ox=Math.min(a.x1,c.x1)-Math.max(a.x0,c.x0),oy=Math.min(a.y1,c.y1)-Math.max(a.y0,c.y0);
     if(ox>1.5&&oy>4)hit.push([a.t,c.t,+(ox/k).toFixed(1)]);}
   const F=[...s.querySelectorAll('rect')].filter(e=>(e.getAttribute('class')||'').split(' ').includes('frame'))
            .map(e=>e.getBoundingClientRect());
   T.forEach(a=>{F.forEach(f=>{
     const ox=Math.min(a.x1,f.right)-Math.max(a.x0,f.left), oy=Math.min(a.y1,f.bottom)-Math.max(a.y0,f.top);
     if(ox>1.5&&oy>1.5)hit.push(['TEXT/FRAME',a.t,+(ox/k).toFixed(1)]);});});
   const BARS=[...s.querySelectorAll('rect')].filter(e=>/^(rem-|lab-|bar-|barout)/.test((e.getAttribute('class')||'')));
   BARS.forEach(e=>{const r=e.getBoundingClientRect(); if(!r.width)return;
     const touch=F.filter(f=>Math.min(r.right,f.right)-Math.max(r.left,f.left)>0.5 && Math.min(r.bottom,f.bottom)-Math.max(r.top,f.top)>0.5);
     if(touch.length && !touch.some(f=>r.left>=f.left-1.5&&r.right<=f.right+1.5&&r.bottom<=f.bottom+1.5))
       hit.push(['BAR/FRAME',(e.getAttribute('class')||''),+((r.right-r.left)/k).toFixed(1)]);});
   return hit;},[LO,HI]);
  console.log(spec, r.length?'COLLISIONS '+r.length:'clean', JSON.stringify(r.slice(0,8)));
 } await b.close();})();
