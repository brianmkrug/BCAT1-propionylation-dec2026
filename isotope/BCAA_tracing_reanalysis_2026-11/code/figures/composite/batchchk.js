// usage: node batchchk.js f1.svg f2.svg ...   -> prints "file ok|BAD n  W H"
const {chromium}=require('playwright');const fs=require('fs');
(async()=>{const b=await chromium.launch();const pg=await b.newPage({viewport:{width:1500,height:1700}});
 const res={};
 for(const f of process.argv.slice(2)){
  await pg.setContent('<!doctype html><meta charset="utf-8"><link rel="stylesheet" href="https://fonts.googleapis.com/css2?family=Source+Serif+4:opsz,wght@8..60,500;8..60,650&family=IBM+Plex+Sans:wght@400;500;600&family=IBM+Plex+Mono:wght@400;500&display=swap"><body style="margin:0">'+fs.readFileSync(f,'utf8')+'</body>');
  await pg.waitForTimeout(700);
  res[f]=await pg.evaluate(()=>{
   const s=document.querySelector('svg');const R=s.getBoundingClientRect();
   const vb=s.getAttribute('viewBox').split(/\s+/).map(Number);const k=R.width/vb[2];
   const T=[...s.querySelectorAll('text')].map(e=>{const b=e.getBoundingClientRect();
     return {t:(e.textContent||'').trim(),x0:b.left,x1:b.right,y0:b.top,y1:b.bottom};}).filter(e=>e.x1>e.x0&&e.t!=='—');
   let n=0;
   for(let i=0;i<T.length;i++)for(let j=i+1;j<T.length;j++){
     const a=T[i],c=T[j];
     if(Math.min(a.x1,c.x1)-Math.max(a.x0,c.x0)>1.5 && Math.min(a.y1,c.y1)-Math.max(a.y0,c.y0)>4)n++;}
   const F=[...s.querySelectorAll('rect')].filter(e=>(e.getAttribute('class')||'').split(' ').includes('frame'))
            .map(e=>e.getBoundingClientRect());
   T.forEach(a=>F.forEach(f=>{
     if(Math.min(a.x1,f.right)-Math.max(a.x0,f.left)>1.5 && Math.min(a.y1,f.bottom)-Math.max(a.y0,f.top)>1.5)n++;}));
   [...s.querySelectorAll('rect')].filter(e=>/^(rem-|lab-|bar-|barout)/.test((e.getAttribute('class')||''))).forEach(e=>{
     const r=e.getBoundingClientRect(); if(!r.width)return;
     const touch=F.filter(f=>Math.min(r.right,f.right)-Math.max(r.left,f.left)>0.5 && Math.min(r.bottom,f.bottom)-Math.max(r.top,f.top)>0.5);
     if(touch.length && !touch.some(f=>r.left>=f.left-1.5&&r.right<=f.right+1.5&&r.bottom<=f.bottom+1.5))n++;});
   let x0=1e9,y0=1e9,x1=-1e9,y1=-1e9;
   s.querySelectorAll('text,rect,circle,line,path').forEach(e=>{
     if((e.getAttribute('class')||'').includes('figbg'))return; if(e.closest('defs'))return;
     const b=e.getBoundingClientRect(); if(!b.width&&!b.height)return;
     x0=Math.min(x0,(b.left-R.left)/k+vb[0]); x1=Math.max(x1,(b.right-R.left)/k+vb[0]);
     y0=Math.min(y0,(b.top-R.top)/k+vb[1]);  y1=Math.max(y1,(b.bottom-R.top)/k+vb[1]);});
   return {n, W:+(x1-x0).toFixed(1), H:+(y1-y0).toFixed(1)};});
  console.log(f, res[f].n?('BAD '+res[f].n):'ok', res[f].W, res[f].H);
 }
 fs.writeFileSync('chk.json',JSON.stringify(res)); await b.close();})();
