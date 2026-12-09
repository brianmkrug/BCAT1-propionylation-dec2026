const {chromium}=require('playwright');const fs=require('fs');
const PROPS=['fill','stroke','stroke-width','stroke-dasharray','font-family','font-size','font-weight','font-style','text-anchor','opacity','fill-opacity','letter-spacing','marker-end'];
(async()=>{const L=JSON.parse(fs.readFileSync('layout2.json','utf8'));
 const b=await chromium.launch();
 const pg=await b.newPage({viewport:{width:Math.round(L.W),height:Math.round(L.H)},deviceScaleFactor:2,colorScheme:'light'});
 await pg.setContent('<!doctype html><meta charset="utf-8"><link rel="stylesheet" href="https://fonts.googleapis.com/css2?family=Source+Serif+4:opsz,wght@8..60,500;8..60,650&family=IBM+Plex+Sans:wght@400;500;600&family=IBM+Plex+Mono:wght@400;500&display=swap"><body style="margin:0;background:#fff">'+fs.readFileSync('composite2.svg','utf8')+'</body>');
 await pg.waitForTimeout(2000);
 const el=await pg.$('#figMain2');
 await el.screenshot({path:'Fig_Main_composite2.png'});
 const svg=await pg.evaluate((props)=>{const s=document.querySelector('#figMain2');const c=s.cloneNode(true);
   const a=s.querySelectorAll('*'),d=c.querySelectorAll('*');
   for(let i=0;i<a.length;i++){const cs=getComputedStyle(a[i]);
     props.forEach(p=>{const v=cs.getPropertyValue(p); if((v&&v!=='none')||p==='fill') d[i].setAttribute(p,v);});
     d[i].removeAttribute('class');}
   c.querySelectorAll('style').forEach(e=>e.remove());
   c.setAttribute('xmlns','http://www.w3.org/2000/svg'); return c.outerHTML;},PROPS);
 fs.writeFileSync('Fig_Main_composite2.svg','<?xml version="1.0" encoding="UTF-8"?>\n'+svg);
 await pg.pdf({path:'Fig_Main_composite2.pdf',width:L.W+'px',height:L.H+'px',printBackground:true});
 await b.close();console.log('exported',L.W,'x',L.H);})();
