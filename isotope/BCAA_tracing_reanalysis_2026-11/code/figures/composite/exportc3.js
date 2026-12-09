const {chromium}=require('playwright');const fs=require('fs');
const PROPS=['fill','stroke','stroke-width','stroke-dasharray','font-family','font-size','font-weight','font-style','text-anchor','opacity','fill-opacity','letter-spacing','marker-end'];
(async()=>{const L=JSON.parse(fs.readFileSync('layout3.json','utf8'));
 const b=await chromium.launch();
 for(const r of L){
  const pg=await b.newPage({viewport:{width:Math.round(r.Wu),height:Math.round(r.Hu)},deviceScaleFactor:2,colorScheme:'light'});
  await pg.setContent('<!doctype html><meta charset="utf-8"><link rel="stylesheet" href="https://fonts.googleapis.com/css2?family=Source+Serif+4:opsz,wght@8..60,500;8..60,650&family=IBM+Plex+Sans:wght@400;500;600&family=IBM+Plex+Mono:wght@400;500&display=swap"><body style="margin:0;background:#fff">'
    +fs.readFileSync(r.name+'.svg','utf8').replace(/width="[0-9.]+pt" height="[0-9.]+pt"/,'width="'+r.Wu.toFixed(1)+'" height="'+r.Hu.toFixed(1)+'"')+'</body>');
  await pg.waitForTimeout(2000);
  await (await pg.$('#'+r.name)).screenshot({path:r.name+'.png'});
  const svg=await pg.evaluate((a)=>{const s=document.querySelector('#'+a.n);const c=s.cloneNode(true);
    const x=s.querySelectorAll('*'),d=c.querySelectorAll('*');
    for(let i=0;i<x.length;i++){const cs=getComputedStyle(x[i]);
      a.p.forEach(p=>{const v=cs.getPropertyValue(p); if((v&&v!=='none')||p==='fill') d[i].setAttribute(p,v);});
      d[i].removeAttribute('class');}
    c.querySelectorAll('style').forEach(e=>e.remove());
    c.setAttribute('width',a.w.toFixed(1)+'pt'); c.setAttribute('height',a.h.toFixed(1)+'pt');
    c.setAttribute('xmlns','http://www.w3.org/2000/svg'); return c.outerHTML;},{n:r.name,p:PROPS,w:r.Wu*r.k,h:r.Hu*r.k});
  fs.writeFileSync(r.name+'.svg','<?xml version="1.0" encoding="UTF-8"?>\n'+svg);
  await pg.pdf({path:r.name+'.pdf',width:(r.Wu*r.k/72)+'in',height:(r.Hu*r.k/72)+'in',printBackground:true,
                pageRanges:'1'});
  await pg.close();
  console.log('exported',r.name, (r.Wu*r.k/72).toFixed(2)+'x'+(r.Hu*r.k/72).toFixed(2)+'in', r.pt.toFixed(2)+'pt');
 } await b.close();})();
