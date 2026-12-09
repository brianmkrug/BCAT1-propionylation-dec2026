const {chromium}=require('playwright');const fs=require('fs');
const P='/tmp/claude-0/-home-claude/382ff8bb-5525-59d4-8fe7-f7f58739e6ab/scratchpad';
const SRC=P+'/s2v2/page17.html';
const OUT=process.argv[2];           // scratch stem first, real stem after review
const PROPS=['fill','stroke','stroke-width','stroke-dasharray','font-family','font-size','font-weight','font-style','text-anchor','opacity','letter-spacing'];
(async()=>{const b=await chromium.launch();
 const pg=await b.newPage({viewport:{width:1320,height:1500},deviceScaleFactor:2.2,colorScheme:'light'});
 await pg.goto('file://'+SRC); await pg.waitForTimeout(1400);
 const f=await pg.$('.mapframe svg');
 await f.screenshot({path:OUT+'.png'});
 const svg=await pg.evaluate((props)=>{const s=document.querySelector('.mapframe svg');const c=s.cloneNode(true);
   const a=s.querySelectorAll('*'),d=c.querySelectorAll('*');
   for(let i=0;i<a.length;i++){const cs=getComputedStyle(a[i]);
     props.forEach(p=>{const v=cs.getPropertyValue(p); if((v&&v!=='none')||p==='fill') d[i].setAttribute(p,v);});
     d[i].removeAttribute('class');}
   c.setAttribute('xmlns','http://www.w3.org/2000/svg'); return c.outerHTML;},PROPS);
 fs.writeFileSync(OUT+'.svg','<?xml version="1.0" encoding="UTF-8"?>\n'+svg);
 await pg.pdf({path:OUT+'_report.pdf',width:'1380px',height:'1700px',printBackground:true});
 await pg.screenshot({path:OUT+'_report.png',fullPage:true});
 await b.close(); console.log('exported ->',OUT);})();
