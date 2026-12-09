const {chromium}=require('playwright');const fs=require('fs');
const P='/tmp/claude-0/-home-claude/382ff8bb-5525-59d4-8fe7-f7f58739e6ab/scratchpad';
const SRC=P+'/schema/page14.html';
const NAMES=['Fig_S14_K27M_vs_KO_differentiation_composition','Fig_S15_isoleucine_branch_K27M_vs_KO_DM'];
const PROPS=['fill','stroke','stroke-width','stroke-dasharray','font-family','font-size','font-weight','font-style','text-anchor','opacity','letter-spacing'];
(async()=>{const b=await chromium.launch();
 for(const th of ['light','dark']){
  const pg=await b.newPage({viewport:{width:1280,height:1200},deviceScaleFactor:2,colorScheme:th});
  await pg.goto('file://'+SRC); await pg.waitForTimeout(1300);
  const f=await pg.$$('.mapframe svg');
  for(let i=0;i<f.length;i++) await f[i].screenshot({path:`${P}/export/figures/${NAMES[i]}${th==='dark'?'_dark':''}.png`});
  if(th==='light'){
   const svgs=await pg.evaluate((props)=>{const out=[];
     document.querySelectorAll('.mapframe svg').forEach(svg=>{const clone=svg.cloneNode(true);
       const src=svg.querySelectorAll('*'),dst=clone.querySelectorAll('*');
       for(let i=0;i<src.length;i++){const cs=getComputedStyle(src[i]);
         props.forEach(p=>{const v=cs.getPropertyValue(p); if((v&&v!=='none')||p==='fill') dst[i].setAttribute(p,v);});
         dst[i].removeAttribute('class');}
       clone.setAttribute('xmlns','http://www.w3.org/2000/svg'); out.push(clone.outerHTML);});
     return out;},PROPS);
   svgs.forEach((s,i)=>fs.writeFileSync(`${P}/export/figures/${NAMES[i]}.svg`,'<?xml version="1.0" encoding="UTF-8"?>\n'+s));
   await pg.pdf({path:`${P}/export/reports/Fig_S14_S15_K27M_vs_KO_DM_report.pdf`,width:'1340px',height:'1700px',printBackground:true});
   await pg.screenshot({path:`${P}/export/reports/Fig_S14_S15_K27M_vs_KO_DM_report.png`,fullPage:true});
  }
  await pg.close();
 }
 await b.close(); console.log('exported');})();
