const {chromium}=require('playwright');
const fs=require('fs');
const P='/tmp/claude-0/-home-claude/382ff8bb-5525-59d4-8fe7-f7f58739e6ab/scratchpad';
const JOBS=[
 ['bcaa_flux_schema.html','Fig_S1_BCAA_atom_map'],
 ['bcaa_data_audit.html','Fig_S2_data_audit_three_branch'],
 ['bcat1_knockdown_destinations.html','Fig_S3_shBCAT1_destinations'],
 ['pool_and_label_paths.html','Fig_S4_pool_and_label_paths'],
 ['acylcoa_pool_composition.html','Fig_S5_acylCoA_donut_shNT_shBCAT1'],
 ['isoleucine_hplm.html','Fig_S6_isoleucine_HPLM'],
 ['coa_pool_normalisation.html','Fig_S7_CoA_pool_normalisation_HPLM'],
];
const PROPS=['fill','stroke','stroke-width','stroke-dasharray','font-family','font-size','font-weight','font-style','text-anchor','opacity','letter-spacing'];
(async()=>{
 const b=await chromium.launch();
 for(const [f,name] of JOBS){
   const pg=await b.newPage({viewport:{width:1280,height:1200},deviceScaleFactor:1,colorScheme:'light'});
   await pg.goto('file://'+P+'/'+f);
   await pg.waitForTimeout(1200);
   const svgs=await pg.evaluate((props)=>{
     const out=[];
     document.querySelectorAll('.mapframe svg').forEach(svg=>{
       const clone=svg.cloneNode(true);
       const src=svg.querySelectorAll('*'), dst=clone.querySelectorAll('*');
       for(let i=0;i<src.length;i++){
         const cs=getComputedStyle(src[i]);
         props.forEach(p=>{ const v=cs.getPropertyValue(p); if(v && v!=='none'||p==='fill') dst[i].setAttribute(p,v); });
         dst[i].removeAttribute('class');
       }
       clone.setAttribute('xmlns','http://www.w3.org/2000/svg');
       out.push(clone.outerHTML);
     });
     return out;
   },PROPS);
   svgs.forEach((s,i)=>{
     const tag = svgs.length>1 ? `_panel${i+1}` : '';
     fs.writeFileSync(`${P}/export/figures/${name}${tag}.svg`,'<?xml version="1.0" encoding="UTF-8"?>\n'+s);
   });
   await pg.pdf({path:`${P}/export/reports/${name}_report.pdf`,width:'1340px',height:'1700px',printBackground:true});
   await pg.close();
   console.log('done',name,svgs.length,'svg');
 }
 await b.close();
})();
