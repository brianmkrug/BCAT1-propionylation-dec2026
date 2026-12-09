const {chromium}=require('playwright');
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
(async()=>{
 const b=await chromium.launch();
 for(const [f,name] of JOBS){
   for(const [scheme,suf] of [['light',''],['dark','_dark']]){
     const pg=await b.newPage({viewport:{width:1280,height:1200},deviceScaleFactor:2,colorScheme:scheme});
     await pg.goto('file://'+P+'/'+f);
     await pg.waitForTimeout(1400);
     // full report page
     if(scheme==='light') await pg.screenshot({path:`${P}/export/reports/${name}_report.png`,fullPage:true});
     // each svg panel
     const els=await pg.$$('.mapframe svg');
     for(let i=0;i<els.length;i++){
       const tag = els.length>1 ? `_panel${i+1}` : '';
       await els[i].screenshot({path:`${P}/export/figures/${name}${tag}${suf}.png`});
     }
     await pg.close();
   }
   console.log('done',name);
 }
 await b.close();
})();
