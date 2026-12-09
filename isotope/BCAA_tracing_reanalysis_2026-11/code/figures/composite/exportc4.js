const SRC=process.argv[2]||'figV4.svg', STEM=process.argv[3]||'Fig_V8';
const {chromium}=require('playwright');const fs=require('fs');
const {execFileSync}=require('child_process');
const PROPS=['fill','stroke','stroke-width','stroke-dasharray','font-family','font-size','font-weight','font-style','text-anchor','opacity','fill-opacity','letter-spacing','marker-end'];
(async()=>{const L=JSON.parse(fs.readFileSync('layout4.json','utf8'));
 const b=await chromium.launch();
 const pg=await b.newPage({viewport:{width:Math.round(L.W),height:Math.round(L.H)},deviceScaleFactor:2,colorScheme:'light'});
 await pg.setContent('<!doctype html><meta charset="utf-8"><link rel="stylesheet" href="https://fonts.googleapis.com/css2?family=Source+Serif+4:opsz,wght@8..60,500;8..60,650&family=IBM+Plex+Sans:wght@400;500;600&family=IBM+Plex+Mono:wght@400;500&display=swap"><body style="margin:0;background:#fff">'+fs.readFileSync(SRC,'utf8')+'</body>');
 await pg.waitForTimeout(2000);
 const el=await pg.$('#figV4');
 await el.screenshot({path:STEM+'.png'});
 let svg=await pg.evaluate((props)=>{const s=document.querySelector('#figV4');const c=s.cloneNode(true);
   const a=s.querySelectorAll('*'),d=c.querySelectorAll('*');
   for(let i=0;i<a.length;i++){const cs=getComputedStyle(a[i]);
     const isTxt=/^(text|tspan)$/i.test(a[i].tagName);
     props.forEach(p=>{
       if(/^(font-|text-anchor|letter-spacing)/.test(p) && !isTxt) return;
       const v=cs.getPropertyValue(p); if((v&&v!=='none')||p==='fill') d[i].setAttribute(p,v);});
     d[i].removeAttribute('class');}
   c.querySelectorAll('style').forEach(e=>e.remove());
   c.setAttribute('xmlns','http://www.w3.org/2000/svg'); return c.outerHTML;},PROPS);
  // Chromium serialises &#160; as the named entity &nbsp;, undefined in plain XML (no DTD),
  // which makes the file non-well-formed for Illustrator and every SVG converter.
  svg=svg.replace(/&nbsp;/g,'&#160;');
  // A leading space inside a tspan is dropped by librsvg/cairo (and some Illustrator
  // imports), closing the gap between a bold label and its light sub-label. Express the
  // gap as geometry instead of a character: dx is honoured by every renderer.
  svg=svg.replace(/(<tspan\b)([^>]*>)([\u00a0 ]+)([^<]*)(<\/tspan>)/g,
                  (m,o,a,sp,t,c)=>o+' dx="0.33em"'+a+t+c);
  fs.writeFileSync(STEM+'.svg','<?xml version="1.0" encoding="UTF-8"?>\n'+svg);
 // PDF: prefer rsvg-convert over Chromium's print path. Chromium flattens every <circle>
 // into a 32-segment bezier approximation, emitted once per fill and once per stroke, which
 // turned 462 circles into ~17k curves and made the file slow to edit in Illustrator.
 // librsvg keeps them as 4-segment arcs: ~190 curves, same live embedded text.
 let pdfBy='chromium';
 try{ execFileSync('rsvg-convert',['-f','pdf','-o',STEM+'.pdf',STEM+'.svg'],{stdio:'pipe'}); pdfBy='rsvg-convert'; }
 catch(e){ await pg.pdf({path:STEM+'.pdf',width:L.W+'px',height:L.H+'px',printBackground:true}); }
 await b.close();console.log('exported',L.W,'x',L.H,'| pdf via',pdfBy);})();
