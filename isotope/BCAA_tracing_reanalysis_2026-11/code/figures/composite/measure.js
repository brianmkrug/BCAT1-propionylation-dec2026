const {chromium}=require('playwright');const fs=require('fs');
(async()=>{const b=await chromium.launch();const pg=await b.newPage({viewport:{width:1400,height:1700}});
 const out={};
 for(const spec of process.argv.slice(2)){
   const [f,sp]=spec.split('@'); const YS=sp?Number(sp):null;
   const svg=fs.readFileSync(f,'utf8');
   await pg.setContent('<!doctype html><meta charset="utf-8"><link rel="stylesheet" href="https://fonts.googleapis.com/css2?family=Source+Serif+4:opsz,wght@8..60,500;8..60,650&family=IBM+Plex+Sans:wght@400;500;600&family=IBM+Plex+Mono:wght@400;500&display=swap"><body style="margin:0">'+svg+'</body>');
   await pg.waitForTimeout(1200);
   const r=await pg.evaluate((YS)=>{
     const s=document.querySelector('svg');
     const vb=s.getAttribute('viewBox').split(/\s+/).map(Number);
     const R=s.getBoundingClientRect();
     const k=R.width/vb[2];
     let x0=1e9,y0=1e9,x1=-1e9,y1=-1e9, X0=1e9,Y0=1e9,X1=-1e9,Y1=-1e9;
     s.querySelectorAll('text,rect,circle,line,path,polygon,polyline,ellipse').forEach(e=>{
       const c=e.getAttribute('class')||'';
       if(c.includes('figbg'))return;
       if(e.closest('defs'))return;
       const bb=e.getBoundingClientRect();
       if(!bb||(!bb.width&&!bb.height))return;
       const L=(bb.left-R.left)/k+vb[0], Rr=(bb.right-R.left)/k+vb[0];
       const T=(bb.top-R.top)/k+vb[1],  B=(bb.bottom-R.top)/k+vb[1];
       if(YS!==null && T>=YS){X0=Math.min(X0,L);X1=Math.max(X1,Rr);Y0=Math.min(Y0,T);Y1=Math.max(Y1,B);return;}
       x0=Math.min(x0,L); x1=Math.max(x1,Rr); y0=Math.min(y0,T); y1=Math.max(y1,B);
     });
     const o={x0:+x0.toFixed(2),y0:+y0.toFixed(2),x1:+x1.toFixed(2),y1:+y1.toFixed(2),vb:vb};
     if(YS!==null) o.lower={x0:+X0.toFixed(2),y0:+Y0.toFixed(2),x1:+X1.toFixed(2),y1:+Y1.toFixed(2)};
     return o;
   },YS);
   out[spec]=r; console.log(spec, JSON.stringify(r), ' -> W',(r.x1-r.x0).toFixed(1),'H',(r.y1-r.y0).toFixed(1));
 }
 fs.writeFileSync('bbox.json',JSON.stringify(out,null,1));
 await b.close();})();
