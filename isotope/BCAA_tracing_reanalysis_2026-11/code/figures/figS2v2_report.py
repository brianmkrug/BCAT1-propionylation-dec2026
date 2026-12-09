svg=open('svg2v2.txt').read()
body=f'''<div class="wrap">
<header>
<h1>BCAA carbon atom map, with what actually arrives</h1>
<p class="lede">Figure S2, second version. Panel a traces every carbon of valine, isoleucine and leucine from the free amino acid to its terminal acyl-CoA, in the style of Green et al.'s adipocyte figure but extended to the BCAT1 step and carried through to succinyl-CoA. Panel b is the original quantified figure, now readable node-by-node against the atom map above it.</p>
<p class="meta">Panel a: atom map, no data. Panel b: batches 240312 (Ile, Val) and 240911 (Leu), K27M vs KO, both lines, n = 5 per group.</p>
</header>
<section>
<div class="mapframe">{svg}</div>
<div class="legend"><span><span class="sw" style="background:var(--ile)"></span>carbon from the [U-¹³C] tracer</span><span><span class="sw hollow" style="border-color:var(--fg)"></span>carbon from CO₂ (unlabelled)</span><span><span class="sw" style="background:var(--muted)"></span>carbon lost as CO₂</span><span>numbers inside circles = position in the parent amino acid</span></div>
</section>
</div>'''
open('body16.html','w').write(body)
open('page16.html','w').write('<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">'+open('head16.html').read()+'</head><body>'+body+'</body></html>')
print('ok')
