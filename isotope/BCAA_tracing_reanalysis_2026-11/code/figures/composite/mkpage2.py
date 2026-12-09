import json
L=json.load(open('layout2.json'))
svg=open('composite2.svg').read()
head=open('../s9/head19.html').read().replace('CoA Species Composition','BCAA Composite Figure').replace('min-width:1060px','min-width:1400px')
cap=('<strong>a</strong> Carbon fate of the three BCAAs. <strong>b</strong> Enrichment at each node, K27M vs KO, one linear scale '
     'for every panel. <strong>c</strong> CoA pool composition as log&#8322; fold change K27M/KO, nine species, both lines. '
     '<strong>d</strong> Pool and labelled fraction along each BCAA branch, shNT vs shBCAT1. '
     'All descriptive text has been removed from the panels for the figure legend; panels keep only axis labels, node names, '
     'enzyme names, keys and p values.')
page=('<!doctype html><html lang="en"><head><meta charset="utf-8">'
 '<meta name="viewport" content="width=device-width,initial-scale=1">'+head+'</head><body><div class="wrap">'
 '<header><h1>BCAA composite figure</h1>'
 '<p class="lede">a and b on the top row, c and d on the bottom.</p>'
 f'<p class="meta">{L["W"]:.0f} &#215; {L["H"]:.0f} units &#183; aspect {L["W"]/L["H"]:.2f} &#183; panel a laid out at {L["kA"]:.3f}&#215; and panel d at {L["kD"]:.3f}&#215;, with type scaled by the inverse, so all four panels render at one text size</p></header>'
 f'<section><div class="mapframe">{svg}</div><p class="cap">{cap}</p></section>'
 '</div></body></html>')
open('page_composite2.html','w').write(page)
print('page ok')
