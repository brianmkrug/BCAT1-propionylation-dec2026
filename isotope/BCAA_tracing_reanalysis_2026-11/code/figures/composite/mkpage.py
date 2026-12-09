import json
L=json.load(open('layout.json'))
svg=open('composite.svg').read()
head=open('../s9/head19.html').read().replace('CoA Species Composition','BCAA Composite Figure').replace('min-width:1060px','min-width:1400px')
cap=('<strong>a</strong> Carbon fate of the three BCAAs. <strong>b</strong> Enrichment at each node, K27M vs KO, one linear scale '
     'for every panel. <strong>c</strong> CoA pool composition as log&#8322; fold change K27M/KO, nine species, both lines. '
     '<strong>d</strong> Pool and labelled fraction along each BCAA branch, shNT vs shBCAT1. '
     'All descriptive text has been removed from the panels for the figure legend; panels keep only axis labels, node names, '
     'enzyme names, keys and p values.')
page=('<!doctype html><html lang="en"><head><meta charset="utf-8">'
 '<meta name="viewport" content="width=device-width,initial-scale=1">'+head+'</head><body><div class="wrap">'
 '<header><h1>BCAA composite figure</h1>'
 '<p class="lede">Figure S2 v2 (a&ndash;b) at left, Fig S9alt (c) upper right, Fig S11 (d) lower right.</p>'
 f'<p class="meta">{L["W"]:.0f} &#215; {L["H"]:.0f} units &#183; aspect {L["W"]/L["H"]:.2f} &#183; panels a/b laid out at {L["kL"]:.3f}&#215; with type scaled {1/L["kL"]:.3f}&#215; so all four panels render at one text size</p></header>'
 f'<section><div class="mapframe">{svg}</div><p class="cap">{cap}</p></section>'
 '</div></body></html>')
open('page_composite.html','w').write(page)
print('page ok')
