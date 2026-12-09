import re
src=open('orig_figS2.py').read()
# v2 tweak: raise each node's title/isotopologue line by 10 px so the bar value
# labels (which sit above the tallest bar) no longer clip the subtitle.
src=src.replace('ybase-BH-30','ybase-BH-40').replace('ybase-BH-18','ybase-BH-28')
# v2 tweak: nudge the leucine key-figure block right so it clears the last node's subtitle
for t in ['Leucine feeds the sterol precursor pool',
          'Mitochondrial HMG-CoA (M+5) is absent, so the',
          'measured 3HMG-CoA is cytosolic. Its M+2 and the',
          '3HB-CoA M+3 are both K27M-enhanced in DIPGXIII.']:
    src=src.replace(f'x="900" y="{{Y-104}}" class="keyfig">{t}', f'x="920" y="{{Y-104}}" class="keyfig">{t}')
    for k in ['keyfig3']:
        for dy in ['Y-86','Y-72','Y-58']:
            src=src.replace(f'x="900" y="{{{dy}}}" class="{k}">{t}', f'x="920" y="{{{dy}}}" class="{k}">{t}')
ns={}
exec(src,ns)
lanes=''.join(ns['out'])          # original three quantified lanes, y 32..772
panel_a=open('svga.txt').read()
OFF=706
svg=f'''<svg viewBox="0 0 1180 {OFF+790}" xmlns="http://www.w3.org/2000/svg" role="img" aria-label="BCAA carbon atom map and quantified three-branch enrichment">
<defs>
<marker id="ah" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" class="ahead"/></marker>
<marker id="ahb" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" class="aheadb"/></marker>
<marker id="pah" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="6.5" markerHeight="6.5" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" class="ahead"/></marker>
</defs>
{panel_a}
<g transform="translate(0,{OFF})">
<text x="16" y="4" class="palab">b</text>
<text x="38" y="4" class="sec">What actually arrives, K27M vs KO<tspan class="secsub" dx="10">enrichment of the skeleton isotopologue at each node of panel a</tspan></text>
{lanes}
</g>
</svg>'''
open('svg2v2.txt','w').write(svg)
print('assembled',len(svg))
