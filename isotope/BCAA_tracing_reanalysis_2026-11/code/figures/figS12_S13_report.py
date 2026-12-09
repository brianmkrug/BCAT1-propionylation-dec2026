import json
B='/tmp/claude-0/-home-claude/382ff8bb-5525-59d4-8fe7-f7f58739e6ab/scratchpad/snyder/'
D=json.load(open(B+'dm_bars.json')); N=json.load(open(B+'dm_nodes.json')); CM=json.load(open(B+'dm_cmp.json'))
S4=json.load(open(B+'s4v2_bars.json'))
def ps(p): return f'{p:.3f}' if p>=0.001 else f'{p:.1e}'.replace('e-0','e−').replace('e-','e−')
ORDER=['3HB-CoA','Glutaryl-CoA','Propionyl-CoA','Succinyl-CoA','Acetyl-CoA','CoASH','3HMG-CoA','Butyryl-CoA','Malonyl-CoA']
cm={r['met']:r for r in CM}
rows=[]
for m in ORDER:
    r=next(x for x in D if x['met']==m); c=cm[m]
    cls='g' if (r['nrm_log2FC']>0 and r['nrm_p']<0.05) else ('r' if (r['nrm_log2FC']<0 and r['nrm_p']<0.05) else 'y')
    agree=('<span class="pill y">opposite</span>' if c['kd']*c['dm']<0 and (c['kd_p']<0.05 or c['dm_p']<0.05)
           else '<span class="pill g">same direction</span>' if c['kd']*c['dm']>0 else '<span class="pill y">—</span>')
    rows.append(f'<tr><td><strong>{m.replace("-CoA","")}</strong></td><td class="num">{r["nrmSC"]:.2f} ± {r["nrmSCsem"]:.2f}</td>'
      f'<td class="num">{r["nrmDM"]:.2f} ± {r["nrmDMsem"]:.2f}</td><td class="num {cls}">{r["nrm_log2FC"]:+.2f}</td>'
      f'<td class="num">{ps(r["nrm_p"])}</td><td class="num">{r["raw_log2FC"]:+.2f}</td><td class="num">{c["kd"]:+.2f}</td><td>{agree}</td></tr>')
TAB1='\n'.join(rows)
r2=[]
for n in N:
    k=next(q for q in S4 if q['tracer']=='Iso' and q['met']==n['met'])
    r2.append(f'<tr><td><strong>{n["label"]}</strong></td><td class="num">{n["iso"]}</td>'
      f'<td class="num">{n["fracSC"]:.2f}</td><td class="num">{n["fracDM"]:.2f}</td><td class="num">{ps(n["p_frac"])}</td>'
      f'<td class="num">{k["fracKD"]:.2f}</td>'
      f'<td class="num">{n["totDM"]:.2f}</td><td class="num">{ps(n["p_tot"])}</td><td class="num">{k["totKD"]:.2f}</td></tr>')
TAB2='\n'.join(r2)
SVG12=open('svg12.txt').read(); SVG13=open('svg13.txt').read()
body=f'''<div class="wrap">
<header>
<h1>Differentiation versus stem-cell state</h1>
<p class="lede">DIPGXIII K27M in differentiation medium, where BCAT1 expression is lost, compared with the stem-cell shNT arm from the same batch and the same isoleucine tracer. Normalised to the total CoA pool throughout.</p>
<p class="meta">Batch 240911 · DIPGXIII K27M-shNT (stem cell) vs K27M-DM (differentiation) · [U-¹³C₆]isoleucine · n = 5 v 5 · Welch's t-test</p>
</header>

<section>
<h2>1 · The loading problem is worse here than for shBCAT1</h2>
<p>Total CoA in the differentiated arm is <strong>0.136 of the stem-cell arm</strong> (p = 1.5 × 10⁻⁴) — a 7.4-fold drop, against 3.3-fold for shBCAT1. Differentiated cells are fewer and far less proliferative, so the raw peak areas in this contrast are almost entirely a cell-number readout: every one of the nine species falls by 1.1 to 3.6 log₂ units before normalisation, which says nothing about metabolism.</p>
<p>Free CoASH drifts again as a share of the pool (4.64% → 3.75%, p = 2 × 10⁻⁴), so as in the shBCAT1 comparison it is not a safe reference. Total CoA is. Including the valeryl channel in the denominator moves the loading ratio from 0.136 to 0.144 and shifts no species' log₂FC by more than 0.09.</p>
<div class="mapframe">{SVG12}</div>
<div class="legend"><span><span class="sw" style="background:var(--ile);opacity:.45"></span>stem cell (shNT)</span><span><span class="sw hollow" style="border-color:var(--ile);border-style:dashed"></span>differentiation</span><span>dots = individual replicates</span><span>K = shBCAT1, D = differentiation, both vs the same shNT arm</span></div>
<p class="cap">Top: raw total CoA and free CoASH as a percentage of it. Middle: each species as a percentage of total CoA, with log₂(DM/SC) and Welch p beneath. Bottom: the two ways of removing BCAT1 plotted against a shared reference; an amber connector marks species that move in opposite directions.</p>
</section>

<section>
<h2>2 · All nine species, normalised</h2>
<div class="tbl"><table>
<thead><tr><th>Species</th><th>Stem cell (% of CoA)</th><th>Differentiation (% of CoA)</th><th>log₂FC</th><th>p</th><th>raw log₂FC</th><th>shBCAT1 log₂FC</th><th>vs shBCAT1</th></tr></thead>
<tbody>{TAB1}</tbody></table></div>
<p class="warnbox"><strong>The headline is 3HB-CoA.</strong> Its share of the pool rises <strong>3.4-fold</strong> (log₂FC +1.77, p = 3 × 10⁻⁵) — the largest move in the panel, and it is the one species whose raw fall (−1.11) is far smaller than everything else's, so the effect is visible even before normalisation. 3-hydroxybutyryl-CoA accumulating on differentiation is a ketone-body / β-oxidation signature and fits the oligodendrocyte-lineage shift you would expect. Glutaryl-CoA rises too (+0.48, p = 0.0018), as it does under shBCAT1.</p>
<p>Everything else is modest: acetyl +0.10, propionyl +0.30, succinyl +0.25, against malonyl −0.73, butyryl −0.35, 3HMG −0.32 and CoASH −0.31. These are real but small compositional shifts in a cell that has changed state entirely.</p>
<div class="okbox"><strong>The two BCAT1-loss models do not agree on pools.</strong> Across the nine species the composition profiles are essentially uncorrelated (r = −0.19), and <strong>propionyl-CoA and 3HB-CoA move in opposite directions</strong>: propionyl −0.79 under shBCAT1 but +0.30 on differentiation; 3HB −1.31 under shBCAT1 but +1.77 on differentiation. Pool composition in the differentiated arm is a differentiation phenotype, not a BCAT1 phenotype, and should not be presented as a second line of evidence for the knockdown result.</div>
</section>

<section>
<h2>3 · The isoleucine branch</h2>
<p>The labelling tells a different and much more consistent story than the pools. Enrichment is loading-independent by construction, so it is the readout that survives a 7.4-fold difference in harvest.</p>
<div class="mapframe">{SVG13}</div>
<div class="legend"><span><span class="sw" style="background:var(--ile)"></span>labelled fraction of pool</span><span><span class="sw" style="background:var(--ile);opacity:.22"></span>unlabelled remainder</span><span><span class="sw hollow" style="border-color:var(--ile)"></span>stem cell (solid)</span><span><span class="sw hollow" style="border-color:var(--ile);border-style:dashed"></span>differentiation (dashed)</span></div>
<div class="tbl"><table>
<thead><tr><th>Node</th><th>isotopologue</th><th>% labelled, SC</th><th>% labelled, DM</th><th>p</th><th>% labelled, shBCAT1</th><th>pool, DM (SC = 1)</th><th>p</th><th>pool, shBCAT1</th></tr></thead>
<tbody>{TAB2}</tbody></table></div>
<p><strong>Isoleucine carbon entry falls at every node.</strong> The C5 ester drops 33.2% → 29.1% (p = 7 × 10⁻⁴), propionyl 21.6% → 16.9% (p = 0.0026), cytosolic HMG 2.49% → 1.88% (p = 0.011); succinyl falls 3.49% → 2.47% but does not reach significance (p = 0.10). That is the same direction, and at propionyl almost exactly the same magnitude, as shBCAT1 (16.1%).</p>
<div class="okbox"><strong>This is the result worth reporting from this comparison.</strong> Two independent ways of removing BCAT1 — a hairpin in the stem-cell state, and differentiation-induced loss of expression — converge on the same propionyl-CoA enrichment: 21.6% in control, 16.1% with shBCAT1, 16.9% on differentiation. The pools diverge completely; the flux readout does not.</div>
<p class="warnbox"><strong>But note what the pool is doing.</strong> The C5 ester pool nearly doubles (×1.79, p = 3 × 10⁻⁵) while its labelled fraction falls, so the <em>absolute</em> labelled C5 actually rises (×1.57, p = 1 × 10⁻⁴) and labelled propionyl is unchanged (×0.97, p = 0.67). Isoleucine carbon is not disappearing from the branch in absolute terms — it is being diluted by a larger unlabelled C5 pool. Under shBCAT1 the labelled amount fell at every node. The two models are doing different things to the branch even though both lower enrichment.</p>
</section>

<section>
<h2>4 · What to claim, and what not to</h2>
<div class="cards">
<div class="card"><h3 class="g">Claim: enrichment falls on differentiation</h3><p>Isoleucine-derived labelling drops at the C5 ester, propionyl-CoA and cytosolic HMG-CoA, with propionyl landing at essentially the same enrichment as shBCAT1. Loading-independent, 5 v 5, one tracer, one batch.</p></div>
<div class="card"><h3 class="g">Claim: 3HB-CoA accumulates</h3><p>+1.77 log₂ (3.4×, p = 3 × 10⁻⁵) as a share of the pool, and the only species whose raw signal barely falls. A clean differentiation marker in these data, independent of the BCAT1 story.</p></div>
<div class="card"><h3 class="r">Do not claim: pools replicate the knockdown</h3><p>Propionyl-CoA's share <em>rises</em> here (+0.30, p = 0.025) where it fell under shBCAT1 (−0.79). Presenting the two together as converging pool evidence would be wrong; they converge on enrichment only.</p></div>
<div class="card"><h3 class="y">Caveat: the comparator is a transduced line</h3><p>The stem-cell arm is shNT — hairpin-transduced and selected — while the differentiation arm is, as far as these annotations show, not. The contrast therefore carries a transduction difference on top of the medium difference. The untransduced K27M stem-cell samples in this batch were given leucine, not isoleucine, so no better tracer-matched control exists in 240911.</p></div>
</div>
<p class="cap">Also in this batch and not used here: <code>KO-DM</code> with isoleucine, n = 5. If you want the K27M-vs-KO contrast <em>within</em> the differentiated state — the cleanest way to ask whether the residual isoleucine flux is K27M-dependent once BCAT1 is already down — that comparison is available and is a tracer-matched 5 v 5.</p>
<p class="warnbox">The compositional constraint applies here as everywhere in this series: the nine shares sum to 100%, so they are not independent. With a species as large as acetyl-CoA (58–62% of the pool) a small move in it forces the others. Per-species statements hold; joint statements do not.</p>
</section>

<footer><p class="cap">Source: <code>Snyder_2026summary.xlsx</code> sheet <code>240911</code> — abundances from the Sum(Peak Area) block (rows 163–237), isotopologues from the enrichment block (rows 85–159), joined on the numeric Sample #. Natural-abundance correction by non-negative least squares against the DIPGXIII unlabelled control. Scripts: <code>dm.py</code>, <code>dm_nodes.py</code>, <code>dm_cmp.py</code>.</p></footer>
</div>'''
open('body12.html','w').write(body)
head=open('head12.html').read()
open('page12.html','w').write(f'<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">{head}</head><body>{body}</body></html>')
print('page12.html',len(body))
