import json
B='/tmp/claude-0/-home-claude/382ff8bb-5525-59d4-8fe7-f7f58739e6ab/scratchpad/snyder/'
D=json.load(open(B+'shbcat1_bars.json')); L=json.load(open(B+'figS10.json')); S4=json.load(open(B+'s4v2_bars.json'))
def ps(p): return f'{p:.3f}' if p>=0.001 else f'{p:.1e}'.replace('e-0','e−').replace('e-','e−')
ORDER=['Propionyl-CoA','3HB-CoA','CoASH','3HMG-CoA','Acetyl-CoA','Butyryl-CoA','Malonyl-CoA','Succinyl-CoA','Glutaryl-CoA']
PT={r['met']:r for r in L['pertracer']}
rows=[]
for m in ORDER:
    r=next(x for x in D if x['scope']=='pooled' and x['met']==m); p=PT[m]
    sg=[p[s][0] for s in ['Iso','Val','Leu']]
    flip=not(all(v>0 for v in sg) or all(v<0 for v in sg)); spread=max(sg)-min(sg)
    cls='r' if r['nrm_log2FC']<0 and r['nrm_p']<0.05 else ('g' if r['nrm_log2FC']>0 and r['nrm_p']<0.05 else 'y')
    verdict=('<span class="pill y">no change</span>' if r['nrm_p']>=0.05
        else '<span class="pill y">sign flips across arms</span>' if flip
        else '<span class="pill y">direction holds, size varies</span>' if spread>1.0
        else '<span class="pill r">reportable — down</span>' if r['nrm_log2FC']<0
        else '<span class="pill g">reportable — up</span>')
    rows.append(f'<tr><td><strong>{m.replace("-CoA","")}</strong></td><td class="num">{r["nrmNT"]:.2f} ± {r["nrmNTsem"]:.2f}</td>'
      f'<td class="num">{r["nrmKD"]:.2f} ± {r["nrmKDsem"]:.2f}</td><td class="num {cls}">{r["nrm_log2FC"]:+.2f}</td>'
      f'<td class="num">{ps(r["nrm_p"])}</td><td class="num">{p["Iso"][0]:+.2f} / {p["Val"][0]:+.2f} / {p["Leu"][0]:+.2f}</td><td>{verdict}</td></tr>')
TAB1='\n'.join(rows)

THREE=[('Iso','Valeryl-CoA','C5 (2-methylbutyryl)',0.244,1.243,0.932),('Iso','Propionyl-CoA','Propionyl',0.148,0.772,0.577),
 ('Iso','Succinyl-CoA','Succinyl',0.297,1.478,1.106),('Iso','3HMG-CoA','HMG (cytosolic)',0.248,1.295,0.969),
 ('Val','Butyryl-CoA','C4 (isobutyryl)',0.560,2.246,1.516),('Val','Propionyl-CoA','Propionyl',0.211,0.845,0.571),
 ('Val','Succinyl-CoA','Succinyl',0.544,2.173,1.424),('Leu','Valeryl-CoA','C5 (isovaleryl)',0.411,2.377,1.477),
 ('Leu','3HB-CoA','3HB',0.112,0.663,0.412),('Leu','3HMG-CoA','HMG (cytosolic)',0.234,1.300,0.850)]
TRN={'Iso':'Ile','Val':'Val','Leu':'Leu'}
r2=[]
for tr,met,lab,raw,coash,tot in THREE:
    r=next(x for x in S4 if x['tracer']==tr and x['met']==met)
    def c(v): return 'r' if v<0.85 else ('g' if v>1.15 else 'y')
    r2.append(f'<tr><td class="num">{TRN[tr]}</td><td><strong>{lab}</strong></td><td class="num {c(raw)}">{raw:.3f}</td>'
      f'<td class="num {c(coash)}">{coash:.3f}</td><td class="num {c(tot)}">{tot:.3f}</td><td class="num">{ps(r["p_tot"])}</td>'
      f'<td class="num">{r["fracNT"]:.1f} → {r["fracKD"]:.1f}</td><td class="num">{ps(r["p_frac"])}</td></tr>')
TAB2='\n'.join(r2)
SVG10=open('svg10.txt').read(); SVG11=open('svg11.txt').read()
lp=L['load'][0]
body=f'''<div class="wrap">
<header>
<h1>shBCAT1 normalisation, and Figure S4 version 2</h1>
<p class="lede">Your shBCAT1 harvest was much smaller than shNT, so every raw peak area in this comparison is depressed by cell number as well as by biology. Dividing by the total CoA pool separates the two — and it changes which parts of Figure S4 survive.</p>
<p class="meta">DIPGXIII K27M shNT vs shBCAT1 · batch 240911 · [U-¹³C]Ile, [U-¹³C,¹⁵N]Val, [U-¹³C,¹⁵N]Leu arms · n = 5 per arm, 15 pooled · Welch's t-test</p>
</header>

<section>
<h2>1 · The loading problem is severe, and CoASH cannot fix it</h2>
<p>Total CoA — free CoASH plus all nine acyl-CoAs — is <strong>{lp['tratio']:.3f} of shNT in shBCAT1</strong> (p = {ps(lp['tp'])}), and it falls by a similar factor in each tracer arm separately (×0.261, ×0.367, ×0.276). A 3.3-fold global drop is far more than any plausible metabolic effect on the whole CoA pool; it is cell number.</p>
<p>The important new result is the panel on the right. In the HPLM K27M-vs-KO comparison we checked earlier, free CoASH held a constant share of the pool (3.50% vs 3.27%, p = 0.28), which made CoASH an acceptable denominator there. <strong>Here it does not hold.</strong> Free CoASH falls {lp['cratio']:.3f}-fold while the pool as a whole falls only {lp['tratio']:.3f}-fold, so its share of total CoA drops from <strong>5.52% to 3.71% (p = 1.5 × 10⁻⁵)</strong> — significantly in all three arms. The pool genuinely re-acylates under knockdown.</p>
<div class="okbox"><strong>So total CoA is the right denominator here, for a specific reason:</strong> it is the one quantity that is invariant to a redistribution between free and acylated CoA. Normalising to CoASH would inflate every acyl-CoA by a further ~1.5× and manufacture increases that are not there — compare the ÷CoASH and ÷total-CoA columns in §3.</div>
<div class="mapframe">{SVG10}</div>
<div class="legend"><span><span class="sw" style="background:var(--ile);opacity:.45"></span>shNT</span><span><span class="sw hollow" style="border-color:var(--ile);border-style:dashed"></span>shBCAT1</span><span>dots = individual replicates</span><span>I / V / L = isoleucine, valine, leucine arm</span><span>filled tracer dot = p &lt; 0.05 within that arm</span></div>
<p class="cap">Top: raw summed peak area of the whole CoA pool (left) and free CoASH expressed as a percentage of it (right), for the pooled 15 v 15 and each 5 v 5 tracer arm. Middle: each of the nine detected species as a percentage of total CoA, pooled across arms. Bottom: log₂ fold change of each species' share, one coloured point per tracer arm, vertical tick = pooled estimate.</p>
</section>

<section>
<h2>2 · What survives once loading is removed</h2>
<p>Three species move in the same direction in <em>all three</em> tracer arms and are safe to report. Three others change sign between arms and should not be.</p>
<div class="tbl"><table>
<thead><tr><th>Species</th><th>shNT (% of CoA)</th><th>shBCAT1 (% of CoA)</th><th>log₂FC</th><th>p</th><th>per-arm log₂FC (I / V / L)</th><th>verdict</th></tr></thead>
<tbody>{TAB1}</tbody></table></div>
<p class="warnbox"><strong>Propionyl-CoA is the headline.</strong> Its share of the CoA pool falls <strong>1.70-fold</strong> (log₂FC −0.76, p = 0.0025), and consistently: −0.79, −0.64, −0.81 across the Ile, Val and Leu arms. This is the loading-independent form of the Figure 4D claim — BCAT1 knockdown lowers propionyl-CoA not because there are fewer cells, but because propionyl-CoA occupies less of the CoA pool. 3HB-CoA (−1.17) and free CoASH (−0.58) are equally consistent; glutaryl-CoA rises consistently (+1.50).</p>
<p><strong>Butyryl and malonyl reverse direction between tracer arms</strong> (butyryl −0.16 / +0.60 / +0.64; malonyl −0.54 / +1.06 / +0.90). Their pooled p values look respectable, but that is an artefact of pooling arms that disagree — leave them out. <strong>Succinyl is a softer case:</strong> it rises in all three arms, so the sign is consistent, but the magnitude spans +0.14 (p = 0.44) to +1.45 (p = 0.0002) — a ten-fold spread that the pooled +0.61 hides. Report it only with the per-arm values shown, or not at all.</p>
<p class="cap">One structural caveat that cannot be removed: these are shares of a closed pool, so they sum to 100% and are not independent. A fall in propionyl's share is a statement about composition, not about absolute concentration. Only an internal-standard-normalised concentration from the Snyder lab, or a protein/cell count from the harvest, would license an absolute claim.</p>
</section>

<section>
<h2>3 · Figure S4, version 2</h2>
<p>Same three branches and the same nodes as the original, with two changes: pool height is now each metabolite ÷ total CoA, rescaled so shNT = 1.00, and the shaded portion of each bar is the <em>labelled</em> fraction of that normalised pool (natural-abundance-corrected MID × pool). The number under each pair is the percentage of that metabolite carrying the skeleton isotopologue.</p>
<div class="mapframe">{SVG11}</div>
<div class="legend"><span><span class="sw" style="background:var(--ile)"></span>labelled fraction of pool</span><span><span class="sw" style="background:var(--ile);opacity:.22"></span>unlabelled remainder</span><span><span class="sw hollow" style="border-color:var(--ile)"></span>shNT (solid outline)</span><span><span class="sw hollow" style="border-color:var(--ile);border-style:dashed"></span>shBCAT1 (dashed)</span></div>
<p class="cap">Pool values ÷ total CoA, scaled so shNT = 1.00 within each node; error bars SEM, dots the five replicates. Labelled height = normalised pool × corrected isotopologue fraction (M+5 for the C5 esters, M+4 isobutyryl, M+3 propionyl / succinyl / 3HB, M+2 HMG). p values are Welch's on the normalised pool and on the labelled fraction respectively.</p>

<h3 style="margin-top:8px">What the three normalisations do to the same ten nodes</h3>
<div class="tbl"><table>
<thead><tr><th>Arm</th><th>Node</th><th>raw AUC</th><th>÷ CoASH</th><th>÷ total CoA</th><th>p (pool)</th><th>% labelled, NT → KD</th><th>p (frac)</th></tr></thead>
<tbody>{TAB2}</tbody></table></div>
<p>Read across any row and the denominator is doing all the work. Raw AUC says everything collapses — that is just the harvest. ÷CoASH says seven of ten nodes <em>rise</em>, several above 2-fold — that is the CoASH drop being divided out twice. ÷total CoA sits between them and is the only version where the direction is set by composition rather than by the denominator's own behaviour.</p>
</section>

<section>
<h2>4 · What to claim from version 2</h2>
<div class="cards">
<div class="card"><h3 class="g">Pool: propionyl-CoA, both entry arms</h3><p>Propionyl-CoA's normalised pool falls to <strong>0.58 in the Ile arm (p = 0.0027)</strong> and <strong>0.57 in the Val arm (p = 0.028)</strong> — the same magnitude from two independent tracers, and it matches the composition analysis in §2. This is the strongest single statement in the figure.</p></div>
<div class="card"><h3 class="g">Flux: the labelled fraction falls further than the pool</h3><p>In the Ile arm the labelled propionyl-CoA fraction drops 21.6% → 16.1% (p = 0.0009) <em>on top of</em> the pool halving, and downstream the drop is steeper still: succinyl M+3 3.49% → 1.97% (p = 0.0039), HMG M+2 2.49% → 0.63% (p = 1.3 × 10⁻⁴). Entry and exit both fall, so this is reduced throughput, not a backed-up pool.</p></div>
<div class="card"><h3 class="y">Entry esters are NOT down</h3><p>C5 in the Ile arm is flat (×0.93, p = 0.34) and C5 in the Leu arm actually rises (×1.48, p = 0.013), as does C4 in the Val arm (×1.52, p = 0.0064). The knockdown constricts the step <em>after</em> the branched-chain ester, not the ester itself — consistent with BCAT1 acting on transamination upstream and the ester pool being buffered.</p></div>
<div class="card"><h3 class="r">Leave succinyl pool out</h3><p>Succinyl's normalised pool is ×1.11 (p = 0.44) in the Ile arm and ×1.42 (p = 0.18) in the Val arm — both non-significant, and its share rises by anything from +0.14 to +1.45 log₂ units depending on which arm you look at. Its <em>labelled fraction</em> is solid; its pool is not. Report the fraction, not the pool.</p></div>
</div>
<p class="warnbox">For the Methods: state the denominator explicitly — "acyl-CoA abundances were normalised to the total CoA pool (free CoASH plus all detected acyl-CoA species) within each sample" — and say why, i.e. that free CoASH itself changes as a fraction of the pool under BCAT1 knockdown (5.52% → 3.71%, p = 1.5 × 10⁻⁵) and is therefore unsuitable as a reference. Reviewers of a Cell paper will ask.</p>
</section>

<footer><p class="cap">Generated from <code>Snyder_2026summary.xlsx</code> sheet <code>240911</code>, Sum(Peak Area) block (rows 163–237) for abundances and the natural-abundance-corrected MIDs from the enrichment block (rows 85–159). Correction by non-negative least squares against the DIPGXIII unlabelled control. Scripts: <code>kd_norm.py</code>, <code>s4v2.py</code>, <code>prep10.py</code>.</p></footer>
</div>'''
open('body10.html','w').write(body)
head=open('head10.html').read()
open('page10.html','w').write(f'<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">{head}</head><body>{body}</body></html>')
print('page10.html',len(body))
