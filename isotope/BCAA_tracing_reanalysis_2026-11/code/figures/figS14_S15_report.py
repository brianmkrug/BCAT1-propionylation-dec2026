import json
B='/tmp/claude-0/-home-claude/382ff8bb-5525-59d4-8fe7-f7f58739e6ab/scratchpad/snyder/'
D=json.load(open(B+'dmko_bars10.json')); N=json.load(open(B+'dmko_nodes.json'))
L=json.load(open(B+'dmko_loading.json')); REP=json.load(open(B+'replication.json'))
def P(p):
    if p>=0.001: return f'{p:.3f}'
    m,e=f'{p:.1e}'.split('e'); S={'0':'⁰','1':'¹','2':'²','3':'³','4':'⁴','5':'⁵','6':'⁶','7':'⁷','8':'⁸','9':'⁹'}
    return f"{m} × 10⁻{''.join(S[c] for c in str(int(e[1:])))}"
ORDER=['3HB-CoA','Malonyl-CoA','Acetyl-CoA','CoASH','Propionyl-CoA','3HMG-CoA','Butyryl-CoA','Succinyl-CoA','Glutaryl-CoA','Valeryl-CoA']
rows=[]
for m in ORDER:
    r=next(x for x in D if x['met']==m)
    cls='g' if (r['nrm_log2FC']>0 and r['nrm_p']<0.05) else ('r' if (r['nrm_log2FC']<0 and r['nrm_p']<0.05) else 'y')
    n9 = '—' if m=='Valeryl-CoA' else f"{r['n9_log2FC']:+.2f}"
    flip = m!='Valeryl-CoA' and r['nrm_log2FC']*r['n9_log2FC']<0
    nm = 'C5 (valeryl)' if m=='Valeryl-CoA' else m.replace('-CoA','')
    rows.append(f'<tr><td><strong>{nm}</strong></td><td class="num">{r["nrmK"]:.2f} ± {r["nrmKsem"]:.2f}</td>'
      f'<td class="num">{r["nrmO"]:.2f} ± {r["nrmOsem"]:.2f}</td><td class="num {cls}">{r["nrm_log2FC"]:+.2f}</td>'
      f'<td class="num">{P(r["nrm_p"])}</td><td class="num">{n9}</td>'
      f'<td>{"<span class=\'pill y\'>sign flips</span>" if flip else ""}</td></tr>')
TAB1='\n'.join(rows)
r2=[]
for r in N:
    fo = 'n.d.' if r['fracO']<=0 else f"{r['fracO']:.2f}"
    rat = '—' if r['fracO']<=0 else f"{r['fracK']/r['fracO']:.2f}×"
    pf = 'degenerate' if r['fracO']<=0 else P(r['p_frac'])
    r2.append(f'<tr><td><strong>{r["label"]}</strong></td><td class="num">{r["iso"].replace("M","M+")}</td>'
      f'<td class="num">{r["fracK"]:.2f}</td><td class="num">{fo}</td><td class="num">{rat}</td><td class="num">{pf}</td>'
      f'<td class="num">{r["totK"]:.2f}</td><td class="num">{P(r["p_tot"])}</td></tr>')
TAB2='\n'.join(r2)
r3=[]
for r in REP:
    rh = '—' if r['hO']<=0 else f"{r['hK']/r['hO']:.2f}×"
    rd = '—' if r['dO']<=0 else f"{r['dK']/r['dO']:.2f}×"
    ho = 'n.d.' if r['hO']<=0 else f"{r['hO']:.2f}"
    do = 'n.d.' if r['dO']<=0 else f"{r['dO']:.2f}"
    r3.append(f'<tr><td><strong>{r["label"]}</strong></td><td class="num">{r["hK"]:.2f}</td><td class="num">{ho}</td>'
      f'<td class="num">{rh}</td><td class="num">{r["dK"]:.2f}</td><td class="num">{do}</td><td class="num">{rd}</td></tr>')
TAB3='\n'.join(r3)
SVG14=open('svg14.txt').read(); SVG15=open('svg15.txt').read()
body=f'''<div class="wrap">
<header>
<h1>K27M vs KO in differentiation medium</h1>
<p class="lede">The tracer-matched contrast you asked for: DIPGXIII K27M-DM against KO-DM on isoleucine, 5 v 5 in one batch. It replicates the HPLM result cleanly — and it is the first comparison in this series where the choice of denominator changes an answer.</p>
<p class="meta">Batch 240911 · DIPGXIII K27M-DM vs KO-DM · [U-¹³C₆]isoleucine · n = 5 v 5 · Welch's t-test</p>
</header>

<section>
<h2>1 · Loading is matched — and that is new</h2>
<p>Total CoA across all ten detected channels is <strong>×1.19 KO/K27M, p = {L['tot10p']:.2f}</strong>. For the first time in this series the two arms were harvested comparably, so raw values here are not purely a cell-count readout.</p>
<div class="warnbox"><strong>But one channel breaks the usual denominator.</strong> The C5 (valeryl) channel is <strong>12.9% of the K27M pool and 39.6% of the KO pool</strong> (×3.07, p = {P(L['valp'])}). The nine-channel denominator used in Figs S7–S13 excludes that channel — which here means discarding two-fifths of the KO pool and inflating every other KO share. <strong>This figure therefore uses the ten-channel denominator</strong>, and the switch is not cosmetic.</div>
<p>Free CoASH is not a usable reference either: <strong>3.27% vs 2.27% of the ten-channel pool (p = {P(L['coashp'])})</strong>. It <em>appears</em> constant (3.75% vs 3.77%, p = 0.94) only when the C5 channel is excluded — an artefact of the exclusion, not evidence that CoASH is stable.</p>
<div class="mapframe">{SVG14}</div>
<div class="legend"><span><span class="sw" style="background:var(--ile);opacity:.45"></span>K27M</span><span><span class="sw hollow" style="border-color:var(--ile);border-style:dashed"></span>KO</span><span>dots = individual replicates</span><span>9 / 10 = nine- vs ten-channel denominator</span></div>
<p class="cap">Top: total CoA, free CoASH as a share of it, and the C5 channel as a share of it. Middle: all ten channels as a percentage of the ten-channel pool. Bottom: each species' log₂(K27M/KO) under both denominators; an amber connector marks a sign change.</p>
</section>

<section>
<h2>2 · Composition</h2>
<div class="tbl"><table>
<thead><tr><th>Channel</th><th>K27M (% of pool)</th><th>KO (% of pool)</th><th>log₂FC (10-ch)</th><th>p</th><th>log₂FC (9-ch)</th><th></th></tr></thead>
<tbody>{TAB1}</tbody></table></div>
<div class="okbox"><strong>The denominator switch is a constant.</strong> Moving from nine to ten channels adds <strong>+0.527 ± 0.005 log₂</strong> to all nine shared species — it is exactly the pool-size ratio, so the <em>ranking</em> is untouched. What moves is the zero point, and with it the sign of three species: CoASH (−0.00 → +0.53), propionyl (−0.13 → +0.40) and 3HMG (−0.55 → −0.02). Any claim about those three is a claim about which pool definition you chose, and should not be made from this contrast.</div>
<p>What survives either choice: <strong>3HB-CoA</strong> (+5.22 ten-channel, +4.71 nine-channel — a 37-fold difference in share, KO at 0.03% vs K27M at 1.19%), <strong>malonyl</strong> (+3.21/+2.69) and <strong>acetyl</strong> (+1.19/+0.66) are higher in K27M; <strong>glutaryl</strong> (−1.04/−1.57), <strong>succinyl</strong> (−0.74/−1.27), <strong>butyryl</strong> (−0.64/−1.17) and the <strong>C5 channel</strong> (−1.62) are higher in KO.</p>
</section>

<section>
<h2>3 · The isoleucine branch</h2>
<div class="mapframe">{SVG15}</div>
<div class="legend"><span><span class="sw" style="background:var(--ile)"></span>labelled fraction</span><span><span class="sw" style="background:var(--ile);opacity:.22"></span>unlabelled remainder</span><span><span class="sw hollow" style="border-color:var(--ile)"></span>K27M</span><span><span class="sw hollow" style="border-color:var(--ile);border-style:dashed"></span>KO</span><span><span class="sw" style="background:none;border-top:2px dashed var(--warn);height:2px;width:14px"></span>noise ceiling</span></div>
<div class="tbl"><table>
<thead><tr><th>Node</th><th>iso</th><th>% labelled K27M</th><th>% labelled KO</th><th>K27M / KO</th><th>p</th><th>pool K27M (KO = 1)</th><th>p</th></tr></thead>
<tbody>{TAB2}</tbody></table></div>
<div class="okbox"><strong>Entry is identical; everything downstream is not.</strong> The C5 ester carries <strong>29.07% vs 29.20%</strong> isoleucine carbon (p = 0.82) — the two genotypes take isoleucine into the branch at indistinguishable rates. One enzymatic step later, propionyl-CoA is <strong>16.91% vs 10.17% (1.66×, p = {P(next(r['p_frac'] for r in N if r['met']=='Propionyl-CoA'))})</strong>, succinyl is <strong>2.47% vs 0.75% (3.28×, p = {P(next(r['p_frac'] for r in N if r['met']=='Succinyl-CoA'))})</strong>, and cytosolic HMG M+2 is <strong>1.88% in K27M and undetectable in KO</strong>.</div>
<p class="warnbox"><strong>On the HMG node, be careful how you word it.</strong> All five KO replicates return exactly 0.00% because the non-negative least-squares correction clamps them at its boundary — that is "below the detection limit", not a measured zero. A t-test against a zero-variance group is degenerate, so the p value the script prints for that node should not be quoted. Report it as all-or-nothing: 1.36–2.21% in every K27M replicate, against a 0.17% noise ceiling, and nothing detectable in any KO replicate.</p>
<p>The pool values, read against the ten-channel denominator: the C5 ester pool is <strong>×0.33 in K27M</strong> (p = 2.1 × 10⁻⁵) — KO accumulates the entry ester threefold — while succinyl is ×0.60 (p = 0.011) and HMG is unchanged (×0.99, p = 0.82). Propionyl's pool is ×1.32 (p = 0.040) but that is one of the three species whose sign depends on the denominator, so treat it as unresolved.</p>
<div class="okbox"><strong>Put the pool and the enrichment together and you get a substrate-accumulation signature.</strong> KO holds <strong>3.1× more labelled C5 ester</strong> than K27M (labelled amount ×0.32 in K27M, p = 1.4 × 10⁻⁵) at an identical enrichment — yet K27M carries <strong>2.25× more labelled propionyl-CoA</strong> (p = 7.4 × 10⁻⁵) and 2.0× more labelled succinyl (p = 0.052). Labelled isoleucine carbon piles up at the ester in KO and gets through to propionyl in K27M. That is what a block at the ACAT1 step looks like from the metabolite side, and it is the clearest mechanistic statement this dataset supports.</div>
</section>

<section>
<h2>4 · It replicates the HPLM result</h2>
<p>This is the second independent condition in which the same pattern appears, and the entry node is the striking part: the K27M/KO ratio of the labelled fraction is <strong>1.00 in both</strong>.</p>
<div class="tbl"><table>
<thead><tr><th>Node</th><th>HPLM K27M</th><th>HPLM KO</th><th>ratio</th><th>DM K27M</th><th>DM KO</th><th>ratio</th></tr></thead>
<tbody>{TAB3}</tbody></table></div>
<div class="cards">
<div class="card"><h3 class="g">Claim: K27M converts, KO does not</h3><p>Isoleucine enters the C5 ester identically in both genotypes and in both conditions (ratio 1.00, p = 0.98 HPLM and p = 0.82 DM). The divergence appears at the ACAT1 step and grows downstream. Two conditions, two media, same signature — this is the strongest version of the Figure 4 argument available in this dataset.</p></div>
<div class="card"><h3 class="g">Claim: the HMG node is all-or-nothing</h3><p>Cytosolic HMG M+2 is undetectable in every KO replicate in both conditions, and present in every K27M replicate. Stated qualitatively it needs no test.</p></div>
<div class="card"><h3 class="r">Do not claim: propionyl, CoASH or 3HMG pool shares</h3><p>All three change sign between the nine- and ten-channel denominators. The underlying data cannot distinguish them from zero without first settling the pool definition.</p></div>
<div class="card"><h3 class="y">Flag: the C5 enrichment has no lab cross-check</h3><p>See §5. In batch 240911 the lab's enrichment block supplies no valeryl data at all, so every C5 number in this figure, in Fig S11 and in Fig S13 is Claude's own NNLS correction of the raw isotopologue peak areas.</p></div>
</div>
</section>

<section>
<h2>5 · A provenance point you should know about</h2>
<p>While checking the denominator I looked at where the C5 numbers come from. In sheet <code>240911</code>:</p>
<ul>
<li>The <strong>abundance block</strong> carries complete per-isotopologue valeryl peak areas — 675 of 675 cells populated.</li>
<li>The <strong>enrichment block</strong> carries <strong>no valeryl data at all</strong> — 0 of 675 cells. It is the only species of the nine for which the lab supplied no enrichment in this batch.</li>
</ul>
<p>So the C5 enrichment values throughout this re-analysis of batch 240911 are computed here, by non-negative least squares on the raw isotopologue areas, with <strong>no lab-supplied value to check them against</strong>. In batch 240312, where the lab did supply valeryl enrichment, our independent correction disagreed with theirs by up to 22.3 percentage points — which is exactly why this matters.</p>
<p class="warnbox">The C5 numbers look internally consistent (replicate spread 27.7–30.3% in K27M and 28.7–29.8% in KO, well above the 1.07% noise ceiling), and the headline claim — that the <em>ratio</em> between genotypes is 1.00 — is robust to a systematic correction error, since any such error applies equally to both arms. But before this goes into a Cell submission it is worth asking the Snyder lab for their valeryl enrichment for 240911, or confirming that they deliberately withheld it.</p>
</section>

<footer><p class="cap">Source: <code>Snyder_2026summary.xlsx</code> sheet <code>240911</code> — abundances from the Sum(Peak Area) block (rows 163–237), isotopologue areas from the AUC block (rows 7–81), joined on the numeric Sample #. Natural-abundance correction by NNLS against the DIPGXIII unlabelled control. Scripts: <code>dmko.py</code>, <code>dmko2.py</code>, <code>dmko_nodes.py</code>.</p></footer>
</div>'''
open('body14.html','w').write(body)
head=open('head14.html').read()
open('page14.html','w').write(f'<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">{head}</head><body>{body}</body></html>')
print('page14.html',len(body))
