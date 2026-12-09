# BCAA acyl-CoA tracing — re-analysis and figures (Nov 2026)

Re-analysis of the Snyder-lab acyl-CoA isotope tracing for the BCAT1 manuscript, built from
the two-batch summary workbook `Snyder_2026summary.xlsx`. Everything here is derived from the
**raw peak-area blocks**, independently of the previously hard-typed sheets in `isotope/`.

Nothing in the existing `isotope/` folder was modified. This is a parallel, self-contained set.

## Layout

```
FIGURE_LEGENDS.md        detailed legends: what is plotted, from which rows, with what transform
README.md                this file
reports/                 13 standalone HTML reports (open in a browser) + PNG and PDF renders
figures/                 each figure as PNG (2× raster, light + dark) and SVG (vector, Illustrator-ready)
data/derived/            every intermediate and figure-source table as CSV
code/analysis/           the analysis pipeline, numbered in order
code/figures/            figure generators and the render/export scripts
notes/                   findings, caveats and the project memory snapshot
```

## The fifteen figures (plus one second version)

| # | Figure | Comparison | Batch |
|---|---|---|---|
| S1 | Atom-resolved BCAA carbon map | — (schematic) | 240911 |
| S2 | Three branches quantified | K27M vs KO, both lines | 240312 + 240911 |
| S3 | shNT vs shBCAT1 destinations | knockdown, DIPGXIII | 240911 |
| S4 | Pool and label along each path | knockdown, DIPGXIII | 240911 |
| S5 | Acyl-CoA composition donuts | knockdown, DIPGXIII | 240911 |
| S6 | Isoleucine branch in HPLM | K27M vs KO | 240911 |
| S7 | CoA-pool composition in HPLM | K27M vs KO | 240911 |
| S8 | Propionyl-CoA abundance, raw vs normalised | K27M vs KO, all 8 tracer-matched pairs | 240312 + 240911 |
| S9 | Figure 4B revisited, all CoA species normalised | K27M vs KO, leucine arm | 240911 |
| S10 | Loading, denominator choice, CoA-pool composition | shNT vs shBCAT1, DIPGXIII | 240911 |
| S11 | Figure S4 v2 — pool and label ÷ total CoA | shNT vs shBCAT1, DIPGXIII | 240911 |
| S12 | Loading, denominator, CoA-pool composition | stem cell vs differentiation, DIPGXIII | 240911 |
| S13 | Isoleucine branch, pool and labelled fraction | stem cell vs differentiation, DIPGXIII | 240911 |
| S14 | Loading, denominator, ten-channel composition | K27M vs KO in differentiation medium | 240911 |
| S15 | Isoleucine branch + replication against HPLM | K27M vs KO in differentiation medium | 240911 |
| **S2 v2** | Atom map of all three BCAAs above the original S2 panel | — (panel a has no data) | 240312 + 240911 |

**Fig S2 v2** adds an atom-resolved carbon map as panel a — every carbon of Val, Ile and Leu traced
from the free amino acid to succinyl-CoA or to the three acetyl units — with the original Fig S2
as panel b, unchanged. Modelled on Green et al., Nat Chem Biol 2016;12:15–21 Fig 2a, extended to
show the BCAT1 step and the fate of the CO₂ that PCC and MCC fix. It is written to its own
`Fig_S2v2_*` stem; the original `Fig_S2_*` files are untouched.

S10/S11 and S12/S13 each share one report
(`reports/Fig_S10_S11_shBCAT1_normalisation_report.html`,
`reports/Fig_S12_S13_differentiation_report.html`,
`reports/Fig_S14_S15_K27M_vs_KO_DM_report.html`).
**Figs S14/S15 use a TEN-channel denominator**, not the nine-channel one used everywhere else —
see the note under point 9 below.
**S11 supersedes S4**: S4 plotted raw AUC and a CoASH-normalised variant, both of which are
confounded by the smaller shBCAT1 harvest. Keep S4 only as the record of what the raw data look
like before normalisation.

## Rerunning

Scripts in `code/analysis/` run in numeric order and expect the workbook path at the top of
each file. `01` and `02` must run first — later scripts read `data/derived/mid_corrected_all.csv`.
Requires pandas, numpy, scipy, openpyxl. Figure generators in `code/figures/` emit SVG fragments
that the matching `head*/body*` HTML wraps; `render.js` and `svgexport.js` (playwright) produce
the PNG, PDF and standalone SVG.

## Five things that came out of this re-analysis

1. **The lab's calculations check out.** Independent NNLS correction reproduces the supplied
   enrichment to a median of 0.09–0.33 pp. No correction needs redoing.
2. **M+1 is ¹⁵N on the CoA backbone, not BCAA carbon** — the valine and leucine tracers carry
   ¹⁵N, the isoleucine tracer does not, and only the first two show it. Exclude it everywhere.
   The Methods currently lists valine as ¹³C₅ only; it is CNLM-442 (¹³C₅ + ¹⁵N).
3. **Four acyl-CoA channels are unusable** (crotonoyl, 2M2PE, lactyl, acetoacetyl) and valeryl
   is unusable in batch 240312. Working limit of quantitation is 1.0%.
4. **Abundance comparisons need a loading denominator, and which one matters.** Cell harvest was
   lower for shBCAT1 — total CoA is ×0.306 of control (p = 1.0 × 10⁻⁸). Free CoASH is *not* a safe
   reference in that comparison: its own share of the pool falls 5.52% → 3.71% (p = 1.5 × 10⁻⁵),
   so normalising to it divides the loading drop out twice and manufactures increases. Total CoA
   (free + all acylated) is the right denominator because it is invariant to that redistribution.
   In the HPLM K27M/KO comparison the CoASH share held constant (3.50% vs 3.27%, p = 0.28), so
   either denominator was acceptable there — the choice has to be checked per comparison, not
   assumed. Enrichment is immune to all of this; pool values are not.
5. **Figure 4B is fully reconstructed** (raw Sum(Peak Area), Student's t) and its DIPGXIII column
   carries a 2.6× loading offset; after normalising, propionyl-CoA is the only species elevated
   in K27M in both lines.
6. **Propionyl-CoA's fall under knockdown survives normalisation.** Its share of the CoA pool
   drops 1.70-fold (log₂FC −0.76, p = 0.0025) and by a near-identical amount in all three tracer
   arms, and its normalised pool halves from both entry arms (×0.58 from isoleucine, p = 0.0027;
   ×0.57 from valine, p = 0.028). Butyryl and malonyl reverse sign between arms and should not be
   reported; succinyl keeps its sign but varies ten-fold in magnitude.
7. **Two ways of removing BCAT1 agree on flux and disagree on pools.** Differentiation (K27M-DM,
   where BCAT1 expression is lost) lowers isoleucine-derived propionyl-CoA enrichment to 16.9%,
   almost exactly where shBCAT1 puts it (16.1%, control 21.6%) — but the pool composition profiles
   of the two models are uncorrelated (r = −0.19) and propionyl and 3HB-CoA move in *opposite*
   directions. The enrichment readout replicates; the pool readout does not, and the two should
   never be presented together as converging pool evidence. Total CoA in the differentiated arm is
   ×0.136 of control, so raw peak areas there carry essentially no biological information.
8. **The entry-vs-output signature replicates in a second condition.** K27M vs KO on isoleucine in
   differentiation medium (5 v 5, loading matched for once) reproduces the HPLM result exactly: the
   C5 ester carries isoleucine carbon identically in both genotypes (**K27M/KO ratio 1.00**,
   p = 0.82 here and p = 0.98 in HPLM) while propionyl-CoA diverges (1.66× here, 4.12× in HPLM),
   succinyl diverges (3.28× / 2.70×) and cytosolic HMG M+2 is undetectable in every KO replicate in
   both. Pool and enrichment together read as substrate accumulation: KO holds 3.1× more *labelled*
   C5 ester while K27M carries 2.25× more labelled propionyl.
9. **One contrast breaks the nine-channel denominator, and it exposed a provenance gap.** In
   K27M-DM vs KO-DM the C5 channel is 12.9% of the K27M pool and 39.6% of the KO pool, so excluding
   it discards two-fifths of the KO pool; Figs S14/S15 use ten channels, which shifts every shared
   species by a constant +0.527 log₂ and flips the sign of CoASH, propionyl and 3HMG. Checking this
   revealed that **batch 240911's enrichment block contains no valeryl data at all (0/675 cells)** —
   the only species with no lab-supplied enrichment — so every C5 enrichment figure in this
   re-analysis is our own NNLS correction with no lab cross-check. Worth raising with the Snyder lab.
10. **The core result is robust:** isoleucine-derived propionyl-CoA enrichment is higher in K27M
   in 4 of 4 comparisons, and BCAT1 knockdown produces a clean downstream gradient
   (97 → 74 → 56 → 25% retained).
