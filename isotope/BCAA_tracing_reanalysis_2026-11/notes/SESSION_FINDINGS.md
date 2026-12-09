# Findings from the Nov 2026 re-analysis

## Verification

Independent natural-abundance correction from raw AUC reproduces the lab-supplied enrichment:
Pearson r = 0.941 over 4,025 values, median |difference| 0.09 pp (240911), 0.33 pp (240312).
The unlabelled-control MIDs are internally consistent across batches and lines — propionyl,
succinyl and acetyl-CoA all give M0 ≈ 73, M1 ≈ 21, M2 ≈ 4–5%, as a 21-carbon CoA thioester
should. **The published Figure 4C/4D/4E/S4B values stand.**

## M+1 is tracer nitrogen, not BCAA carbon

Four independent lines of evidence:

1. **Perfect correspondence with ¹⁵N content.** Across the 19 BCAT1-intact conditions in both
   batches, every ¹⁵N-containing condition exceeds every ¹³C-only condition with no overlap
   (2.17–9.83% vs 0.25–1.01%, Welch p = 1.4e-4). The ¹³C-only isoleucine tracer is
   indistinguishable from unlabelled controls.
2. **One shared source.** M+1 in six chemically unrelated species is predicted by acetyl-CoA
   M+1 at r = 0.93–0.97 across 22 conditions, and each species sits at a fixed fraction of
   acetyl-CoA's value (3HMG 0.87, succinyl 0.64, glutaryl 0.65, butyryl 0.63, propionyl 0.50,
   malonyl 0.46; CV 0.21–0.39).
3. **Not skeleton carbon.** It appears in propionyl-CoA with the leucine tracer and in
   glutaryl-CoA with all tracers — species that cannot receive a single carbon from those
   amino acids by any route.
4. **BCAT1-dependent, as transamination should be.** Leucine M+1 falls 65% on knockdown
   (7.03 → 2.46%, p = 0.016), valine 88% (3.70 → 0.44%, p = 0.016).

Route: BCAT1 moves the amino nitrogen to α-ketoglutarate → glutamate → (PSAT1) serine →
cysteine → the cysteamine arm of newly synthesised CoA. The Frey method quantifies on the
[M−507+H]⁺ product ion, which retains that nitrogen.

**Actions:** exclude M+1 from all pathway claims; correct the Methods to
"L-Valine (¹³C₅, 99%; ¹⁵N, 99%)" with catalogue numbers CLM-2248 and CNLM-442. ¹³C₁ and ¹⁵N₁
differ by 6.32 mDa and the method resolves them on the product ion, so the Snyder lab could
re-extract at both masses and turn this channel into a nitrogen-transfer readout.

## The isoleucine result

**K27M vs KO, enrichment (loading-independent), 4 of 4 comparisons:**
propionyl-CoA M+3 fold change 1.47 / 1.66 / 2.27 / 4.12, all q ≤ 0.001;
succinyl-CoA M+3 2.70 / 3.28 / 3.42 / 5.70, q 0.001–0.033.

**K27M raises the converted fraction, not only the pool.** Per-replicate succinyl ÷ propionyl:
BT245 0.262 vs 0.103 (2.53×), DIPGXIII 0.158 vs 0.069 (2.30×), DMEM 0.149 vs 0.078 (1.90×);
Fisher combined p = 1.1e-4.

**BCAT1 knockdown produces a downstream gradient:** 97 → 74 → 56 → 25% retained along
C5 → propionyl → succinyl → cytosolic HMG. Leucine does the same (101 → 66 → 44%).

**HPLM is the cleanest demonstration.** Entry enrichment identical (C5 M+5 15.78% vs 15.77%,
p = 0.98) while propionyl-CoA enrichment differs 4.1× (7.04% vs 1.71%, p = 3e-5). Identical
input, divergent output — no ceiling argument needed.

## Corrections to earlier interpretations made during this session

- **"Propionyl-CoA is retained rather than converted"** needs softening. From shNT alone the
  succinyl ÷ propionyl ratio of 0.16 looked like a block on anaplerosis; with the KO arm it is
  ~2× higher in K27M. K27M raises flux through the whole propiogenic arm. Most labelled
  propionyl-CoA still does not convert (74–85%), but not because conversion is blocked.
- **The valine block is genotype-independent.** DIPGXIII KO takes in twice as much valine
  (isobutyryl M+4 16.6% vs 7.5%) and still nothing reaches propionyl-CoA. ALDH6A1 insufficiency
  is a property of the lines, not a K27M mechanism — do not write it as one.
- **The C5 node is not where K27M acts.** On lab-supplied values the C5 ester differs by only
  1.15× in both lines while propionyl-CoA rises 1.38–2.18×. An earlier claim that BT245 behaved
  differently came from the unreliable 240312 valeryl correction.
- **M+1 is not an oxidation readout.** An earlier suggestion that isoleucine's low M+1 shows its
  carbon escaping oxidation to CO₂ rested on the wrong valine tracer spec and is withdrawn.
- **Loading differs in 2 of 8, not 4 of 6.** The larger figure came from pooling tracer groups
  with an unbalanced unlabelled arm; all comparisons are now 5 vs 5 within a single tracer.

## Open question for Figure 4B

Propionyl-CoA abundance, tracer-matched and total-CoA-normalised, is elevated in K27M in three
comparisons at p ≤ 0.0001 (7.40×, 2.73×, 1.77×) spanning both lines, both batches and two
tracers, plus one trend (2.84×, p = 0.060). Three comparisons are null and HPLM reverses.
The manuscript's current "2.6–4.5 fold" comes from raw peak areas; normalised values run
1.77–7.40×. Worth confirming with the Snyder lab whether Figure 4B is tracer-matched and
loading-normalised.

## shNT vs shBCAT1, re-normalised (Figs S10 and S11)

- **The denominator must be chosen per comparison, not once for the dataset.** In HPLM K27M/KO,
  free CoASH held a constant share of the CoA pool (3.50% vs 3.27%, p = 0.28) and was a fair
  reference. In shNT/shBCAT1 it does not: 5.52% → 3.71%, p = 1.5 × 10⁻⁵, and significant in all
  three tracer arms separately. Normalising that comparison to CoASH divides the loading drop out
  twice — it turns 7 of 10 branch nodes into apparent increases, several above 2-fold. Total CoA
  (free + all acylated) is invariant to free/acylated redistribution and is the right denominator.
- **Loading scale.** Total CoA in shBCAT1 is ×0.306 of shNT (p = 1.0 × 10⁻⁸); per arm ×0.261
  (Ile), ×0.367 (Val), ×0.276 (Leu). Almost certainly cell number, but nothing in this dataset
  separates fewer cells from a smaller per-cell pool.
- **Propionyl-CoA survives normalisation.** Share of pool −0.76 log₂ (1.70×, p = 0.0025), with
  near-identical per-arm values (−0.79 / −0.81 / −0.64). Normalised pool halves from both entry
  arms: ×0.58 from isoleucine (p = 0.0027), ×0.57 from valine (p = 0.028).
- **Entry esters are not reduced; the step after them is.** C5 flat in the Ile arm (×0.93,
  p = 0.34), C5 up in the Leu arm (×1.48, p = 0.013, labelling unchanged 24.1% → 24.5%), C4 up in
  the Val arm (×1.52, p = 0.0064). Downstream labelling falls steeply (succinyl M+3 3.49% → 1.97%,
  HMG M+2 2.49% → 0.63%), i.e. reduced throughput rather than a backed-up pool.
- **Three species must not be reported from these data.** Butyryl (−0.16 / +0.60 / +0.64) and
  malonyl (−0.54 / +1.06 / +0.90) reverse sign between tracer arms; their pooled p values are an
  artefact of pooling arms that disagree. Succinyl keeps its sign but spans +0.14 to +1.45.
- **Valeryl in the denominator makes no difference.** Adding the C5 channel to total CoA moves
  every log₂FC by ≤ 0.011 and changes no sign or significance call
  (`code/analysis/18_valeryl_denominator_sensitivity.py`).
- **Fig S11 supersedes Fig S4.** S4's raw and CoASH-normalised panels are both confounded here.
- **Join gotcha worth remembering.** The abundance and enrichment blocks of sheet 240911 join on
  the numeric `Sample #`, not the BK id. Joining on the wrong column fails silently (all-NaN
  label layer), not with an error.

## Methods wording to add

"Acyl-CoA abundances were normalised to the total CoA pool (free CoASH plus all detected
acyl-CoA species) within each sample." Justify it: free CoASH itself changes as a fraction of
the pool under BCAT1 knockdown (5.52% → 3.71%, p = 1.5 × 10⁻⁵) and is unsuitable as a reference
in that comparison.

## Stem cell vs differentiation (Figs S12 and S13)

- **The loading problem is worse than shBCAT1.** Total CoA in K27M-DM is ×0.136 of the stem-cell
  shNT arm (p = 1.5 × 10⁻⁴), a 7.4-fold drop. Every species falls 1.1–3.6 log₂ units raw. Free
  CoASH again drifts as a share of the pool (4.64% → 3.75%, p = 2.0 × 10⁻⁴), so total CoA is again
  the only defensible denominator. Valeryl in the denominator shifts nothing (≤ 0.09 log₂).
- **Enrichment replicates across two BCAT1-loss models; pools do not.** Isoleucine-derived
  propionyl-CoA enrichment: 21.6% control → 16.1% shBCAT1 → 16.9% differentiation. But the
  nine-species composition profiles of the two models are uncorrelated (r = −0.19), and propionyl
  (−0.79 vs +0.30) and 3HB-CoA (−1.31 vs +1.77) move in opposite directions. **Do not present the
  two models as converging pool evidence.** They converge on flux only.
- **Different mechanisms behind the same enrichment drop.** Under shBCAT1 the labelled amount fell
  at every node. On differentiation the C5 ester pool nearly doubles (×1.79, p = 1.2 × 10⁻⁶) while
  its labelled fraction falls, so absolute labelled C5 *rises* (×1.57) and labelled propionyl is
  unchanged (×0.97, p = 0.67) — dilution by a larger unlabelled C5 pool, not loss of carbon from
  the branch.
- **3HB-CoA is a differentiation marker here.** +1.77 log₂ (3.4×, p = 2.3 × 10⁻⁵) as a share of the
  pool, and the only species whose raw signal barely falls. Ketone-body / β-oxidation signature,
  consistent with the oligodendrocyte-lineage shift; unrelated to the BCAT1 argument.
- **Comparator caveat.** The stem-cell arm is shNT (hairpin-transduced, selected); the
  differentiation arm is not. No better tracer-matched control exists in 240911 — the untransduced
  K27M stem-cell samples were given leucine, not isoleucine.
- **Not yet run:** `KO-DM` + isoleucine, n = 5, is in this batch. K27M vs KO *within* the
  differentiated state is an available tracer-matched 5 v 5 and would test whether residual
  isoleucine flux is K27M-dependent once BCAT1 is already down.

## K27M vs KO in differentiation medium (Figs S14 and S15)

- **Loading is matched for once.** Total CoA ×1.19 KO/K27M, p = 0.29. The only contrast in this
  series where raw values are interpretable without a denominator argument.
- **The entry-vs-output signature replicates.** C5 ester enrichment is identical between genotypes
  (29.07% vs 29.20%, **ratio 1.00**, p = 0.82) while propionyl diverges (16.91% vs 10.17%, 1.66×,
  p = 2.3 × 10⁻⁴), succinyl diverges (2.47% vs 0.75%, 3.28×, p = 0.016) and cytosolic HMG M+2 is
  undetectable in every KO replicate. HPLM gave the same shape: entry ratio 1.00 (p = 0.98),
  propionyl 4.12×, succinyl 2.70×, HMG undetectable in KO. **Two media, two conditions, one
  signature** — the strongest form of the Figure 4 argument in this dataset.
- **Substrate accumulation, not reduced uptake.** KO holds 3.1× more *labelled* C5 ester than K27M
  (labelled amount ×0.32, p = 1.4 × 10⁻⁵) at identical enrichment, while K27M carries 2.25× more
  labelled propionyl (p = 7.4 × 10⁻⁵). Carbon piles up at the ester in KO and gets through in K27M —
  a block at the ACAT1 step read from the metabolite side.
- **This contrast breaks the nine-channel denominator.** The C5 channel is 12.9% of the K27M pool
  and 39.6% of the KO pool (×3.07, p = 2.1 × 10⁻⁵). Excluding it discards two-fifths of the KO
  pool, so Figs S14/S15 use ten channels. The switch adds a constant +0.527 ± 0.005 log₂ to every
  shared species — rankings preserved, zero point moved — and flips the sign of **CoASH, propionyl
  and 3HMG**, which are therefore unresolved in this contrast. Free CoASH only *looks* like a fair
  reference here (3.75% vs 3.77%, p = 0.94) because the C5 channel was excluded; against the true
  pool it is 3.27% vs 2.27%, p = 3.1 × 10⁻⁵.
- **Robust either way:** 3HB (+5.22/+4.71), malonyl (+3.21/+2.69), acetyl (+1.19/+0.66) up in K27M;
  glutaryl (−1.04/−1.57), succinyl (−0.74/−1.27), butyryl (−0.64/−1.17) and C5 (−1.62) up in KO.
- **Provenance gap found:** batch 240911's enrichment block contains **no valeryl data at all**
  (0 of 675 cells) — the only species with no lab-supplied enrichment in that batch. Every C5
  enrichment figure here is our own NNLS correction with no cross-check. In 240312, where the lab
  did supply it, we disagreed by up to 22.3 pp. **Ask the Snyder lab.** See DATA_CAVEATS.md.
- **NNLS zeros are detection limits.** 3HMG M+2 in KO returns exactly 0.00 in all five replicates
  (the NNLS boundary). The Welch p against a zero-variance group is degenerate and must not be
  quoted; report that node qualitatively.
