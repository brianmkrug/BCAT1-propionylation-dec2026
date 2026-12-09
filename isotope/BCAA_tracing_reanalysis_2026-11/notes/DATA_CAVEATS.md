# Data caveats — what not to publish, and why

## Channels that fail their own unlabelled controls

Noise ceiling = mean + 2 SD of M1–M5 in unlabelled control samples, per batch per species.
A corrected unlabelled sample should read M0 = 100 and nothing else, so anything above zero
is the measurement's own error.

| Species | 240312 ceiling | 240911 ceiling | Verdict |
|---|---|---|---|
| 3HMG-CoA | 0.71% | 0.17% | publish |
| Acetyl-CoA | 0.67% | 0.43% | publish |
| Butyryl-CoA | 0.56% | 0.38% | publish |
| Succinyl-CoA | 0.45% | 0.48% | publish |
| Glutaryl-CoA | 0.87% | 0.46% | publish |
| Malonyl-CoA | 1.92% | 0.67% | 240911 only |
| Propionyl-CoA | 1.07% | 0.98% | publish (floor ≈ 1%) |
| Valeryl-CoA | 6.31% | 1.06% | 240911 DIPGXIII only |
| 3HB-CoA | 1.57% | 1.51% | borderline |
| Acetoacetyl-CoA | 7.27% | — | drop |
| Lactyl-CoA | 16.4% | — | drop |
| 2M2PE-CoA | 35.2% | — | drop |
| Crotonoyl-CoA | 80.7% | — | drop |

In unlabelled cells, crotonoyl-CoA reads up to 99% "labelled" and 2M2PE-CoA up to 57%.

## The valeryl / C5 channel specifically

Natural abundance for a C5 acyl-CoA on a 21-carbon backbone should read M0 ≈ 73, M1 ≈ 21,
M2 ≈ 4 and ~0 beyond. Observed in the unlabelled controls:

- 240911 DIPGXIII: 72.8 / 21.4 / 3.9 / 0.5 / 0.7 / 0.6 / 0.03 — textbook, usable
- 240312 BT245: 60.0 / 18.2 / 6.1 / 0.8 / 2.9 / 3.2 / 4.1 / 1.1 / 3.7 — contaminated
- 240312 DIPGXIII: 53.6 / 15.2 / 3.9 / 4.0 / 3.4 / 3.0 / 3.2 / 2.1 / **11.6** — contaminated

A five-carbon acyl chain cannot carry eight ¹³C. Propionyl-CoA in the same samples is
textbook, so this is channel-specific, not a batch problem. The contamination is present in
the labelled samples too, so it cannot be fixed by swapping in a clean reference.

Consequence: lab-supplied and NNLS corrections of 240312 valeryl differ by up to 22.3 pp.
The largest single case — BT245 KO isoleucine — reads 37.94% (lab) vs 22.92% (NNLS), which
changes the K27M/KO comparison from 1.15× (p = 0.022) to 1.81× (p < 0.0001). Neither is
trustworthy. **Do not publish the 240312 C5 node.**

In abundance space the same channel shows up differently: valeryl-CoA is 35% of total
acyl-CoA signal in KO-HPLM and 42% in KO-DM, which is not credible for a C5 species. It is
excluded from every composition figure.

## The 240911 enrichment block does not include valeryl

All 675 cells of the valeryl columns in the 240911 Isotopologue Enrichment block are empty.
Every C5 value shown from that batch is an NNLS re-derivation done here, not a lab value.
The 240911 DIPGXIII unlabelled control is clean and the replicate spreads are tight (1–3 pp),
so these are usable — but the Methods should state who performed the correction.

Per the Snyder group (Nov 2026), using the DIPGXIII unlabelled control as the natural-abundance
reference for BT245 as well is acceptable, the lines being closely comparable.

## Loading / normalisation

Cell harvest was confirmed lower for shBCAT1 than shNT, and no protein measurement exists for
these lysates. Free CoASH, used as a loading proxy:

- shBCAT1 / shNT = 0.196 (Ile), 0.253 (Val), 0.171 (Leu), all p ≤ 0.0001
- KO / K27M, tracer-matched: significant in only 2 of 8 comparisons —
  DIPGXIII 240911 Leu (0.31) and DIPGXIII HPLM (0.35)

Dividing by CoASH reverses six of ten nodes in the knockdown comparison and reverses the
propionyl-CoA direction in HPLM. **Enrichment (a within-species ratio) is immune to all of
this; pool values are not.**

CoASH is a defensible denominator here because pool acylation does not differ between
genotypes (free CoASH = 3.50% of total CoA in K27M-HPLM vs 3.27% in KO, p = 0.28), so it
tracks material rather than metabolic state. Total CoA (free + acylated) is preferred in
principle because it is invariant to redistribution between the two forms.

## Peak area is not molar abundance

No internal-standard-normalised concentrations are present in the workbook — all three blocks
are raw or summed peak area. Different acyl-CoAs ionise with different efficiencies, and the
internal tell is that 3HMG-CoA takes 27% of signal while succinyl-CoA takes 3%, whereas
SILEC-quantified whole-cell data puts acetyl, succinyl and CoASH as the most abundant with
HMG minor.

Valid from these data: comparing one species between conditions; order-of-magnitude framing.
Not valid: ranking different species by abundance. The Snyder method uses [¹³C₃,¹⁵N₁] internal
standards, so the concentrations likely exist — worth requesting for these runs, ideally per
mg protein, which would also resolve the loading question.

## Two things only the wet-lab record can settle

1. Whether the low CoASH in shBCAT1 reflects fewer cells harvested or a genuine collapse of
   the CoA pool. The first is an artefact, the second is a finding.
2. Whether the existing Figure 4B values are tracer-matched and whether they carry any loading
   normalisation. Figure 4B could not be reconstructed from the workbook during the Aug 2026
   provenance audit.

## Valeryl (C5) enrichment in batch 240911 has no lab cross-check

Found November 2026 while checking the denominator for Figs S14/S15.

In sheet `240911`:
- The **abundance (AUC) block** carries complete per-isotopologue valeryl peak areas — **675 of
  675 cells** populated.
- The **enrichment block** carries **none — 0 of 675 cells**. Valeryl is the only one of the nine
  species for which the lab supplied no enrichment in this batch.

Every C5 enrichment value reported for batch 240911 in this re-analysis (Figs S11, S13, S15) is
therefore computed here by non-negative least squares on the raw isotopologue areas, with no
lab-supplied value to check against. In batch 240312, where the lab *did* supply valeryl
enrichment, our independent correction disagreed with theirs by up to 22.3 percentage points.

Verified by `code/analysis/25_valeryl_provenance_240911.py`.

Mitigating points: the values are internally consistent and far above the 1.065% noise ceiling
(replicate spread 27.7–30.3% and 28.7–29.8% in the two arms of Fig S15), and the headline claim —
that the K27M/KO *ratio* of C5 enrichment is 1.00 — is robust to a systematic correction error
because any such error applies equally to both arms. **Action: ask the Snyder lab for their
valeryl enrichment for 240911, or confirm it was withheld deliberately.**

## Two denominator conventions are now in use

- Figs S7–S13 and scripts 01–21: **nine channels** (free CoASH + eight acyl-CoAs, valeryl
  excluded) — matches published Fig 4B.
- Figs S14/S15 and scripts 22–24: **ten channels** (valeryl included), because in K27M-DM vs
  KO-DM the C5 channel is 12.9% vs 39.6% of the pool and excluding it discards two-fifths of the
  KO pool.

In that contrast the switch adds a constant **+0.527 ± 0.005 log₂** to every shared species, so
rankings are preserved but the zero point moves, and CoASH, propionyl and 3HMG change sign. In
every other contrast tested, including valeryl changes nothing (≤ 0.09 log₂). Never compare
log₂FCs across the two conventions without accounting for the offset.

## NNLS zeros are detection limits, not measurements

Where the natural-abundance correction returns exactly 0.00 for every replicate in a group — as
3HMG M+2 does in KO in both the HPLM and the differentiation contrasts — that is the non-negative
least-squares boundary, i.e. below detection, not a measured zero. A Welch t-test against a
zero-variance group is degenerate and its p value must not be quoted. Report such nodes
qualitatively (present in every replicate of one group, undetectable in every replicate of the
other, against the stated noise ceiling).
