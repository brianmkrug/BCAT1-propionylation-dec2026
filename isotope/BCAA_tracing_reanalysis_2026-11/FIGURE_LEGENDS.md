# Figure legends — BCAA acyl-CoA tracing re-analysis

Every figure in this folder was generated from a single source workbook supplied by the
Snyder lab. Nothing is taken from the previously derived sheets in `isotope/`; all
isotopologue distributions were re-derived from raw peak areas (see *Common methods*).

**Source workbook:** `Snyder_2026summary.xlsx`, 2 sheets.

| Sheet | Excel rows | Block | Contents |
|---|---|---|---|
| `240312` | header 6, data 7–56 | AUC | raw isotopologue peak areas, 50 samples × 13 species |
| `240312` | header 60, data 61–110 | Isotopologue Enrichment | lab-supplied corrected %, 8 species (incl. valeryl, **no** glutaryl) |
| `240312` | header 113, data 114–163 | Sum(Peak Area) | summed areas, populated for acetyl / CoASH / propionyl / succinyl only |
| `240911` | header 6, data 7–81 | AUC | raw isotopologue peak areas, 75 samples × 9 species + CoASH |
| `240911` | header 84, data 85–159 | Isotopologue Enrichment (%) | lab-supplied corrected %, 8 species (incl. glutaryl, **valeryl columns empty**) |
| `240911` | header 162, data 163–237 | Sum(Peak Area) | summed areas, all 9 species + CoASH |

**Sample design**

| Batch | Line | Conditions | Tracers | n |
|---|---|---|---|---|
| 240312 | BT245, DIPGXIII | K27M, KO | Ile, Val (+ unlabelled, K27M only) | 5 per cell |
| 240911 | DIPGXIII | K27M, KO, K27M-DM, KO-DM, K27M-HPLM, KO-HPLM, K27M-shNT, K27M-shBCAT1 | Leu, Ile, Val (+ unlabelled, K27M only) | 5 per cell |
| 240911 | BT245 | K27M, KO | Leu | 5 per cell |

Tracers (confirmed from Cambridge Isotope Laboratories lot labels, Nov 2026):
L-Isoleucine **CLM-2248-H-0.05 (¹³C₆, 99%)** — carbon only;
L-Valine **CNLM-442-H-0.25 (¹³C₅, 99%; ¹⁵N, 99%)**;
L-Leucine **CNLM (¹³C₆, 99%; ¹⁵N, 99%)**. All at 1:1 with unlabelled, 24 h.

---

## Common methods applied to every figure

**Natural-abundance correction.** For each batch × cell line × species, the measured
isotopologue vector of the *unlabelled control samples from that batch* was normalised to
sum 1 and used to build a lower-triangular convolution matrix. Each sample's measured
vector was deconvolved against it by non-negative least squares (`scipy.optimize.nnls`)
and renormalised to 100%. Script: `code/analysis/02_natural_abundance_correction.py`.
Output: `data/derived/mid_corrected_all.csv` (1,324 sample × species rows).

*Reference used per batch:* 240312 uses the line-matched K27M unlabelled controls; 240911
has unlabelled controls for DIPGXIII K27M only, and these are used for all 240911 samples
including BT245 — agreed with the Snyder group on the basis that the lines are closely
comparable and natural abundance is a property of the molecule.

**Validation.** Against the lab-supplied enrichment where it exists: Pearson r = 0.941 over
4,025 values; median |difference| 0.09 pp (240911) and 0.33 pp (240312). Per-species medians
in 240312: succinyl 0.14, butyryl 0.23, propionyl 0.24, 3HMG 0.25, acetyl 0.25, malonyl 0.56,
3HB 0.39 — and **valeryl 1.93 pp (max 22.3 pp)**, the one channel where the two corrections
disagree materially.

**M+1 is excluded from every figure.** It is species-independent, tracks acetyl-CoA M+1 at
r = 0.93–0.97 across 22 conditions, appears in species that cannot receive one carbon from
the tracer, and is present only with the two ¹⁵N-containing tracers (valine and leucine:
2.17–9.83% across BCAT1-intact conditions) and not with the ¹³C-only isoleucine tracer
(0.25–1.01%, indistinguishable from unlabelled controls). It is therefore ¹⁵N on the CoA
backbone, not BCAA carbon. "Skeleton isotopologue" below means M+5 for C5 esters, M+4 for
isobutyryl, M+3 for propionyl and succinyl, M+2 for acetyl-derived species.

**Limit of quantitation.** Derived empirically as mean + 2 SD of M1–M5 in the unlabelled
controls, per batch per species (`data/derived/noise_ceiling.json`). Working threshold
**1.0%**. Species exceeding it badly and excluded from all figures: crotonoyl-CoA (80.7%),
2M2PE-CoA (35.2%), lactyl-CoA (16.4%), acetoacetyl-CoA (7.3%), and valeryl-CoA in 240312 (6.3%).

**Statistics.** Welch unequal-variance two-tailed t-tests throughout, matching the
convention of the existing Figure 4D/4E/S4B. Benjamini–Hochberg FDR where stated.
All comparisons are n = 5 vs 5 within a single tracer unless the legend says otherwise.

---

## Fig S1 — Atom-resolved map of BCAA carbon into acyl-CoAs
`figures/Fig_S1_BCAA_atom_map.{png,svg}` · report `reports/Fig_S1_BCAA_atom_map_report.{png,pdf}`

**Plotted:** no measured axis. A carbon-position schematic: each circle is one carbon of the
parent amino acid, filled when ¹³C-labelled, numbered by its position in the parent. Badges
carry single measured values for orientation.

**Values shown and their source:** DIPGXIII K27M-shNT, batch 240911, corrected MIDs —
isoleucine C5-CoA M+5 33.2%, propionyl-CoA M+3 21.6%, succinyl-CoA M+3 3.5%, acetyl-CoA
M+2 0.8%, 3HMG-CoA M+2 2.5%; valine C4-CoA M+4 6.2%, propionyl-CoA M+3 0.6%; leucine
C5-CoA M+5 24.1%, mitochondrial HMG-CoA M+5 0.2%, acetyl-CoA M+2 1.4%, 3HB-CoA M+3 6.3%,
cytosolic HMG-CoA M+2 5.0%.

**Caveat:** this was the first figure of the series and predates two corrections. It states
the M+1 mechanism as ¹⁵N-or-CO₂ undecided (now resolved to ¹⁵N, Fig S2) and it reports
C5 values from 240911 that the lab did not itself compute. Retained for the atom mapping,
which is unchanged; use Fig S2 onward for numbers.

---

## Fig S2 — Three branches quantified, K27M vs KO
`figures/Fig_S2_data_audit_three_branch.{png,svg}` · report `reports/Fig_S2_data_audit_three_branch_report.{png,pdf}`

**Y axis:** molar enrichment (%) of the skeleton isotopologue. **Bars:** mean, error bars SD,
n = 5. Solid = K27M, outlined = KO; full-opacity pair = DIPGXIII, ghosted pair = BT245.
Dashed amber line = 1.0% noise floor.

**Source rows:** isoleucine and valine branches from batch 240312 (K27M vs KO, both lines);
leucine branch from batch 240911 (K27M vs KO, both lines). Isoleucine C5 node shows the
**lab-supplied** enrichment from the 240312 Isotopologue Enrichment block, not the NNLS
re-derivation — see caveat.

**Values (DIPGXIII K27M / KO; BT245 K27M / KO):**
Ile C5-CoA M+5 33.3 / 29.0; 43.6 / 37.9 · Ile propionyl M+3 21.4 / 14.6; 26.7 / 11.8 ·
Ile succinyl M+3 3.34 / 0.98; 6.99 / 1.23 · Ile cytosolic HMG M+2 2.06 / 0.08; 1.36 / 1.93 ·
Val C4-CoA M+4 7.46 / 16.64; 1.19 / 1.27 · Val propionyl M+3 0.06 / 0.77; 0.19 / 0.00 ·
Leu C5-CoA M+5 27.1 / 32.5; 7.9 / 11.0 · Leu mito HMG M+5 0.02 / 0.02; 0.38 / 0.00 ·
Leu 3HB M+3 1.88 / 0.21; 0.96 / 0.47 · Leu cytosolic HMG M+2 3.25 / 1.68; 2.98 / 2.38.

**Inset statistics:** per-replicate succinyl M+3 ÷ propionyl M+3 — DIPGXIII 0.158 vs 0.069
(p = 0.006), BT245 0.262 vs 0.103 (p = 0.001), DMEM 0.149 vs 0.078 (p = 0.106).

**Caveat — C5 node.** The 240312 valeryl channel has a contaminated unlabelled reference
(DIPGXIII reads M+8 at 11.6% in cells with no tracer; a C5 acyl chain cannot carry eight ¹³C).
Lab-supplied and NNLS corrections differ by up to 22.3 pp there. The lab-supplied values are
shown. **Do not publish the 240312 C5 node in either version.**

---

## Fig S3 — shNT vs shBCAT1 destinations, DIPGXIII
`figures/Fig_S3_shBCAT1_destinations.{png,svg}` · report `reports/Fig_S3_shBCAT1_destinations_report.{png,pdf}`

**Y axis:** molar enrichment (%) of the skeleton isotopologue. **Bars:** mean ± SD, n = 5.
Solid = shNT, outlined = shBCAT1. Large figure under each pair = shBCAT1 as % of shNT.
All rows from batch 240911, DIPGXIII, conditions `K27M-shNT` and `K27M-shBCAT1`,
tracer-matched.

**Values (shNT → shBCAT1, % retained, p, BH q across all 11 nodes):**

| Branch | Node | Iso | shNT | shBCAT1 | % | p | q |
|---|---|---|---|---|---|---|---|
| Ile | C5-acyl-CoA | M+5 | 33.18 ± 1.24 | 32.05 ± 0.84 | 97 | 0.133 | 0.209 |
| Ile | Propionyl-CoA | M+3 | 21.61 ± 1.77 | 16.09 ± 0.83 | 74 | 0.0009 | 0.003 |
| Ile | Succinyl-CoA | M+3 | 3.49 ± 0.67 | 1.97 ± 0.41 | 56 | 0.004 | 0.011 |
| Ile | HMG-CoA cytosolic | M+2 | 2.49 ± 0.23 | 0.63 ± 0.43 | 25 | 0.0002 | 0.001 |
| Val | C4-acyl-CoA | M+4 | 6.18 ± 1.80 | 3.45 ± 0.69 | 56 | 0.024 | 0.053 |
| Val | Propionyl-CoA | M+3 | 0.65 ± 0.15 | 0.68 ± 0.49 | n.d. | 0.886 | 0.886 |
| Val | Succinyl-CoA | M+3 | 0.27 ± 0.25 | 0.18 ± 0.22 | n.d. | 0.555 | 0.678 |
| Leu | C5-acyl-CoA | M+5 | 24.13 ± 1.46 | 24.45 ± 2.87 | 101 | 0.830 | 0.886 |
| Leu | HMG-CoA mito | M+5 | 0.00 ± 0.00 | 0.03 ± 0.04 | n.d. | 0.242 | 0.332 |
| Leu | 3HB-CoA | M+3 | 6.34 ± 1.54 | 4.17 ± 1.54 | 66 | 0.056 | 0.103 |
| Leu | HMG-CoA cytosolic | M+2 | 5.00 ± 0.50 | 2.19 ± 0.69 | 44 | 0.0003 | 0.001 |

**Inset:** per-replicate succinyl ÷ propionyl 0.161 ± 0.026 → 0.123 ± 0.031, p = 0.072.
Nitrogen readout (mean M+1 over 7 species): Leu 7.03 → 2.46%, Val 3.70 → 0.44%,
Ile 0.74 → 0.09% (no ¹⁵N; at noise). Data: `data/derived/kd_table.csv`.

---

## Fig S4 — Pool and label along each path, shNT vs shBCAT1
`figures/Fig_S4_pool_and_label_paths.{png,svg}` · report `reports/Fig_S4_pool_and_label_paths_report.{png,pdf}`

**Format follows the existing Figure 4D.** Bar height = total abundance (summed isotopologue
peak area for that species) normalised to the **shNT group mean within the same tracer group**;
solid inner portion = that normalised total × the skeleton-isotopologue fraction; error bars
SEM on the total; percentage under each bar = enrichment. n = 5, batch 240911, DIPGXIII.

**Deliberate departure from Fig 4D.** Fig 4D defines the labelled portion as 1 − M0 and I
reproduce its printed values exactly that way (shNT bar 1.00, labelled 0.237). Here the
labelled portion is the **skeleton isotopologue only**. On the 1 − M0 definition the sub-bars
inflate by 1.05–1.10× for isoleucine but 11.4× (valine succinyl), 5.3× (valine propionyl),
8.3× (leucine acetyl) and 3.3× (leucine 3HMG) elsewhere, because those would be mostly ¹⁵N.

**Values:** `data/derived/stacked_both_norm.csv` carries every node under both normalisations.
Raw (shNT → shBCAT1 total; labelled): Ile C5 1.00 → 0.244, 0.334 → 0.078 · Ile propionyl
1.00 → 0.148, 0.214 → 0.024 · Ile succinyl 1.00 → 0.297, 0.034 → 0.006 · Ile HMG 1.00 → 0.248,
0.025 → 0.002 · Val C4 1.00 → 0.560, 0.060 → 0.019 · Val propionyl 1.00 → 0.211 · Val succinyl
1.00 → 0.544 · Leu C5 1.00 → 0.411, 0.239 → 0.102 · Leu 3HB 1.00 → 0.112, 0.064 → 0.004 ·
Leu HMG 1.00 → 0.234, 0.049 → 0.006.

**Loading caveat (amber tags).** Free CoASH is 0.17–0.25 of shNT in the knockdown arm
(p ≤ 0.0001 in all three tracer groups) and cell harvest was confirmed lower. Dividing by
CoASH reverses six of the ten nodes. Nodes tagged green keep direction under both.
**Robust either way:** propionyl-CoA pool (0.15 raw / 0.77 normalised), 3HB-CoA pool
(0.11 / 0.66), and the labelled amounts of propionyl-, succinyl-, HMG- and 3HB-CoA.

---

## Fig S5 — Acyl-CoA composition donuts, shNT vs shBCAT1
`figures/Fig_S5_acylCoA_donut_shNT_shBCAT1.{png,svg}` · report `reports/Fig_S5_acylCoA_donut_shNT_shBCAT1_report.{png,pdf}`

**Plotted:** each species' summed isotopologue peak area as a percentage of the total across
the eight retained species, computed **per sample** then averaged (so each sample is
self-normalising and loading cancels). n = 15 per arm (3 tracer groups × 5), batch 240911,
DIPGXIII. Propionyl-CoA highlighted; valeryl-CoA excluded.

**Values (shNT / shBCAT1, % ± SD):** acetyl 59.02 ± 4.03 / 58.51 ± 2.42 · 3HMG 26.82 ± 7.51 /
22.49 ± 2.92 · butyryl 5.48 ± 1.74 / 6.71 ± 0.98 · succinyl 2.95 ± 1.42 / 4.43 ± 0.74 ·
malonyl 1.97 ± 0.85 / 2.76 ± 1.09 · **propionyl 1.92 ± 0.79 / 1.11 ± 0.39 (1.73×, p = 0.0018)** ·
glutaryl 1.36 ± 0.52 / 3.78 ± 1.65 · 3HB 0.48 ± 0.12 / 0.21 ± 0.05.

**Caveat — peak area is not molar abundance.** Different acyl-CoAs ionise with different
efficiencies. The internal tell: 3HMG-CoA takes 27% of signal and succinyl-CoA 3%, whereas
SILEC-quantified whole-cell data puts acetyl, succinyl and CoASH as the most abundant with
HMG minor. **Valid:** comparing one species between conditions, and order-of-magnitude
framing. **Not valid:** ranking different species by size. Resolving this needs the
internal-standard-normalised concentrations from the Snyder lab.

**Caveat — replication.** The propionyl share result is strong for shNT vs shBCAT1 but does
not replicate across the K27M-vs-KO panels (5.18×, 2.75×, 1.67× in three, flat in two,
0.75× reversed in HPLM). Use composition for the knockdown, not as a replacement for Fig 4B.

---

## Fig S6 — Isoleucine branch in HPLM, K27M vs KO
`figures/Fig_S6_isoleucine_HPLM.{png,svg}` · report `reports/Fig_S6_isoleucine_HPLM_report.{png,pdf}`

**Three quantities per node.** Bar height = pool abundance normalised to the K27M-HPLM group
mean; solid portion = that value × skeleton-isotopologue fraction; percentage under each bar =
enrichment. Error bars SEM. Batch 240911, DIPGXIII, conditions `K27M-HPLM` / `KO-HPLM`,
**isoleucine tracer only, n = 5 vs 5**.

| Node | Iso | Pool K27M | Pool KO | p | Labelled K27M | Labelled KO | p | Enrichment K27M | Enrichment KO | p |
|---|---|---|---|---|---|---|---|---|---|---|
| C5-acyl-CoA | M+5 | 1.00 ± 0.06 | 1.54 ± 0.10 | 0.0023 | 0.158 ± 0.012 | 0.244 ± 0.017 | 0.0040 | 15.78 ± 0.71 | 15.77 ± 0.25 | 0.98 |
| Propionyl-CoA | M+3 | 1.00 ± 0.10 | 0.50 ± 0.05 | 0.0040 | 0.0710 ± 0.0087 | 0.0081 ± 0.0021 | 0.0014 | 7.04 ± 1.01 | 1.71 ± 0.95 | 3e-5 |
| Succinyl-CoA | M+3 | 1.00 ± 0.10 | 0.64 ± 0.13 | 0.060 | 0.0104 ± 0.0014 | 0.0023 ± 0.0005 | 0.0023 | 1.06 ± 0.27 | 0.39 ± 0.23 | 0.0033 |
| HMG-CoA cytosolic | M+2 | 1.00 ± 0.15 | 0.23 ± 0.02 | 0.0058 | 0.0024 ± 0.0010 | 0.0000 | 0.072 | 0.21 ± 0.20 | 0.00 | 0.075 |

**Key feature:** entry enrichment is identical (15.78 vs 15.77, p = 0.98) while propionyl-CoA
enrichment differs 4.1-fold. Identical input, divergent output — the K27M effect is downstream
of the C5 ester without needing a ceiling argument.

**Loading:** free CoASH 2,866,732 ± 592,185 (K27M) vs 1,003,376 ± 275,910 (KO), ratio 0.35,
p = 0.0009. Enrichment row is immune; labelled propionyl survives CoASH normalisation
(0.072 → 0.026, p = 0.006); labelled succinyl does not (p = 0.16).

**Before publishing:** (1) the HMG-CoA node is at the noise floor in both arms (0.21% vs 0.00%
against a 0.17% ceiling) — mark n.d. or drop; (2) valeryl is 35% of acyl-CoA signal in KO-HPLM,
so plot the C5 node as enrichment only, without the pool bar; (3) HPLM lowers labelling overall
(propionyl M+3 7.0% vs 16.9% in DMEM) but the K27M/KO ratio is *larger* (4.1× vs 1.7×) —
state this or a reader will misread the panel. (4) Do not use the succinyl ÷ propionyl ratio
here: 0.150 vs 0.347 inverts, because the KO denominator sits near the noise ceiling.
Data: `data/derived/hplm_nodes.csv`.

---

## Fig S7 — CoA-pool composition in HPLM, K27M vs KO
`figures/Fig_S7_CoA_pool_normalisation_HPLM.{png,svg}` · report `reports/Fig_S7_CoA_pool_normalisation_HPLM_report.{png,pdf}`

**Plotted:** each species as a percentage of **total measured CoA** (eight acyl-CoA species +
free CoASH), computed per sample then averaged. Free CoASH shown as the dashed slice.
Batch 240911, DIPGXIII, `K27M-HPLM` / `KO-HPLM`, isoleucine tracer, n = 5 vs 5.
Valeryl-CoA excluded.

**Values (K27M / KO, % ± SD, KO/K27M, p):** acetyl 40.29 ± 0.66 / 40.39 ± 1.47, 1.00, 0.894 ·
3HMG 28.72 ± 2.80 / 18.41 ± 0.95, 0.64, 0.001 · glutaryl 11.14 ± 1.57 / 6.21 ± 0.30, 0.56, 0.002 ·
butyryl 9.49 ± 1.26 / 23.23 ± 1.29, 2.45, <0.001 · succinyl 3.79 ± 0.78 / 6.33 ± 1.64, 1.67, 0.022 ·
*CoASH 3.50 ± 0.21 / 3.27 ± 0.39, 0.93, 0.282* · malonyl 2.29 ± 0.64 / 0.99 ± 0.27, 0.43, 0.008 ·
**propionyl 0.58 ± 0.11 / 0.78 ± 0.06, 1.34, 0.014** · 3HB 0.20 ± 0.08 / 0.40 ± 0.03, 2.01, 0.003.

**Denominator validation.** Free CoASH is 3.50% of total CoA in K27M and 3.27% in KO
(p = 0.28), so pool acylation does not differ between genotypes and CoASH is tracking material
rather than metabolism — the normalisation is not circular. The three candidate denominators
agree: free CoASH KO/K27M = 0.35, summed acyl-CoA 0.37, total CoA 0.37. **Total CoA is the
recommended denominator** because it is invariant to redistribution between free and acylated
forms. A composition plot needs no denominator at all, being self-normalising.

**Direction reverses after normalisation.** Propionyl-CoA is 1.34× *higher in KO* once
normalised (p = 0.014) where raw peak area says K27M is 1.98× higher (p = 0.004). The reversal
is entirely the 2.7× total-CoA difference. Read alongside the enrichment from the same samples
(7.04% vs 1.71%, 4.1×): K27M cells do not hold a larger propionyl-CoA pool, they hold one that
is far more isoleucine-derived.

**Accompanying table — tracer-matched 5 vs 5 across all genotype pairs**
(`data/derived/matched_pairs.csv`; FC = K27M/KO, so > 1 supports the Fig 4B direction):

| Comparison | Tracer | CoASH KO/K27M | Propionyl raw | ÷ total CoA | Verdict |
|---|---|---|---|---|---|
| DIPGXIII 240312 | Ile | 0.61 (p = 0.18) | 11.45 (p = 0.002) | 7.40 (p < 0.0001) | holds |
| BT245 240911 | Leu | 0.94 (p = 0.40) | 2.59 (p < 0.0001) | 2.73 (p < 0.0001) | holds |
| DIPGXIII 240911 | Leu | 0.31 (p = 0.0001) | 4.46 (p = 0.0007) | 1.77 (p = 0.0001) | holds, attenuated |
| DIPGXIII 240312 | Val | 0.60 (p = 0.19) | 3.73 (p = 0.15) | 2.84 (p = 0.060) | trend |
| BT245 240312 | Ile | 0.92 (p = 0.81) | 1.26 (p = 0.14) | 1.11 (p = 0.25) | null |
| BT245 240312 | Val | 0.32 (p = 0.059) | 1.75 (p = 0.012) | 1.09 (p = 0.41) | null once normalised |
| DIPGXIII DMEM | Ile | 0.82 (p = 0.11) | 1.07 (p = 0.74) | 0.92 (p = 0.42) | null |
| DIPGXIII HPLM | Ile | 0.35 (p = 0.0009) | 1.98 (p = 0.004) | 0.75 (p = 0.014) | reverses |

All eight are n = 5 vs 5 within one tracer. Loading is significantly different in only two of
eight. The elevation of propionyl-CoA in K27M survives normalisation in three comparisons at
p ≤ 0.0001, spanning both cell lines, both batches and two tracers, plus one trend.

---

## Fig S8 — Propionyl-CoA abundance, raw and normalised, all genotype comparisons
`figures/Fig_S8_propionyl_abundance_raw_vs_normalised.{png,svg}` · report `reports/Fig_S8_..._report.{html,png,pdf}`

**Panel A — as provided.** Y axis is the workbook's own **Sum(Peak Area), Relative Abundance
(AUC)** value for propionyl-CoA, read directly from sheet 240911 rows 163–237 and sheet
240312 rows 114–163, with no transformation. Axis labelled ×10⁶.

**Panel B — normalised.** The same values divided, per sample, by **total CoA** = free CoASH
plus the summed isotopologue peak area of the eight retained acyl-CoA species (acetyl, 3HMG,
butyryl, succinyl, malonyl, propionyl, glutaryl, 3HB). **Valeryl-CoA is excluded** from the
denominator as a contaminated channel. Axis is propionyl-CoA as a percentage of that pool.

**Both panels:** bars are group means, error bars SEM, dots are the five individual biological
replicates. Welch unequal-variance two-tailed t-test, uncorrected. Fold change is K27M ÷ KO.
Every one of the eight comparisons is **n = 5 vs 5 within a single tracer** — no pooling.

**What the Sum(Peak Area) column is.** Verified by recomputation: it is a plain arithmetic sum
of the raw isotopologue peak areas from the AUC block, matching to a maximum absolute
difference of 0.000000 across all 125 samples in both sheets. **No normalisation of any kind** —
not to a group total, not to an internal standard. "Relative abundance" is the loose MS sense
that peak area is a relative rather than absolute measure. Using it as-is assumes equal cell
material per sample. The sum truncates at a species-specific isotopologue (3HB-CoA M0–M4,
3HMG-CoA M0–M6, malonyl-CoA M0–M3, propionyl-CoA M0–M5); including the trailing columns
changes totals by 0.002–0.2% for well-behaved species and 5.8% for valeryl-CoA.

**Values (K27M ÷ KO, raw → normalised, with p):**

| Comparison | Tracer | Raw FC | p | Norm FC | p |
|---|---|---|---|---|---|
| DIPGXIII · 240312 | Ile | 11.57 | 0.0017 | 7.54 | <0.0001 |
| BT245 · 240911 | Leu | 2.59 | <0.0001 | 2.74 | <0.0001 |
| DIPGXIII · 240911 | Leu | 4.46 | 0.0007 | 1.77 | 0.0001 |
| DIPGXIII · 240312 | Val | 3.73 | 0.155 | 2.85 | 0.063 |
| BT245 · 240312 | Ile | 1.26 | 0.151 | 1.11 | 0.267 |
| BT245 · 240312 | Val | 1.75 | 0.011 | 1.10 | 0.398 |
| DIPGXIII · DMEM | Ile | 1.07 | 0.744 | 0.92 | 0.423 |
| DIPGXIII · HPLM | Ile | 1.99 | 0.0040 | 0.75 | 0.014 |

Group means, panel A (K27M / KO, ×10⁶): 6.13 / 4.87 · 6.19 / 3.53 · 5.36 / 0.46 · 2.12 / 0.57 ·
2.41 / 0.93 · 1.46 / 0.33 · 0.53 / 0.49 · 0.47 / 0.24.
Panel B (K27M / KO, % of total CoA): 1.69 / 1.52 · 1.32 / 1.21 · 2.37 / 0.31 · 1.11 / 0.39 ·
1.91 / 0.70 · 1.21 / 0.69 · 3.32 / 3.63 · 0.58 / 0.77.

**Reading.** Three comparisons hold in both panels at p ≤ 0.0001, spanning both lines, both
batches and two tracers. Normalisation is not uniformly deflationary — DIPGXIII 240312
isoleucine *gains* significance (p = 0.0017 → p < 0.0001) because dividing out loading
variation tightens the groups. Two comparisons change verdict: BT245 240312 valine loses
significance (1.75×, p = 0.011 → 1.10×, p = 0.398; that pair has CoASH KO/K27M = 0.32), and
DIPGXIII HPLM reverses (1.99× → 0.75×).

**Replicate-level data:** `data/derived/propionyl_bars_data.csv` (per-sample sheet value,
CoASH, total CoA, and percentage); summary in `propionyl_bars_summary.csv`.

---

## Fig S9 — CoA-pool composition, K27M vs KO, nine species

`figures/Fig_S9_CoA_species_composition.{png,svg}` · report
`reports/Fig_S9_CoA_species_composition_report.{html,png,pdf}`
Generator `code/figures/figS9_species_composition.py` (+ `head19.html`), values from
`code/analysis/28_figS9_species_composition.py` → `data/derived/figS9_species.json`.

**Samples:** batch 240911, **[U-¹³C₆,¹⁵N]leucine arm only**, stem-cell medium, conditions `K27M`
and `KO`, BT245 and DIPGXIII, n = 5 per group.

**What is plotted.** One panel per CoA species, stacked vertically, propionyl-CoA first and the
remaining eight ordered by descending mean log₂(K27M/KO) across the two lines. Within each panel
the two cell lines are the rows (BT245 above, DIPGXIII below) and the paired horizontal bars are
K27M (red, `#c0392b`) and KO (blue, `#2166ac`). Bars are group means of that species as a
percentage of the sample's own total CoA pool — free CoASH plus all nine acyl-CoA channels
plotted here — error bars SEM, open circles the five replicates. **The x scale is set
independently for each species**, because the species span two orders of magnitude (0.5% to
63% of the pool); tick steps are forced to round values. Welch two-tailed p is printed to the
right of a pair **only where p < 0.05**; the four blank positions are 3HB-CoA in both lines,
succinyl-CoA in DIPGXIII and 3HMG-CoA in DIPGXIII. Valeryl-CoA is excluded as a contaminated
channel.

**Values (% of total CoA pool, mean ± SEM; p = Welch two-tailed):**

| Species | BT245 K27M | BT245 KO | p | DIPGXIII K27M | DIPGXIII KO | p |
|---|---|---|---|---|---|---|
| Propionyl-CoA | 1.91 ± 0.07 | 0.70 ± 0.03 | < 0.0001 | 1.21 ± 0.05 | 0.69 ± 0.04 | < 0.0001 |
| Succinyl-CoA | 15.07 ± 0.57 | 6.13 ± 0.35 | < 0.0001 | 3.66 ± 0.60 | 3.78 ± 0.21 | ns |
| CoASH | 6.11 ± 0.18 | 5.51 ± 0.17 | 0.0386 | 4.44 ± 0.19 | 3.52 ± 0.13 | 0.0055 |
| Acetyl-CoA | 57.22 ± 0.59 | 62.79 ± 0.75 | 0.0005 | 54.82 ± 0.28 | 41.53 ± 0.66 | < 0.0001 |
| Malonyl-CoA | 1.49 ± 0.09 | 3.14 ± 0.14 | < 0.0001 | 4.08 ± 0.13 | 2.04 ± 0.09 | < 0.0001 |
| 3HB-CoA | 1.30 ± 0.09 | 1.73 ± 0.16 | ns | 0.56 ± 0.02 | 0.52 ± 0.04 | ns |
| Butyryl-CoA | 7.49 ± 0.22 | 3.88 ± 0.18 | < 0.0001 | 6.44 ± 0.27 | 17.33 ± 0.77 | < 0.0001 |
| 3HMG-CoA | 4.38 ± 0.15 | 11.52 ± 0.66 | 0.0003 | 21.75 ± 0.69 | 20.00 ± 0.84 | ns |
| Glutaryl-CoA | 5.02 ± 0.09 | 4.61 ± 0.14 | 0.0426 | 3.03 ± 0.11 | 10.59 ± 0.71 | 0.0003 |

**Headline.** Propionyl-CoA is the only acyl-CoA whose share of the pool is significantly
**higher in K27M in both lines** (+1.45 log₂, p < 0.0001 in BT245; +0.82, p < 0.0001 in
DIPGXIII). Free CoASH is also modestly higher in K27M in both lines (+0.15 and +0.33 log₂), so
the propionyl result is not an artefact of the free/acylated split. Every other species either
moves in opposite directions between the two lines (acetyl-, malonyl-, butyryl-, glutaryl-CoA)
or is significant in one line only (succinyl-, 3HMG-CoA) or in neither (3HB-CoA).

**Caveat — compositional data.** Dividing by total CoA makes the nine values sum to 100%, so
they are not independent: butyryl- and glutaryl-CoA fall as shares in DIPGXIII partly because
acetyl-, malonyl- and propionyl-CoA take more. Per-species statements hold; statements about
several species moving together do not.

**Data:** `data/derived/fig4b_leu_abundances.csv` (per-sample values, CoASH, total CoA);
`data/derived/figS9_species.json` (per-replicate values, SEM, Welch p, log₂FC as plotted).
Provenance of the published Figure 4B panel these samples also feed — its reconstruction and the
published-vs-normalised comparison — is recorded separately in
`code/analysis/15_figure4B_reconstruction_and_normalisation.py` and
`data/derived/fig4b_comparison.csv`, and is no longer part of this figure.

---

## Fig S10 — shNT vs shBCAT1: loading, denominator choice, and CoA-pool composition

**Files:** `figures/Fig_S10_shBCAT1_CoA_pool_composition.{png,svg}`, `_dark.png`
**Report:** `reports/Fig_S10_S11_shBCAT1_normalisation_report.{html,pdf,png}`
**Code:** `code/analysis/16_shBCAT1_total_CoA_normalisation.py` → `code/figures/figS10_composition.py`
**Data:** `data/derived/shbcat1_abundances.csv` (per-sample), `data/derived/shbcat1_composition.csv`
(all 36 scope × species rows), `data/derived/figS10.json` (figure payload)

**Samples.** DIPGXIII only, batch 240911, sheet `240911`, `Sum(Peak Area), Relative Abundance (AUC)`
block (header row 162, data rows 163–237). Conditions `K27M-shNT` and `K27M-shBCAT1`, all three
tracer arms, n = 5 per arm, 30 samples in total. Welch's two-tailed t-test throughout; no
multiple-testing correction is applied within this figure.

**Top left — "Total CoA pool collapses with knockdown".** Bars are the raw summed peak area of the
whole CoA pool for each sample, i.e. free CoASH plus the eight acyl-CoAs that Figure 4B reports
(Acetyl, 3HMG, Succinyl, Butyryl, Glutaryl, Malonyl, Propionyl, 3HB), divided by 10⁶. Four
groups: all 15 v 15 pooled, then each 5 v 5 tracer arm. Dots are individual samples, error bars SEM.
The red multiplier below each pair is mean(shBCAT1)/mean(shNT) on these raw values.
Pooled ×0.306, p = 1.0 × 10⁻⁸; Ile ×0.261, Val ×0.367, Leu ×0.276.

**Top right — "…and the pool re-acylates".** Same samples, but the quantity plotted is
free CoASH expressed as a *percentage of that sample's total CoA*. This is the test of whether
CoASH is an acceptable loading reference. It is not: pooled 5.52% → 3.71% (×0.671, p = 1.5 × 10⁻⁵),
and significant in every arm separately (Ile ×0.748, p = 3.1 × 10⁻⁵; Val ×0.679, p = 9.3 × 10⁻⁴;
Leu ×0.608, p = 0.021). Contrast the HPLM K27M/KO case in Fig S7, where the same quantity was
3.50% vs 3.27%, p = 0.28, and CoASH was therefore acceptable there.

**Middle — "Composition of the CoA pool".** Nine panels, one per detected species. Plotted value
is that species' Sum(Peak Area) divided by the same sample's total CoA, × 100, i.e. percent of pool.
All three tracer arms pooled, 15 v 15. Solid bar = shNT, dashed bar = shBCAT1, dots = the 15
individual samples, error bars SEM. Each panel is scaled independently; the number at the top of the
y-axis is that panel's maximum. Below each pair: log₂(shBCAT1/shNT) of the group means of the
normalised values, coloured green if significantly up, red if significantly down, grey if p ≥ 0.05,
with the Welch p beneath.

**Bottom — "Does it hold in every tracer arm?"** One row per species, ordered by pooled log₂FC.
Coloured circles are the normalised log₂FC within each 5 v 5 tracer arm (I = isoleucine, V = valine,
L = leucine); a filled circle means p < 0.05 within that arm, a hollow one p ≥ 0.05. The vertical
tick is the pooled 15 v 15 estimate. The connecting line is amber where the pooled result is
significant but the arms disagree. The right-hand tag is the verdict: *consistent* (same sign in all
three arms, spread < 1 log₂ unit, pooled p < 0.05), *size varies* (same sign but spread > 1 log₂
unit), *sign flips* (arms disagree in direction), *no change* (pooled p ≥ 0.05).

| Species | shNT (% of CoA) | shBCAT1 (% of CoA) | log₂FC | p | I / V / L | verdict |
|---|---|---|---|---|---|---|
| Propionyl | 1.82 ± 0.19 | 1.07 ± 0.10 | **−0.76** | 0.0025 | −0.79 / −0.81 / −0.64 | consistent |
| 3HB | 0.451 ± 0.029 | 0.200 ± 0.012 | **−1.17** | 2.0 × 10⁻⁷ | −1.31 / −0.94 / −1.28 | consistent |
| CoASH | 5.52 ± 0.29 | 3.71 ± 0.07 | **−0.58** | 1.5 × 10⁻⁵ | −0.42 / −0.56 / −0.72 | consistent |
| 3HMG | 25.4 ± 1.8 | 21.7 ± 0.7 | −0.23 | 0.079 | −0.04 / −0.36 / −0.23 | no change |
| Acetyl | 55.8 ± 0.9 | 56.3 ± 0.6 | +0.02 | 0.592 | +0.01 / +0.04 / −0.00 | no change |
| Butyryl | 5.15 ± 0.43 | 6.44 ± 0.24 | +0.32 | 0.016 | −0.16 / +0.60 / +0.64 | sign flips |
| Malonyl | 1.86 ± 0.21 | 2.66 ± 0.27 | +0.52 | 0.026 | −0.54 / +1.06 / +0.90 | sign flips |
| Succinyl | 2.79 ± 0.35 | 4.27 ± 0.19 | +0.61 | 0.0012 | +0.14 / +0.51 / +1.45 | size varies |
| Glutaryl | 1.29 ± 0.13 | 3.64 ± 0.41 | +1.50 | 4.7 × 10⁻⁵ | +1.74 / +1.31 / +1.23 | consistent |

**What to take from it.** Propionyl-CoA's *share* of the CoA pool falls 1.70-fold and does so by a
near-identical amount in all three tracer arms. This is the loading-independent form of the Fig 4D
claim: the fall is not explained by the smaller shBCAT1 harvest. 3HB-CoA, free CoASH (down) and
glutaryl-CoA (up) are equally consistent. Butyryl and malonyl reverse direction between arms and
should not be reported from these data; succinyl keeps its sign but its magnitude spans a ten-fold
range across arms.

**Denominator sensitivity — valeryl.** The 240911 Sum(Peak Area) block *does* carry a valeryl (C5)
column for all 30 samples, and it is 3.6% (shNT) to 4.0% (shBCAT1) of the pool. It is left out of
the denominator here so that the denominator matches the nine-species convention used in Figs S7
and S9 and in published Fig 4B. Adding it changes nothing: total CoA ×0.3063 → ×0.3074, and every
species' log₂FC moves by at most 0.011 (propionyl −0.762 → −0.764, p 0.0025 → 0.0014). No sign and
no significance call changes. Recomputed in `code/analysis/18_valeryl_denominator_sensitivity.py`.

**Caveats.** (i) Compositional constraint — the nine shares sum to 100%, so they are not
independent; a fall in one species' share is partly a statement about the others. Per-species
claims hold; joint claims do not. (ii) These are peak areas, not concentrations, so shares are
shares of signal, not of moles. (iii) The ×0.306 total-CoA drop is almost certainly cell number,
but nothing in this dataset can separate "fewer cells" from "genuinely smaller CoA pool per cell";
only a protein or cell count from the harvest, or internal-standard-normalised concentrations from
the Snyder lab, could.

---

## Fig S11 — Pool and labelled fraction along each BCAA branch, shNT vs shBCAT1

**Files:** `figures/Fig_S11_figureS4v2_normalised_pool.{png,svg}`, `_dark.png`
**Reports:** `reports/Fig_S11_pool_and_label_report.{html,pdf}` (standalone) and the S11 section of
`reports/Fig_S10_S11_shBCAT1_normalisation_report.{html,pdf,png}`
**Code:** `code/analysis/17_figureS4v2_pool_and_label.py` (data) →
`code/figures/figS11_pool_and_label_v2.py` + `head18.html`
**Data:** `data/derived/s4v2_nodes.csv`
**Supersedes:** Fig S4, which plotted raw AUC and a CoASH-normalised variant — both confounded by
the smaller shBCAT1 harvest.

**Format (revised Nov 2026).** Rebuilt in the panel-b style of Fig S2 v2: white ground, a thin
black frame around every plot, replicate points as open white circles, SEM error bars, and gene
names on the reaction arrows. **Each y axis is scaled independently**, so every node is readable
on its own terms. Colour is the branch — **valine purple, isoleucine orange, leucine green** — with
the **bold shade for shNT and a lighter shade of the same hue for shBCAT1**. Within each bar the
**solid lower portion is the labelled part of the pool** and the pale upper portion the unlabelled
remainder, giving four tones of one hue per panel. The percentage printed under each bar is that
pool's labelled fraction.

The SVG carries its own scoped `<style>` block under `#figS11`, so it can be dropped into any
report page without colliding with that page's CSS.

**Two p values per node**, printed above each panel: `pool` is Welch's on the normalised pool,
`label` is Welch's on the corrected isotopologue percentage. Both are quoted below.

**What is plotted.** Bar height = metabolite Sum(Peak Area) ÷ that sample's **total CoA** (free
CoASH + all nine acyl-CoAs), divided by the shNT group mean so shNT = 1.00 at every node. The
solid portion = that normalised pool × the natural-abundance-corrected skeleton isotopologue
(M+5 for the C5 esters, M+4 isobutyryl, M+3 propionyl / succinyl / 3HB, M+2 HMG). Correction by
non-negative least squares against the DIPGXIII unlabelled control. DIPGXIII K27M only, batch
240911, n = 5 v 5. Abundances and MIDs are joined on the numeric `Sample #`, not the BK id.

| Branch | Node | isotopologue | pool, shBCAT1 (shNT = 1) | p (pool) | % labelled, NT → KD | p (label) |
|---|---|---|---|---|---|---|
| Isoleucine | C5-acyl-CoA | M+5  2-methylbutyryl | 0.93 | 0.336 | 33.18 → 32.05 | 0.133 |
| Isoleucine | Propionyl-CoA | M+3 | 0.58 | 0.003 | 21.61 → 16.09 | 0.0009 |
| Isoleucine | Succinyl-CoA | M+3 | 1.11 | 0.438 | 3.49 → 1.97 | 0.004 |
| Isoleucine | HMG-CoA cytosolic | M+2 | 0.97 | 0.723 | 2.49 → 0.63 | 0.0001 |
| Isoleucine | Acetyl-CoA | M+2  from ACAT1 | 1.00 | 0.892 | 0.76 → 0.09 | < 0.0001 |
| Valine | C4-acyl-CoA | M+4  isobutyryl | 1.52 | 0.006 | 6.18 → 3.45 | 0.024 |
| Valine | Propionyl-CoA | M+3 | 0.57 | 0.028 | 0.65 → 0.68 | 0.886 |
| Valine | Succinyl-CoA | M+3 | 1.42 | 0.175 | 0.27 → 0.18 | 0.555 |
| Leucine | C5-acyl-CoA | M+5  isovaleryl | 1.48 | 0.013 | 24.13 → 24.45 | 0.830 |
| Leucine | 3HB-CoA | M+3  via acetoacetate | 0.41 | 0.0008 | 6.34 → 4.17 | 0.056 |
| Leucine | HMG-CoA cytosolic | M+2 | 0.85 | 0.301 | 5.00 → 2.19 | 0.0001 |
| Leucine | Acetyl-CoA | M+2  from HMGCL | 1.00 | 0.954 | 1.41 → 0.57 | 0.007 |

**Acetyl-CoA panels (added Nov 2026).** The isoleucine and leucine rows end with acetyl-CoA M+2 —
the two-carbon unit the atom map of Fig S2 v2 predicts from ACAT1 cleavage (isoleucine C4 C5) and
from HMGCL (leucine C2 C3). **Valine has no acetyl panel: valine is purely glucogenic and produces
no acetyl unit.** Acetyl-CoA carries no inbound arrow because it branches off mid-pathway rather
than following the node to its left; the isotopologue sub-label names the step it comes from.

These two panels separate pool from flux more cleanly than any other node in the figure. The
acetyl-CoA **pool is untouched** by knockdown — ×1.00 in the isoleucine arm (p = 0.892) and ×1.00
in the leucine arm (p = 0.954) — which is expected, since acetyl-CoA is 55–62% of the whole CoA
pool and is fed overwhelmingly by glucose and glutamine. But the **labelled fraction collapses**:
0.76% → 0.09% from isoleucine (p < 0.0001) and 1.41% → 0.57% from leucine (p = 0.007). Against the
0.434% empirical noise ceiling for acetyl-CoA in batch 240911, the isoleucine-derived signal goes
from just above background to undetectable, and the leucine-derived signal from clearly above it to
barely above it. BCAT1 knockdown does not change how much acetyl-CoA the cell holds; it removes the
BCAA carbon from it.

**What the figure supports.**
1. **Propionyl-CoA's pool halves from both entry arms** — ×0.58 from isoleucine (p = 0.003) and
   ×0.57 from valine (p = 0.028), two independent tracers at the same magnitude.
2. **The labelled fraction falls further than the pool, and more the further downstream.**
   Isoleucine arm: propionyl 21.6% → 16.1% (p = 0.0009), succinyl M+3 3.5% → 2.0% (p = 0.004),
   HMG M+2 2.5% → 0.6% (p &lt; 0.0001). Entry and exit both fall — reduced throughput, not a
   backed-up pool.
3. **Entry esters are not reduced.** C5 is flat in the isoleucine arm (×0.93, p = 0.336); C5 rises
   in the leucine arm (×1.48, p = 0.013) with labelling unchanged (24.1% → 24.5%, p = 0.830); C4
   rises in the valine arm (×1.52, p = 0.006). The constriction is downstream of the
   branched-chain ester, not at it.
4. **Do not report the succinyl pool.** ×1.11 (p = 0.438) from isoleucine and ×1.42 (p = 0.175)
   from valine; its *labelled fraction* is solid, its pool is not.

**Caveats.** The compositional constraint from Fig S10 applies — shares of a closed pool are not
independent. The labelled sub-bar is a product of two measured quantities and carries both their
errors; the SEM drawn is on the pool only, and the `label` p value is on the isotopologue
percentages, not on the product. See also the DATA_CAVEATS entry on valeryl having no lab-supplied
enrichment in batch 240911 — every C5 value here is this pipeline's own NNLS correction with no
lab cross-check.

---

## Fig S12 — Stem-cell vs differentiation: loading, denominator, and CoA-pool composition

**Files:** `figures/Fig_S12_stemcell_vs_differentiation_composition.{png,svg}`, `_dark.png`
**Report:** `reports/Fig_S12_S13_differentiation_report.{html,pdf,png}`
**Code:** `code/analysis/19_differentiation_vs_stemcell_composition.py` and
`21_two_BCAT1_loss_models_compared.py` → `code/figures/figS12_composition_differentiation.py`
**Data:** `data/derived/dm_abundances.csv`, `dm_composition.csv`, `dm_cmp.json`

**Samples.** DIPGXIII only, batch 240911, sheet `240911`, Sum(Peak Area) block (rows 163–237).
`K27M-shNT` (stem-cell medium) vs `K27M-DM` (differentiation medium, BCAT1 expression lost),
**[U-¹³C₆]isoleucine arm only**, n = 5 v 5 — tracer-matched, same batch, same line. Welch's
two-tailed t-test; no multiple-testing correction within the figure.

**Top left.** Raw summed peak area of the whole CoA pool (free CoASH + the eight acyl-CoAs that
Fig 4B reports), ÷ 10⁶. **×0.136, p = 1.5 × 10⁻⁴** — a 7.4-fold drop, against 3.3-fold for
shBCAT1. Every one of the nine species falls by 1.1 to 3.6 log₂ units before normalisation.

**Top right.** Free CoASH as a percentage of that total, the test of whether CoASH can serve as the
reference: **4.64% → 3.75%, ×0.808, p = 2.0 × 10⁻⁴**. It cannot. Total CoA can, being invariant to
free/acylated redistribution. Adding the valeryl channel moves the loading ratio 0.136 → 0.144 and
no species' log₂FC by more than 0.09.

**Middle.** Each of the nine species as a percentage of total CoA. Solid = stem cell (SC), dashed =
differentiation (DM), dots = the 5 replicates, error bars SEM, each panel independently scaled.
log₂(DM/SC) and Welch p beneath.

| Species | Stem cell (% of CoA) | Differentiation (% of CoA) | log₂FC | p | raw log₂FC | shBCAT1 log₂FC |
|---|---|---|---|---|---|---|
| 3HB | 0.40 ± 0.05 | 1.37 ± 0.08 | **+1.77** | 2.3 × 10⁻⁵ | -1.11 | -1.31 |
| Glutaryl | 1.73 ± 0.11 | 2.42 ± 0.06 | **+0.48** | 0.002 | -2.38 | +1.74 |
| Propionyl | 2.71 ± 0.18 | 3.32 ± 0.07 | **+0.30** | 0.025 | -2.61 | -0.79 |
| Succinyl | 3.73 ± 0.22 | 4.42 ± 0.20 | +0.25 | 0.051 | -2.62 | +0.14 |
| Acetyl | 57.80 ± 1.08 | 62.10 ± 0.56 | **+0.10** | 0.012 | -2.78 | +0.01 |
| CoASH | 4.64 ± 0.10 | 3.75 ± 0.10 | **-0.31** | 2.2 × 10⁻⁴ | -3.20 | -0.42 |
| 3HMG | 19.73 ± 1.46 | 15.80 ± 0.52 | -0.32 | 0.052 | -3.22 | -0.04 |
| Butyryl | 6.86 ± 0.35 | 5.37 ± 0.21 | **-0.35** | 0.009 | -3.22 | -0.16 |
| Malonyl | 2.41 ± 0.24 | 1.45 ± 0.10 | **-0.73** | 0.013 | -3.60 | -0.54 |

**Bottom.** The two routes to losing BCAT1 plotted against a shared reference — the same shNT
isoleucine arm. K = shBCAT1, D = differentiation; a filled marker means p < 0.05 for that model;
an amber connector and an "opposite" tag mark species that move in opposite directions with at
least one of the two significant.

**What to take from it.** 3HB-CoA's share rises **3.4-fold** (+1.77, p = 2.3 × 10⁻⁵) — the largest
move in the panel and the one species whose raw signal barely falls, a ketone-body / β-oxidation
signature consistent with an oligodendrocyte-lineage shift. Everything else is a modest
compositional shift. **The two BCAT1-loss models do not agree on pools:** across the nine species
the profiles are essentially uncorrelated (r = −0.19), and propionyl (−0.79 vs +0.30) and 3HB
(−1.31 vs +1.77) move in opposite directions. Pool composition in the differentiated arm is a
differentiation phenotype, not a BCAT1 phenotype, and must not be presented as a second line of
evidence for the knockdown result.

**Caveats.** (i) Compositional constraint — the nine shares sum to 100%; with acetyl-CoA at 58–62%
of the pool, a small move in it forces the others, so per-species claims hold and joint claims do
not. (ii) The stem-cell arm is shNT, hairpin-transduced and selected, while the differentiation arm
is not, so the contrast carries a transduction difference on top of the medium difference; no
better tracer-matched control exists in 240911, because the untransduced K27M stem-cell samples
were given leucine. (iii) Peak areas, not concentrations.

---

## Fig S13 — Isoleucine branch, stem cell vs differentiation

**Files:** `figures/Fig_S13_isoleucine_branch_differentiation.{png,svg}`, `_dark.png`
**Report:** shared with Fig S12
**Code:** `code/analysis/20_isoleucine_branch_differentiation.py` →
`code/figures/figS13_isoleucine_branch_differentiation.py`
**Data:** `data/derived/dm_nodes.csv`

**Construction.** Same four isoleucine-branch nodes as the Ile lane of Fig S11, same transforms.
**Row 1:** bar height = metabolite ÷ that sample's total CoA, divided by the stem-cell group mean
so SC = 1.00; the shaded sub-bar is that normalised pool × the natural-abundance-corrected skeleton
isotopologue, so its height is the labelled part of the pool on the same axis. Solid outline =
stem cell, dashed = differentiation; dots are the 5 replicates, error bars SEM on the pool.
**Row 2:** the corrected isotopologue percentage itself, which is independent of loading — the
readout that survives the 7.4-fold harvest difference. The italic line under each node gives the
shBCAT1 value from Fig S11 for comparison. Isotopologues: M+5 C5 (2-methylbutyryl), M+3 propionyl
and succinyl, M+2 cytosolic HMG. Correction by NNLS against the DIPGXIII unlabelled control.

| Node | iso | % labelled SC | % labelled DM | p | % labelled shBCAT1 | pool DM (SC = 1) | p | pool shBCAT1 |
|---|---|---|---|---|---|---|---|---|
| C5-acyl-CoA | M+5 | 33.18 | 29.07 | 6.6 × 10⁻⁴ | 32.05 | **1.79** | 1.2 × 10⁻⁶ | 0.93 |
| Propionyl-CoA | M+3 | 21.61 | 16.91 | 0.003 | 16.09 | **1.23** | 0.025 | 0.58 |
| Succinyl-CoA | M+3 | 3.49 | 2.47 | 0.104 | 1.97 | 1.19 | 0.051 | 1.11 |
| HMG-CoA cytosolic | M+2 | 2.49 | 1.88 | 0.011 | 0.63 | 0.80 | 0.052 | 0.97 |

**The result worth reporting.** Isoleucine carbon entry falls at every node on differentiation —
C5 33.2% → 29.1% (p = 6.6 × 10⁻⁴), propionyl 21.6% → 16.9% (p = 0.0026), cytosolic HMG
2.49% → 1.88% (p = 0.011); succinyl falls 3.49% → 2.47% but does not reach significance
(p = 0.104). **Two independent ways of removing BCAT1 converge on the same propionyl-CoA
enrichment:** 21.6% in control, 16.1% with shBCAT1, 16.9% on differentiation. The pools diverge
completely; the flux readout does not.

**But the pools behave differently, and the figure says so.** The C5 ester pool nearly doubles
(×1.79, p = 1.2 × 10⁻⁶) while its labelled fraction falls, so the *absolute* labelled C5 rises
(×1.57, p = 6.6 × 10⁻⁵) and labelled propionyl is unchanged (×0.97, p = 0.671). Isoleucine carbon
is not leaving the branch in absolute terms here — it is being diluted by a larger unlabelled C5
pool. Under shBCAT1 the labelled amount fell at every node. Both models lower enrichment; they do
so by different mechanisms, and the figure should be described that way rather than as a
replication.

**Not used here but available:** `KO-DM` with isoleucine, n = 5, in the same batch. The K27M-vs-KO
contrast *within* the differentiated state — whether residual isoleucine flux is K27M-dependent
once BCAT1 is already down — is a tracer-matched 5 v 5 that has not been run.

**Caveats.** All of Fig S12's caveats apply, in particular the shNT-vs-untransduced comparator
issue. The labelled sub-bar is a product of two measured quantities and carries both their errors;
the SEM shown is on the pool, and the p value quoted on row 2 is on the isotopologue percentages.

---

## Fig S14 — K27M vs KO in differentiation medium: loading, the denominator, and composition

**Files:** `figures/Fig_S14_K27M_vs_KO_differentiation_composition.{png,svg}`, `_dark.png`
**Report:** `reports/Fig_S14_S15_K27M_vs_KO_DM_report.{html,pdf,png}`
**Code:** `code/analysis/22_K27M_vs_KO_differentiation_composition.py`,
`23_K27M_vs_KO_DM_ten_channel_composition.py` → `code/figures/figS14_composition_K27M_vs_KO_DM.py`
**Data:** `data/derived/dmko_abundances.csv`, `dmko_composition.csv`, `dmko_composition10.csv`,
`dmko_loading.json`

**Samples.** DIPGXIII, batch 240911, Sum(Peak Area) block (rows 163–237). `K27M-DM` vs `KO-DM`,
**[U-¹³C₆]isoleucine arm only**, n = 5 v 5 — tracer-matched, same batch, same line, same medium.
Welch's two-tailed t-test.

**Loading is matched, for the first time in this series.** Total CoA across all ten detected
channels is **×1.193 KO/K27M, p = 0.287**. Raw values in this contrast are
therefore not purely a cell-count readout.

**But the usual denominator fails here, and this figure departs from Figs S7–S13 because of it.**
The C5 (valeryl) channel is **12.9% of the K27M pool and 39.6% of the KO pool**
(×3.07, p = 2.1 × 10⁻⁵). The nine-channel denominator used elsewhere in this series
excludes that channel — which here means discarding two-fifths of the KO pool and inflating every
other KO share. **Fig S14 and Fig S15 therefore use the ten-channel denominator.** Free CoASH is
not usable either: **3.27% vs 2.27% of the ten-channel pool, p = 3.1 × 10⁻⁵**.
It *appears* constant (3.75% vs 3.77%, p = 0.94) only when the C5 channel is excluded — an
artefact of that exclusion, not evidence that CoASH is stable.

**Panels.** Top: total CoA (ten channels, ÷10⁶), free CoASH as a percentage of it, and the C5
channel as a percentage of it; dots are the 5 replicates, error bars SEM, ratio and Welch p below
each pair. Middle: all ten channels as a percentage of the ten-channel pool, each panel
independently scaled, with log₂(K27M/KO) and p beneath. Bottom: each species' log₂(K27M/KO) under
both denominators, marker "9" vs "10", filled when p < 0.05 for that denominator; amber connector
and tag mark a sign change.

| Channel | K27M (% of pool) | KO (% of pool) | log₂FC (10-ch) | p | log₂FC (9-ch) | |
|---|---|---|---|---|---|---|
| 3HB | 1.19 ± 0.07 | 0.03 ± 0.01 | **+5.22** | 5.7 × 10⁻⁵ | +4.71 |  |
| Malonyl | 1.26 ± 0.09 | 0.14 ± 0.06 | **+3.21** | 1.9 × 10⁻⁵ | +2.69 |  |
| Acetyl | 54.09 ± 0.38 | 23.72 ± 0.51 | **+1.19** | 1.6 × 10⁻¹⁰ | +0.66 |  |
| CoASH | 3.27 ± 0.09 | 2.27 ± 0.05 | **+0.53** | 3.1 × 10⁻⁵ | -0.00 | sign flips |
| Propionyl | 2.89 ± 0.06 | 2.20 ± 0.24 | **+0.40** | 0.040 | -0.13 | sign flips |
| 3HMG | 13.77 ± 0.47 | 13.95 ± 0.65 | -0.02 | 0.821 | -0.55 |  |
| Butyryl | 4.68 ± 0.19 | 7.28 ± 0.29 | **-0.64** | 1.5 × 10⁻⁴ | -1.17 |  |
| Succinyl | 3.85 ± 0.18 | 6.42 ± 0.60 | **-0.74** | 0.011 | -1.27 |  |
| Glutaryl | 2.11 ± 0.06 | 4.34 ± 0.52 | **-1.04** | 0.012 | -1.57 |  |
| C5 (valeryl) | 12.90 ± 0.22 | 39.64 ± 1.28 | **-1.62** | 2.1 × 10⁻⁵ | — |  |

**The denominator switch is a constant +0.527 ± 0.005 log₂** across all nine shared species — it is
exactly the pool-size ratio — so the *ranking* is untouched and only the zero point moves. Three
species change sign with it: **CoASH (−0.00 → +0.53), propionyl (−0.13 → +0.40) and 3HMG
(−0.55 → −0.02)**. Any claim about those three is a claim about which pool definition was chosen
and should not be made from this contrast.

**Robust to the choice:** 3HB-CoA (+5.22 / +4.71), malonyl (+3.21 / +2.69) and acetyl
(+1.19 / +0.66) higher in K27M; glutaryl (−1.04 / −1.57), succinyl (−0.74 / −1.27), butyryl
(−0.64 / −1.17) and the C5 channel (−1.62) higher in KO.

**Caveats.** The compositional constraint applies (shares sum to 100%; acetyl alone is 24–54% of
the pool). Peak areas, not concentrations. The C5 channel co-elutes 2-methylbutyryl and
isovaleryl, but with isoleucine as the only tracer here the labelled part is 2-methylbutyryl.

---

## Fig S15 — Isoleucine branch, K27M vs KO in differentiation medium

**Files:** `figures/Fig_S15_isoleucine_branch_K27M_vs_KO_DM.{png,svg}`, `_dark.png`
**Report:** shared with Fig S14
**Code:** `code/analysis/24_isoleucine_branch_K27M_vs_KO_DM.py`,
`26_replication_HPLM_vs_DM.py` → `code/figures/figS15_isoleucine_branch_K27M_vs_KO_DM.py`
**Data:** `data/derived/dmko_nodes.csv`, `replication.json`

**Construction.** Four isoleucine-branch nodes. **Row 1:** bar height = metabolite ÷ that sample's
**ten-channel** total CoA, divided by the KO group mean so KO = 1.00; shaded sub-bar = that
normalised pool × the corrected skeleton isotopologue. Solid = K27M, dashed = KO. **Row 2:** the
corrected isotopologue percentage itself, loading-independent, with the empirical noise ceiling for
that species drawn as an amber dashed line (C5 1.065%, propionyl 0.977%, succinyl 0.475%, HMG
0.168%). **Row 3:** the K27M/KO ratio of the labelled fraction in two independent conditions —
HPLM (H, from Fig S6/S7) and differentiation medium (D) — on a log scale.

| Node | iso | % labelled K27M | % labelled KO | K27M/KO | p | pool K27M (KO = 1) | p | labelled amount K27M/KO |
|---|---|---|---|---|---|---|---|---|
| C5-acyl-CoA | M+5 | 29.07 | 29.20 | 1.00× | 0.821 | 0.33 | 2.1 × 10⁻⁵ | 0.32× |
| Propionyl-CoA | M+3 | 16.91 | 10.17 | 1.66× | 2.3 × 10⁻⁴ | 1.32 | 0.040 | 2.25× |
| Succinyl-CoA | M+3 | 2.47 | 0.75 | 3.28× | 0.016 | 0.60 | 0.011 | 2.01× |
| HMG-CoA cytosolic | M+2 | 1.88 | n.d. | — | *degenerate* | 0.99 | 0.821 | — |

**Entry is identical; everything downstream is not.** The C5 ester carries **29.07% vs 29.20%**
isoleucine carbon (p = 0.82) — the two genotypes take isoleucine into the branch at
indistinguishable rates. One enzymatic step later propionyl-CoA is **16.91% vs 10.17% (1.66×,
p = 2.3 × 10⁻⁴)**, succinyl is **2.47% vs 0.75%
(3.28×, p = 0.016)**, and cytosolic HMG M+2 is
**1.88% in K27M and undetectable in KO**.

**Pool and enrichment together give a substrate-accumulation signature.** KO holds **3.1× more
labelled C5 ester** than K27M (labelled amount ×0.32, p = 1.4 × 10⁻⁵) at an identical enrichment,
yet K27M carries **2.25× more labelled propionyl-CoA** (p = 7.4 × 10⁻⁵) and 2.0× more labelled
succinyl (p = 0.052). Labelled isoleucine carbon piles up at the ester in KO and gets through to
propionyl in K27M — what a block at the ACAT1 step looks like from the metabolite side.

### Replication against HPLM

| Node | HPLM K27M | HPLM KO | ratio | DM K27M | DM KO | ratio |
|---|---|---|---|---|---|---|
| C5-acyl-CoA | 15.78 | 15.77 | 1.00× | 29.07 | 29.20 | 1.00× |
| Propionyl-CoA | 7.04 | 1.71 | 4.12× | 16.91 | 10.17 | 1.66× |
| Succinyl-CoA | 1.06 | 0.39 | 2.70× | 2.47 | 0.75 | 3.28× |
| HMG-CoA cytosolic | 0.21 | n.d. | — | 1.88 | n.d. | — |

Two independent conditions, two media, the same signature: **the entry ratio is 1.00 in both**
(p = 0.98 HPLM, p = 0.82 DM) while every downstream node diverges. This is the strongest form of
the Figure 4 argument available in this dataset.

**Two statistical cautions.**
1. **The HMG node is all-or-nothing, and its p value is not usable.** All five KO replicates return
   exactly 0.00% because the non-negative least-squares correction clamps them at its boundary —
   "below the detection limit", not a measured zero. A Welch test against a zero-variance group is
   degenerate, so the p value the script prints for that node must not be quoted. Report it
   qualitatively: 1.36–2.21% in every K27M replicate against a 0.17% noise ceiling, and nothing
   detectable in any KO replicate. The same holds for the HPLM HMG node.
2. **Propionyl's *pool* (×1.32, p = 0.040) is denominator-dependent** and should be treated as
   unresolved; its *enrichment* is not and is safe to report.

### Provenance note — the C5 enrichment has no lab cross-check in batch 240911

Checked in `code/analysis/25_valeryl_provenance_240911.py`:

- The **abundance block** of sheet `240911` carries complete per-isotopologue valeryl peak areas —
  **675 of 675 cells** populated.
- The **enrichment block** carries **no valeryl data at all — 0 of 675 cells**. It is the only
  species of the nine for which the lab supplied no enrichment in this batch.

So every C5 enrichment value in Figs S11, S13 and S15 is this pipeline's own NNLS correction of the
raw isotopologue areas, with **no lab-supplied value to check it against**. In batch 240312, where
the lab did supply valeryl enrichment, the independent correction disagreed with theirs by up to
22.3 percentage points.

The C5 numbers are internally consistent (replicate spread 27.7–30.3% K27M, 28.7–29.8% KO, far
above the 1.065% noise ceiling), and the headline claim — that the *ratio* between genotypes is
1.00 — is robust to a systematic correction error, since any such error applies to both arms
equally. But before submission it is worth asking the Snyder lab for their valeryl enrichment for
240911, or confirming they withheld it deliberately.

---

## Fig S2 v2 — BCAA carbon atom map (panel a) above the quantified three branches (panel b)

**Files:** `figures/Fig_S2v2_BCAA_atom_map_and_three_branch.{png,svg}`
**Report:** `reports/Fig_S2v2_BCAA_atom_map_and_three_branch_report.{html,pdf,png}`
**Code:** `code/analysis/27_figS2v2_node_values.py` (data) → `code/figures/figS2v2_figure.py`
(whole figure) + `head17.html`, `export_S2v2.js`
**Data:** `data/derived/figS2v2_nodes.json` — per-replicate values, SEM and Welch p for all 11
measured nodes.

**Formatting (revised Nov 2026).** White ground throughout; every plot carries a thin black frame
and a labelled y axis (`Enrichment (%)`, ticks at 0 / half / max). **K27M = `#c0392b`, KO =
`#2166ac`** — the `conditions` block of `BCAT1/BCAT1_figure_palette.json`, at full saturation in
both cell lines (an earlier draft used a pale fill for BT245 and a non-canonical blue; both are
gone). DIPGXIII and BT245 are distinguished by position and the bold group label under the axis,
not by colour. Open white circles are the five individual replicates; error bars are **SEM**; a
grey dashed line marks that species' empirical noise ceiling. **p values (Welch, two-tailed) sit
above each K27M/KO comparison**; bar value labels, the narrative side-blocks and the per-node
annotation text of the original figure have all been removed, leaving only axis labels, species
labels and gene names on the reaction arrows. Isoleucine is drawn in **orange** in panel a, not
blue, so it is not confused with the KO category. There is no dark variant — the figure is white
by design, and `_dark.png` is a copy of the light render kept only so the file set stays uniform.

**One linear y axis for the whole figure.** All fifteen panels share a single linear scale,
**0–50% of pool**, ticks every 10%, labelled on the first panel of each lane with matching tick
marks on the rest. The global data maximum is 45.3% (isoleucine C5, BT245 K27M), so nothing is
clipped. Every node is therefore directly comparable with every other node in the figure, across
branches as well as along them.

**Nodes with little label sit flat on the baseline, and that is the result.** On this scale the
tallest bar in each panel measures: Ile C5 122 px, propionyl 75, succinyl 20, HMG 6, acetyl 3;
Val C4 47, propionyl 2, succinyl 0.1, acetyl n/a; Leu C5 91, HMG-mito 1, 3HB 5, HMG-cyt 9,
acetyl 1. The quantitative values and the Welch p for each comparison are printed above each pair
and tabulated below, so the near-zero panels are not reporting less information than the tall
ones — they are showing that isoleucine and leucine carbon does not reach acetyl-CoA, that valine
carbon does not reach propionyl- or succinyl-CoA, and that mitochondrial HMG-CoA is not formed.

Alternatives were tried and rejected: per-panel autoscaling (readable but it flattens the
trajectory and makes noise look like signal), a shared log₁₀ axis and a shared log₂ axis with the
sub-noise region shaded (both readable at every node, but they give visual weight to differences
that sit inside the noise band). The linear common scale is the version of record.

**Noise ceilings.** The grey dashed line in each panel is that species' empirical noise ceiling for
that batch (script 03). On a 0–50% axis these sit 0.5–4 px above the baseline, so they read as a
line just above zero rather than as a band — which is the correct impression for channels whose
whole signal is at background.

**Acetyl-CoA panels (added Nov 2026).** Panel a predicts an M+2 acetyl-CoA from isoleucine (ACAT1
cleavage, carbons C4 C5) and from leucine (HMGCL, carbons C2 C3), so each of those lanes now ends
with the measured acetyl-CoA M+2. No arrow runs into these panels because acetyl-CoA branches off
mid-pathway rather than following the preceding node; the sub-label names the step it comes from.
The result is the point of including them — **there is essentially no acetyl-CoA labelling**:

| Lane | Line | K27M | KO | p | noise ceiling |
|---|---|---|---|---|---|
| Ile | DIPGXIII | 0.072 | 0.000 | 0.344 | 0.675 |
| Ile | BT245 | 0.919 | 0.835 | 0.859 | 0.675 |
| Leu | DIPGXIII | 0.458 | 0.483 | 0.857 | 0.434 |
| Leu | BT245 | 0.495 | 0.353 | 0.370 | 0.434 |

Every value sits at or barely above the empirical noise ceiling for acetyl-CoA in that batch, and
no comparison approaches significance. The explanation is dilution, not absent flux: acetyl-CoA is
55–62% of the whole CoA pool in these cells while propionyl-CoA is 1–3%, so the same molar flux
out of ACAT1 produces roughly 20–50× lower enrichment. Valine's fifth panel is left empty with the
label "not produced from valine" — valine is purely glucogenic, as panel a shows.

**Do not plot acetyl-CoA M+1 for the leucine lane.** Panel a predicts one M+1 acetyl unit from
leucine (the C6 carbon paired with the MCC-fixed CO₂). It cannot be tested here: the leucine tracer
carried ¹⁵N, M+1 is dominated by ¹⁵N on the CoA backbone, and the measured acetyl-CoA M+1 in that
arm runs 6.7–13.9% — an order of magnitude above anything the ¹³C route could produce.

**Panel b is now computed, not hard-coded.** The original Fig S2 carried 44 typed-in means.
Script 27 recomputes every node from the per-replicate data and asserts agreement with those 44
values; all reproduce to ≤0.06 pp, and every group is n = 5. Node sources: Ile and Val lanes from
batch 240312, Leu lane from 240911. The **isoleucine C5 node uses the lab-supplied enrichment**
from the 240312 Isotopologue Enrichment block (not the NNLS re-derivation); every other node is
the NNLS value. **The original `Fig_S2_*` files remain untouched** — v2 has always written to its
own `Fig_S2v2_*` stem, and this reformat was rendered to a scratch stem and reviewed before being
written there.

### Panel a — atom map (no data)

Layout modelled on Green et al., *Nat Chem Biol* 2016;12:15–21, Fig 2a
([PMID 26571352](https://pubmed.ncbi.nlm.nih.gov/26571352/),
[doi:10.1038/nchembio.1961](https://doi.org/10.1038/nchembio.1961)), extended in two ways that
matter for this manuscript: the **BCAT1** step is drawn explicitly (Green et al. start at BCKDH),
and each branch is carried past the first acyl-CoA — to **succinyl-CoA** for valine and
isoleucine, and to the **three acetyl units** for leucine.

**Conventions.** Filled circle = carbon from the [U-¹³C] tracer, coloured by branch. Open white
circle = carbon from CO₂, i.e. unlabelled. Grey circle = a tracer carbon leaving as CO₂. The
number inside each circle is that carbon's position **in the parent amino acid**, carried through
every rearrangement. Black dashed line = the bond cleaved by the named thiolase/lyase.

**Valine (5 C).** BCAT1 then BCKDH removes **C1** as CO₂ → isobutyryl-CoA (M+4). ACAD8 / ECHS1 /
HIBCH / HIBADH give methylmalonate semialdehyde, in which **C4** is the aldehyde and **C2** the
carboxyl. ALDH6A1 attaches CoA to C4 and releases **C2** as the second CO₂ → propionyl-CoA
(C4 C3 C5, M+3). PCC fixes an unlabelled bicarbonate carbon and MMUT rearranges, so succinyl-CoA
is M+3 with the **free carboxylate being the fixed CO₂**.

**Isoleucine (6 C).** BCKDH removes **C1** → 2-methylbutyryl-CoA (M+5). ACAT1 cleaves
2-methylacetoacetyl-CoA between C3 and C4, giving **propionyl-CoA (C2 C3 C6, M+3)** and
**acetyl-CoA (C4 C5, M+2)** — the only branch that yields both a three- and a two-carbon unit.
Succinyl-CoA as for valine.

**Leucine (6 C).** BCKDH removes **C1** → isovaleryl-CoA (M+5). MCC **fixes** a CO₂ carbon, which
becomes the C5 carboxyl of HMG-CoA (M+5 of 6). HMGCL cleaves between HMG C2 and C3, giving
**acetyl-CoA (C2 C3, M+2)** and **acetoacetate (M+3 of 4)**. Thiolysis of acetoacetate gives one
further **M+2** acetyl-CoA (C5 C4) and one **M+1** acetyl-CoA (C6 plus the fixed CO₂ carbon). So
leucine delivers three acetyl units — M+2, M+2 and M+1 — and the M+1 is a genuine ¹³C₁ species,
not a correction artefact.

**Why the succinyl-CoA extension is there.** Succinyl-CoA M+3 is labelled at C1–C3 with the
bicarbonate-derived carbon as the free carboxylate. Once SCS releases free succinate the molecule
is symmetric, so the two ends are interchangeable — but the two *internal* carbons are labelled in
both orientations. Any acetyl-CoA made from that oxaloacetate by cataplerosis (PEPCK or malic
enzyme) and PDH is built from OAA C2 + C3, which is therefore **always M+2, on the first pass,
regardless of the symmetric step**. ATP-citrate lyase, by contrast, returns the acetyl group that
citrate synthase donated, so citrate cleavage alone does *not* move succinyl-derived label into
acetyl-CoA.

### Panel b — node values

| Lane | Node | iso | DIPGXIII K27M / KO | p | BT245 K27M / KO | p |
|---|---|---|---|---|---|---|
| Ile | C5-acyl-CoA | M+5 | 33.26 / 28.98 | 0.080 | 43.56 / 37.94 | 0.022 |
| Ile | Propionyl-CoA | M+3 | 21.44 / 14.57 | 0.0002 | 26.66 / 11.77 | <0.0001 |
| Ile | Succinyl-CoA | M+3 | 3.34 / 0.97 | 0.0002 | 6.99 / 1.23 | 0.0006 |
| Ile | HMG-CoA | M+2 | 2.06 / 0.08 | 0.001 | 1.36 / 1.93 | 0.281 |
| Ile | Acetyl-CoA | M+2 | 0.072 / 0.000 | 0.344 | 0.919 / 0.835 | 0.859 |
| Val | C4-acyl-CoA | M+4 | 7.46 / 16.64 | 0.0002 | 1.19 / 1.27 | 0.693 |
| Val | MMSA | — | not measured — no channel | | | |
| Val | Propionyl-CoA | M+3 | 0.06 / 0.77 | 0.002 | 0.19 / 0.00 | 0.037 |
| Val | Succinyl-CoA | M+3 | 0.01 / 0.05 | 0.459 | 0.00 / 0.00 | — |
| Val | Acetyl-CoA | — | not produced from valine | | | |
| Leu | C5-acyl-CoA | M+5 | 27.10 / 32.50 | 0.0002 | 7.88 / 11.04 | 0.426 |
| Leu | HMG-CoA mito | M+5 | 0.02 / 0.02 | 0.988 | 0.38 / 0.00 | <0.0001 |
| Leu | 3HB-CoA | M+3 | 1.88 / 0.21 | 0.011 | 0.96 / 0.47 | 0.027 |
| Leu | HMG-CoA cyt | M+2 | 3.25 / 1.68 | 0.0004 | 2.98 / 2.38 | 0.080 |
| Leu | Acetyl-CoA | M+2 | 0.458 / 0.483 | 0.857 | 0.495 / 0.353 | 0.370 |

Read against the noise ceilings drawn on each panel (per batch, from script 03): the whole
**valine** lane downstream of the C4 ester sits at or below its noise line, **HMG-CoA mito** is
below it in both DIPGXIII arms, and **both acetyl-CoA panels** sit on it. Those are the nodes to
describe as not detected rather than as measured differences, however small their p value.

**Caveats carried over.** The 240312 valeryl channel has a contaminated unlabelled reference
(DIPGXIII reads M+8 at 11.6% with no tracer), lab-supplied and NNLS corrections differ by up to
22.3 pp, and **the C5 node of the isoleucine lane must not be published in either version**.
Separately, see the DATA_CAVEATS entry on valeryl having no lab-supplied enrichment at all in
batch 240911.

**Open question raised by the atom map.** Panel b labels two nodes as cytosolic HMG-CoA. In the
isoleucine arms the measured HMG M+2 runs 1.5–7× the whole-cell acetyl-CoA M+2, against a binomial
expectation of ~3× if HMG-CoA drew from a well-mixed bulk acetyl-CoA pool. A precursor pool more
enriched than the cell average points to the mitochondrial compartment, where ACAT1 generates the
M+2 acetyl-CoA directly. The "cytosolic" label on that node is therefore not established by these
data and should be settled before submission. (HMG M+4 cannot be used to test this: every value
lies at or below the 0.168% noise ceiling for that species.)
