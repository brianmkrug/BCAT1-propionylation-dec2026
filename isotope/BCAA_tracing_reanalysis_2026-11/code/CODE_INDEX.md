# Code index

Run `analysis/01` and `analysis/02` first; everything after reads
`data/derived/mid_corrected_all.csv`. Each script has the workbook path at the top.

## analysis/

| Script | Does | Writes |
|---|---|---|
| `01_extract_raw_blocks.py` | parses the AUC and enrichment blocks out of both sheets into tidy form | `auc_all.csv`, `enr_all.csv` |
| `02_natural_abundance_correction.py` | NNLS correction against batch/line-matched unlabelled controls; agreement check vs lab-supplied enrichment | `mid_corrected_all.csv` |
| `03_noise_floor_from_unlabelled.py` | per-species noise ceilings (mean + 2 SD of M1–M5 in unlabelled controls); species abundance ranking | `noise_ceiling.json` |
| `04a_M1_uniformity.py` | M+1 across species per condition; M+1 in species that cannot receive one carbon | — |
| `04b_M1_shared_source_tests.py` | M+1 vs acetyl-CoA M+1 correlation; BCAT1-dependence; whether M+1 would distort a sum | — |
| `04c_M1_vs_tracer_15N.py` | M+1 grouped by tracer ¹⁵N content; per-species ratio constancy | — |
| `05_isotopologues_above_noise.py` | which isotopologues clear the noise ceiling, per condition | — |
| `06_K27M_vs_KO_enrichment.py` | skeleton-isotopologue enrichment, K27M vs KO, all contexts, BH-corrected | `figure_table.csv` |
| `07_branch_node_table.py` | per-branch node values for the three-branch figure | — |
| `08_shNT_vs_shBCAT1_nodes.py` | knockdown node table, conversion ratio, nitrogen readout | `kd_table.csv` |
| `09a_abundance_and_QC.py` | summed abundance per species; cross-tracer agreement QC; CoASH | `abundance_240911.csv` |
| `09b_pool_and_label_two_normalisations.py` | pool + labelled sub-bar, raw and CoASH-normalised | `stacked_both_norm.csv` |
| `10_species_composition_shares.py` | per-sample species shares of total acyl-CoA signal | `species_shares.csv` |
| `11_HPLM_K27M_vs_KO_nodes.py` | HPLM node table, both normalisations | `hplm_nodes.csv` |
| `12_denominator_validation.py` | is CoASH a fair denominator; four normalisations compared | `hplm_denominators.csv`, `hplm_coa_composition.csv` |
| `13_tracer_matched_5v5_pairs.py` | all eight tracer-matched K27M/KO pairs, raw vs normalised | `matched_pairs.csv` |
| `14_propionyl_raw_vs_normalised_bars.py` | verifies what the Sum(Peak Area) block is; replicate-level propionyl values for Fig S8 | `propionyl_bars_data.csv`, `propionyl_bars_summary.csv` |
| `15_figure4B_reconstruction_and_normalisation.py` | reproduces published Fig 4B exactly; all 9 species raw vs total-CoA-normalised | `fig4b_leu_abundances.csv`, `fig4b_comparison.csv` |
| `16_shBCAT1_total_CoA_normalisation.py` | shNT vs shBCAT1 loading; is CoASH a fair denominator here; composition as % of total CoA, pooled and per tracer arm | `shbcat1_abundances.csv`, `shbcat1_composition.csv`, `figS10.json` |
| `17_figureS4v2_pool_and_label.py` | Fig S11 node table — pool ÷ total CoA (shNT = 1) with the labelled sub-bar; three-way normalisation comparison. Nov 2026: acetyl-CoA M+2 added to the isoleucine and leucine branches (12 nodes) | `s4v2_nodes.csv` |
| `18_valeryl_denominator_sensitivity.py` | does adding the valeryl channel to the denominator change anything (it does not) | — |
| `19_differentiation_vs_stemcell_composition.py` | stem-cell shNT vs differentiation medium on isoleucine; loading, CoASH-denominator test, nine species as % of total CoA | `dm_abundances.csv`, `dm_composition.csv` |
| `20_isoleucine_branch_differentiation.py` | isoleucine-branch nodes for that contrast — pool ÷ total CoA with the labelled sub-bar and the corrected isotopologue | `dm_nodes.csv` |
| `21_two_BCAT1_loss_models_compared.py` | shBCAT1 and differentiation against the same shNT arm; pool profiles vs branch enrichments | `dm_cmp.json` |
| `22_K27M_vs_KO_differentiation_composition.py` | K27M-DM vs KO-DM on isoleucine; loading, CoASH test, nine-channel composition | `dmko_abundances.csv`, `dmko_composition.csv` |
| `23_K27M_vs_KO_DM_ten_channel_composition.py` | same contrast with the ten-channel denominator; both denominators side by side | `dmko_composition10.csv` |
| `24_isoleucine_branch_K27M_vs_KO_DM.py` | isoleucine-branch nodes under both denominators | `dmko_nodes.csv` |
| `25_valeryl_provenance_240911.py` | per-species cell counts in the AUC vs enrichment blocks — shows valeryl has no lab enrichment in 240911 | — |
| `26_replication_HPLM_vs_DM.py` | entry-vs-output ratios in HPLM and differentiation medium side by side | `replication.json` |
| `27_figS2v2_node_values.py` | per-replicate values, SEM and Welch p for every Fig S2 v2 node; checks all 44 hard-coded means from the original figS2 script | `figS2v2_nodes.json` |
| `28_figS9_species_composition.py` | the nine CoA species as % of each sample's total CoA pool, K27M vs KO in BT245 and DIPGXIII (leucine arm, 240911), with Welch p and log₂FC, ranked propionyl-first then by descending mean log₂FC | `figS9_species.json` |

## figures/

`figS1`–`figS9` emit SVG fragments; the matching `head*.html` + `body*.html` wrap them into
the reports. `render.js` produces PNG rasters (2×, light and dark) and full-page report PNGs;
`svgexport.js` inlines computed styles into standalone Illustrator-ready SVG and writes the
report PDFs. Both need playwright.

Figure-to-generator mapping: S1→`gen.py` lineage (`figS1_atom_map.py`), S2→`figS2_*`,
S3→`figS3_*`, S4→`figS4_*`, S5→`figS5_*`, S6→`figS6_*`, S7→`figS7_*`,
S9→`figS9_species_composition.py`,
S10→`figS10_composition.py`, S11→`figS11_pool_and_label_v2.py` (rewritten Nov 2026 to the
Fig S2 v2 panel-b style; emits a self-contained SVG with its own scoped `#figS11` style block, so
`figS10_S11_report.py` can embed it without CSS collisions),
S12→`figS12_composition_differentiation.py`, S13→`figS13_isoleucine_branch_differentiation.py`,
S14→`figS14_composition_K27M_vs_KO_DM.py`, S15→`figS15_isoleucine_branch_K27M_vs_KO_DM.py`.

**Fig S9 was rewritten for publication in Nov 2026** as
`figS9_species_composition.py` (+ `head19.html`, standalone — scoped `#figS9` style block,
no shared head). It reads `figS9_species.json` from script 28 and draws nine stacked
species panels with cell line on the vertical axis, paired K27M/KO horizontal bars, an
independent round-stepped x scale per species, and p values printed only where p < 0.05.
It writes `svg19.txt`/`page19.html` and exports through `exp9.js`, under the new output stem
`Fig_S9_CoA_species_composition.*`. The earlier stem `Fig_S9_figure4B_revisited_normalised.*`
and its `_dark` raster are **superseded** — that version carried the Figure 4B comparison
block, which is now out of the figure; the 4B reconstruction itself survives in script 15 and
`data/derived/fig4b_comparison.csv`.

**Fig S2 v2** is now a single self-contained generator, `figS2v2_figure.py`, which draws both
panels from scratch — it no longer re-executes the original `figS2_three_branch_quantified.py`.
Panel b reads `figS2v2_nodes.json` from script 27 rather than hard-coded means. Styling lives in
`head17.html`; `figS2v2_figure.py` writes `svg2v2.txt`, and `export_S2v2.js` takes a stem argument
so a new render goes to a scratch stem for review before it is copied onto `Fig_S2v2_*`. The
original `Fig_S2_*` outputs are never written by any of this.

S10 and S11 share one report: run `figS10_composition.py` and `figS11_pool_and_label_v2.py`
(they write `svg10.txt` and `svg11.txt`), then `figS10_S11_report.py` to assemble `page10.html`
from `head10.html`, and `export_S10_S11.js` (playwright) for the PNG, SVG and PDF.
S12 and S13 follow the same pattern via `figS12_S13_report.py`, `head12.html` and
`export_S12_S13.js`; S14 and S15 via `figS14_S15_report.py`, `head14.html` and
`export_S14_S15.js`.

**Denominator warning.** Scripts 01–21 and Figs S7–S13 use a NINE-channel total-CoA denominator
(free CoASH + eight acyl-CoAs, valeryl excluded, matching published Fig 4B). Scripts 22–24 and
Figs S14/S15 use TEN channels, because in that one contrast the C5 channel is 12.9% vs 39.6% of
the pool and excluding it is indefensible. Do not compare log₂FCs across the two conventions
without adding the constant offset (+0.527 in that contrast).

**Join gotcha, scripts 16/17 and 19/20.** The abundance block and the enrichment block of sheet `240911` must
be joined on the numeric `Sample #` (column 0), not the BK identifier (column 1). Script 16 carries
both as `sid` and `sample`; scripts 17 and 20 join on `sid`. Joining on the wrong one fails silently and
produces an all-NaN label layer rather than an error.
