# Snapshot: project memory note `isotope-provenance` (as of 2026-11-04)

Copied here so this folder is self-contained. The live version is in the Claude project
memory for BCAT1; this is a point-in-time copy.

---

## isotope/ acyl-CoA tracing — provenance (audited 2026-08-28)

Everything in `isotope/` derives from one file:
`Copy of 240911_LuChao_Brian_BCAA_acylCoA_Trace_Peak Area Summary copy.xlsx`.
No scripts, no intermediate CSVs. Full audit written to `isotope/PROVENANCE_AUDIT.md`.

**Key fact: the workbook contains ZERO formulas.** Every derived sheet is hard-typed, so the
path from raw AUC to molar enrichment is not recorded anywhere in machine-readable form.

### Verified plotting + stats recipe (reproduces the printed values exactly)

Fig 4D, 4E, S4B — from `Plotting shBCAT1`, `Plot SCM`, `Plot HPLM` (HPLM rows only for S4B):
each replicate's labelled and unlabelled propionyl-CoA normalized to the control-group mean
total; bar = group mean of normalized total, black sub-bar = mean normalized labelled
fraction, error = SEM, points = replicates, n = 5/group. Two Welch unequal-variance
two-tailed t-tests per comparison (summed pool; labelled fraction), uncorrected.
Reproduced p = 0.0022/0.0013 (4D), 0.0023/0.0015 (4E), 0.0040/0.0078 (S4B).

Fig 4C — from `K27M-KO molar enrichments`: Welch t per acyl-CoA, Benjamini–Hochberg across
the 7 metabolites within each cell line x tracer. Reproduced q = 3.75e-08 / 3.97e-04 (BT245
Ile propionyl/succinyl) and 6.41e-03 / 6.41e-03 / 1.90e-03 / 7.29e-03 (DIPGXIII Ile
3HMG/acetyl/propionyl/succinyl).

### NOT reconstructable
- Natural-abundance correction algorithm/software used by the lab.
- Molar enrichment formula.
- Fig 4B log2FC + p values: `Sheet2` has paired unkeyed numeric columns and no KO rows.

### Open discrepancies
- DIPGXIII/isoleucine butyryl-CoA reaches q = 0.033 in Fig 4C but is not labelled on the figure.
- Sheet named SCM but Figure 4 axis reads SCF(+)/SCF(-).

### Collaboration + data release (Sep 2026)
- Acyl-CoA LC-MS / isotope tracing done by Nathaniel Snyder's lab.
- Figure 4 acyl-CoA data to be released as supplemental Excel only; manuscript to Cell Press.

### Tracer identity (Nov 2026)
- The isoleucine tracer had NO labelled nitrogen; the valine tracer WAS ¹⁵N-labelled in
  addition to ¹³C. This matters for interpreting M+1 across acyl-CoA species.

### Sample + normalization facts (Nov 2026)
- Cell harvest was significantly lower for shBCAT1 than shNT, and there is no protein
  measurement from the lysates — raw acyl-CoA pool levels in that comparison are not
  normalized to cell input.
- On Snyder-group feedback, C5/valeryl-CoA values will be published for both BT245 and
  DIPGXIII, using the DIPGXIII unlabelled control as the natural-abundance reference for
  both lines.
