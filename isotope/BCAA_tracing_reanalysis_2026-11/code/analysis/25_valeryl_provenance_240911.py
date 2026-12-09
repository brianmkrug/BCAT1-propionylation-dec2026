# 25_valeryl_provenance_240911.py
# Where do the C5 (valeryl) enrichment values for batch 240911 come from?
# Answer: not from the lab. The AUC block carries complete per-isotopologue valeryl peak areas
# (675/675 cells) but the enrichment block carries NONE (0/675) — the only species of the nine
# with no lab-supplied enrichment in this batch. Every C5 enrichment figure in Figs S11, S13,
# S15 is therefore this pipeline's own NNLS correction with no lab value to check against.
# In batch 240312, where the lab DID supply valeryl enrichment, we disagreed by up to 22.3 pp.
import os as _os; REPO_ROOT = _os.environ.get("BCAT1_REPO") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "..", ".."))  # publication: repo-relative root
WORKBOOK = _os.environ.get("BCAT1_ACYLCOA_WORKBOOK") or (REPO_ROOT + "/isotope/Snyder_2026summary.xlsx")  # see DATA_AVAILABILITY.md
import pandas as pd
F=WORKBOOK
d=pd.read_excel(F,sheet_name='240911',header=None)
hA=[str(x) for x in d.iloc[5]];  A=d.iloc[6:81]
hE=[str(x) for x in d.iloc[83]]; E=d.iloc[84:159]
MET=['3HB-CoA','3HMG-CoA','Acetyl-CoA','Butyryl-CoA','Glutaryl-CoA','Malonyl-CoA',
     'Propionyl-CoA','Succinyl-CoA','Valeryl-CoA']
print(f"{'species':15s} {'AUC iso cells':>14s} {'lab enr cells':>14s}")
for m in MET:
    ai=[j for j,c in enumerate(hA) if c==m or c.startswith(m+' - 13C')]
    ei=[j for j,c in enumerate(hE) if c==m or c.startswith(m+' - 13C')]
    an=int(A[ai].apply(pd.to_numeric,errors='coerce').notna().sum().sum())
    en=int(E[ei].apply(pd.to_numeric,errors='coerce').notna().sum().sum())
    print(f"{m:15s} {an:14d} {en:14d}" + ("   <-- NO LAB CROSS-CHECK" if en==0 else ""))
