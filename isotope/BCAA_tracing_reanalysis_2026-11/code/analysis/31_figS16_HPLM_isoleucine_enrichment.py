# Fig S16: isoleucine trajectory in HPLM, K27M vs KO -- LABELLED FRACTION ONLY.
# Enrichment is a property of the corrected MID, so no CoA-pool denominator enters here
# (that is why figS6_nodes.json reports identical fractions under its ten- and nine-channel
# normalisations). Source of truth is therefore mid_corrected_all.csv alone.
import pandas as pd, json
from scipy import stats

C = pd.read_csv('mid_corrected_all.csv', dtype={'batch': str})
C = C[(C.batch == '240911') & (C.line == 'DIPG13') & (C.tracer == 'Isoleucine-C13')]
NC = json.load(open('noise_ceiling.json'))
K, O = 'K27M-HPLM', 'KO-HPLM'

# Same four nodes, in the same order and with the same display names, as Fig S6 / Fig S15.
# Acetyl-CoA M+2 is deliberately absent: it reads 0.000% in both arms in this batch.
NODES = [('Valeryl-CoA',  'M5', 'C5-acyl-CoA',       'M+5  2-methylbutyryl', None),
         ('Propionyl-CoA','M3', 'Propionyl-CoA',     'M+3',                  'ACAT1'),
         ('Succinyl-CoA', 'M3', 'Succinyl-CoA',      'M+3',                  'PCC · MMUT'),
         ('3HMG-CoA',     'M2', 'HMG-CoA cytosolic', 'M+2',                  None)]

recs = []
for met, iso, lab, sub, enz in NODES:
    s = C[C.met == met]
    x = s[s.cond == K][iso].astype(float)
    y = s[s.cond == O][iso].astype(float)
    assert len(x) == 5 and len(y) == 5, (met, len(x), len(y))
    ceil = NC['240911|' + met]
    recs.append(dict(
        met=met, iso=iso, label=lab, sub=sub, enz=enz,
        fracK=float(x.mean()), fracKsem=float(x.sem()), fracKpts=[float(v) for v in x],
        fracO=float(y.mean()), fracOsem=float(y.sem()), fracOpts=[float(v) for v in y],
        p=float(stats.ttest_ind(x, y, equal_var=False).pvalue),
        ceiling=float(ceil),
        # "at the floor" uses the same 1.5x rule as the Fig S6 generator
        floorK=bool(x.mean() <= 1.5 * ceil), floorO=bool(y.mean() <= 1.5 * ceil)))

meta = dict(nK=5, nO=5, batch='240911', line='DIPGXIII', tracer='[U-13C6]isoleucine',
            medium='HPLM', test="Welch's two-tailed t-test")
json.dump(dict(nodes=recs, meta=meta), open('figS16_nodes.json', 'w'), indent=1)

# Cross-check against the published Fig S6 values, which were computed by a different route.
ref = {r['met'] + r['iso']: r for r in json.load(open('figS6_nodes.json'))['ten']}
print('%-20s %-5s %8s %8s %12s %9s  %s' % ('node','iso','K27M','KO','p','ceiling','check'))
for r in recs:
    q = ref[r['met'] + r['iso']]
    ok = (abs(r['fracK']-q['fracK']) < 1e-9 and abs(r['fracO']-q['fracO']) < 1e-9
          and abs(r['p']-q['p_frac']) < 1e-9)
    flag = ''.join([' K@floor' if r['floorK'] else '', ' KO@floor' if r['floorO'] else ''])
    print('%-20s %-5s %7.3f%% %7.3f%% %12.4g %9.3f  %s%s'
          % (r['label'], r['iso'], r['fracK'], r['fracO'], r['p'], r['ceiling'],
             'matches Fig S6' if ok else 'MISMATCH', flag))
