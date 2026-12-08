"""Leaky-replica extension for the retracted sepsis model (Case 5 correction, v10_8).

Training stage is identical to make_sepsis_audit.py (GSE13904 day-1; DEGs selected on the
full merged training matrix). New external evaluations, without refitting the training
stage, on:
  - GSE57065 primary: 28 day-0 septic-shock samples vs 25 healthy volunteers
  - GSE57065 sensitivity: all 82 septic samples vs 25 HV (patient-level bootstrap CI)
  - GSE26440: 98 septic-shock samples vs 32 normal controls (sample-level bootstrap CI)
Determinism check: GSE9960 AUCs must reproduce 0.738 / 0.641.
"""
import gzip
import json
import numpy as np
import pandas as pd
from sklearn.preprocessing import StandardScaler
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import SGDClassifier
from sklearn.metrics import roc_auc_score
from scipy import stats
from statsmodels.stats.multitest import multipletests

BASE = '/workspace/aneurysm_review/sepsis'
KEY4 = ['CD177', 'GNLY', 'ANKRD22', 'IFIT1']
RNG = np.random.default_rng(42)

def read_series(gse):
    path = f'{BASE}/{gse}_series_matrix.txt.gz'
    meta, hdr, rows = {}, None, []
    with gzip.open(path, 'rt', errors='ignore') as f:
        in_data = False
        for line in f:
            line = line.rstrip('\n')
            if line.startswith('!Sample_title'):
                meta['sample_title'] = [s.strip('"') for s in line.split('\t')[1:]]
            elif line.startswith('!Sample_geo_accession'):
                meta['gsm'] = [s.strip('"') for s in line.split('\t')[1:]]
            elif line.startswith('!Sample_characteristics_ch1'):
                meta.setdefault('chars', []).append(
                    [s.strip('"') for s in line.split('\t')[1:]])
            elif line.startswith('!series_matrix_table_begin'):
                in_data = True
            elif line.startswith('!series_matrix_table_end'):
                in_data = False
            elif in_data:
                if hdr is None:
                    hdr = [h.strip('"') for h in line.split('\t')]
                else:
                    rows.append([h.strip('"') for h in line.split('\t')])
    return meta, hdr, rows

def expr_matrix(gse):
    meta, hdr, rows = read_series(gse)
    df = pd.DataFrame(rows, columns=hdr).set_index('ID_REF').apply(
        pd.to_numeric, errors='coerce')
    p2s = json.load(open(f'{BASE}/probe2sym.json'))
    symseries = pd.Series([p2s.get(i) for i in df.index], index=df.index)
    return df, symseries, meta

def collapse(df, syms):
    sym = syms.str.replace(r';.*$', '', regex=True).str.strip()
    sym = sym.replace('', np.nan).replace('--Control', np.nan)
    m = pd.concat([df, sym.rename('sym')], axis=1).dropna(subset=['sym'])
    return m.groupby('sym').mean(numeric_only=True)

def lognorm(g):
    v = g.values.astype(float)
    v = np.log2(np.clip(v, 1e-8, None)) if np.nanmedian(v) > 100 else v
    return pd.DataFrame(v, index=g.index, columns=g.columns)

def zsc(X):
    return (X - X.mean()) / X.std().replace(0, 1)

def make_model(kind):
    if kind == 'RF':
        return RandomForestClassifier(n_estimators=500, random_state=0)
    return SGDClassifier(loss='log_loss', penalty='elasticnet', alpha=0.01,
                         l1_ratio=0.9, max_iter=5000, random_state=0)

def fit_auc(Xtr, ytr, Xte, yte, kind):
    sc = StandardScaler().fit(Xtr)
    m = make_model(kind).fit(sc.transform(Xtr), ytr)
    return roc_auc_score(yte, m.predict_proba(sc.transform(Xte))[:, 1])

def evaluate(E, gsm, y_all, include, tag):
    """y_all: 0 control / 1 sepsis per sample (np.nan to exclude).
    include: bool per sample; z-scoring uses the FULL series, then subsetting."""
    X = E.loc[genes].T
    yv = pd.Series(np.asarray(y_all, dtype=float), index=gsm).reindex(X.index)
    Xz = zsc(X)
    keep = (np.asarray(include)) & yv.notna().values
    Xk, yk = Xz[keep], yv[keep].values.astype(int)
    out = {'n_control': int((yk == 0).sum()), 'n_sepsis': int((yk == 1).sum())}
    for kind in ('RF', 'ENet'):
        out[f'auc_{kind}'] = round(float(fit_auc(X1z[sel_genes], y1,
                                                 Xk[sel_genes], yk, kind)), 3)
    out['auc_hub4_ENet'] = round(float(fit_auc(X1z[KEY4], y1, Xk[KEY4], yk, 'ENet')), 3)
    print(tag, out)
    return out, Xk, yk

print('loading...')
g1, s1, m1 = expr_matrix('GSE13904')
g9, s9, m9 = expr_matrix('GSE9960')
g2, s2, m2 = expr_matrix('GSE26440')
g5, s5, m5 = expr_matrix('GSE57065')
E1, E9 = lognorm(collapse(g1, s1)), lognorm(collapse(g9, s9))
E2, E5 = lognorm(collapse(g2, s2)), lognorm(collapse(g5, s5))

# ---- training stage (identical to original replica) ----
def label_gse13904(titles):
    lab = []
    for t in titles:
        if 'Control' in t:
            lab.append(0)
        elif 'Sepsis' in t or 'Septic Shock' in t:
            lab.append(1)
        else:
            lab.append(np.nan)
    return np.array(lab, dtype=float)

g1y = label_gse13904(m1['sample_title'])
day1 = np.array(['day3' not in t for t in m1['sample_title']])
g1y = np.where(day1, g1y, np.nan)
genes = E1.index.intersection(E9.index).intersection(E2.index).intersection(E5.index)
X1 = E1.loc[genes].T
y1 = pd.Series(g1y, index=m1['gsm']).reindex(X1.index).values
ok1 = ~np.isnan(y1)
X1, y1 = X1[ok1], y1[ok1].astype(int)
X1z = zsc(X1)
grp0, grp1 = X1z.values[y1 == 0], X1z.values[y1 == 1]
t, p = stats.ttest_ind(grp1, grp0, axis=0)
lfc = grp1.mean(0) - grp0.mean(0)
fdr = multipletests(p, method='fdr_bh')[1]
sel_genes = list(X1z.columns[(np.abs(lfc) > 0.585) & (fdr < 0.05)])
print(f'train {X1z.shape}, leaky DEGs {len(sel_genes)} (expect 6006)')

# ---- determinism check on GSE9960 ----
c9 = [c.split(': ')[-1] for c in m9['chars'][0]]
y9_all = np.array([0.0 if c == 'Control' else 1.0 for c in c9])
res9, X9k, y9k = evaluate(E9, m9['gsm'], y9_all, np.ones(len(y9_all), bool),
                          'GSE9960 (check)')
assert res9['auc_RF'] == 0.738 and res9['auc_ENet'] == 0.641, 'determinism check failed'
print('determinism check OK (0.738 / 0.641)')

# ---- GSE57065: collection-time characteristics line ('' = healthy volunteer) ----
def char_line(chars, key):
    for row in chars:
        if key in row[0]:
            return [c.split(': ', 1)[-1] if ': ' in c else c for c in row]
    raise KeyError(key)

ct5 = char_line(m5['chars'], 'collection time')
y5_all = np.array([np.nan if c == '' else 1.0 for c in ct5])
y5_all = np.where([c == '' for c in ct5], 0.0, y5_all)  # HV = 0
is_d0 = np.array([c == '0 hr' for c in ct5])
is_sep = np.array([c != '' for c in ct5])
is_hv = np.array([c == '' for c in ct5])
res5_d0, X5k, y5k = evaluate(E5, m5['gsm'], y5_all, is_d0 | is_hv,
                             'GSE57065 day-0 vs HV')
res5_all, X5ka, y5ka = evaluate(E5, m5['gsm'], y5_all, is_sep | is_hv,
                                'GSE57065 all septic vs HV')

# ---- GSE26440: 'disease state' characteristics line ----
ds2 = char_line(m2['chars'], 'disease state')
y2_all = np.array([0.0 if 'normal control' in c else 1.0 for c in ds2])
res2, X2k, y2k = evaluate(E2, m2['gsm'], y2_all, np.ones(len(y2_all), bool),
                          'GSE26440 all')

# ---- bootstrap CIs (2000 resamples; patient-level where repeats exist) ----
# The trained model is FIXED; uncertainty is over evaluation samples only.
def boot_ci(model_scores, yk, groups, n=2000):
    uniq = np.unique(groups)
    aucs = []
    for _ in range(n):
        pick = np.concatenate([np.where(groups == g)[0]
                               for g in RNG.choice(uniq, len(uniq), replace=True)])
        if len(np.unique(yk[pick])) < 2:
            continue
        aucs.append(roc_auc_score(yk[pick], model_scores[pick]))
    return [round(float(np.quantile(aucs, .025)), 3),
            round(float(np.quantile(aucs, .975)), 3)]

def fixed_scores(Xk, yk, kind):
    sc = StandardScaler().fit(X1z[sel_genes])
    m = make_model(kind).fit(sc.transform(X1z[sel_genes]), y1)
    return m.predict_proba(sc.transform(Xk[sel_genes]))[:, 1]

# patient ids: GSE57065 titles Blood_P001_H00 / Blood_HV01
pat5 = np.array([t.split('_')[1] for t in m5['sample_title']])
def align_groups(Xk, gsm):
    tmap = dict(zip(m5['gsm'], pat5))
    return np.array([tmap[g] for g in Xk.index])
cis = {}
g5d0 = align_groups(X5k, m5['gsm'])
g5a = align_groups(X5ka, m5['gsm'])
g2i = np.array([f'S{i}' for i in range(len(y2k))])
for kind in ('RF', 'ENet'):
    cis[f'gse57065_d0_{kind}'] = boot_ci(fixed_scores(X5k, y5k, kind), y5k, g5d0)
    cis[f'gse57065_all_{kind}'] = boot_ci(fixed_scores(X5ka, y5ka, kind), y5ka, g5a)
    cis[f'gse26440_{kind}'] = boot_ci(fixed_scores(X2k, y2k, kind), y2k, g2i)

out = {
    'gse57065_day0': res5_d0, 'gse57065_all': res5_all, 'gse26440': res2,
    'bootstrap_ci': cis,
    'gse57065_composition': {'septic_d0': int(is_d0.sum()),
                             'septic_total': int(is_sep.sum()),
                             'healthy_volunteers': int(is_hv.sum())},
    'gse26440_composition': {'septic': int(sum('normal control' not in c for c in ds2)),
                             'normal_control': int(sum('normal control' in c for c in ds2))},
    'n_degs_leaky': len(sel_genes),
    'determinism_check': {'GSE9960_RF': res9['auc_RF'], 'GSE9960_ENet': res9['auc_ENet'],
                          'GSE9960_hub4_ENet': res9['auc_hub4_ENet']},
}
json.dump(out, open(f'{BASE}/sepsis_extension_results.json', 'w'), indent=1)
print(json.dumps(out, indent=1))
