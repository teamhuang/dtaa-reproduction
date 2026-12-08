"""Sepsis retracted-model (Zhang et al., BMC Infect Dis 2025, retracted 2026) DTAA audit.

Approximate reproduction + leakage quantification. GPL570 series matrices only.
"""
import gzip
import json
import re
import numpy as np
import pandas as pd
from sklearn.model_selection import StratifiedKFold
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import SGDClassifier
from sklearn.metrics import roc_auc_score

BASE = '/workspace/aneurysm_review/sepsis'
OUT = '/mnt/results'
rng = np.random.default_rng(42)
KEY4 = ['CD177', 'GNLY', 'ANKRD22', 'IFIT1']

def read_series(gse):
    path = f'{BASE}/{gse}_series_matrix.txt.gz'
    meta, hdr, rows = {}, None, []
    with gzip.open(path, 'rt', errors='ignore') as f:
        in_data = False
        for line in f:
            line = line.rstrip('\n')
            if line.startswith('!Series_title'):
                meta['title'] = line.split('\t', 1)[1].strip('"')
            elif line.startswith('!Sample_title'):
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

def label_gse13904(titles):
    lab = []
    for t in titles:
        if 'Control' in t:
            lab.append(0)
        elif 'Sepsis' in t or 'Septic Shock' in t:
            lab.append(1)
        else:
            lab.append(np.nan)  # SIRS / resolved excluded
    return np.array(lab, dtype=float)

def label_gse9960(chars):
    # first characteristics line: "Sepsis"/"Control"
    return np.array([0 if c == 'Control' else 1 for c in chars[0]], dtype=float)

def collapse(df, syms):
    sym = syms.str.replace(r';.*$', '', regex=True).str.strip()
    sym = sym.replace('', np.nan).replace('--Control', np.nan)
    m = pd.concat([df, sym.rename('sym')], axis=1)
    m = m.dropna(subset=['sym'])
    g = m.groupby('sym').mean(numeric_only=True)
    return g

def lognorm(g):
    v = g.values.astype(float)
    v = np.log2(np.clip(v, 1e-8, None)) if np.nanmedian(v) > 100 else v
    return pd.DataFrame(v, index=g.index, columns=g.columns)

print('loading series matrices...')
g1, s1, m1 = expr_matrix('GSE13904')
g9, s9, m9 = expr_matrix('GSE9960')
g2, s2, m2 = expr_matrix('GSE26440')
g5, s5, m5 = expr_matrix('GSE57065')
print({k: v.shape for k, v in [('GSE13904', g1), ('GSE9960', g9), ('GSE26440', g2), ('GSE57065', g5)]})

# label constructibility check
g1y = label_gse13904(m1['sample_title'])
lab1 = {'n_control': int((g1y == 0).sum()), 'n_sepsis': int((g1y == 1).sum()),
        'n_excluded': int(np.isnan(g1y).sum())}
# keep day-1 only: titles contain 'day3' for follow-ups; drop them from both arms
day1 = np.array(['day3' not in t for t in m1['sample_title']])
g1y = np.where(day1, g1y, np.nan)
lab1['n_control_day1'] = int((g1y == 0).sum())
lab1['n_sepsis_day1'] = int((g1y == 1).sum())
# group counts in the other series
def group_counts(chars):
    best = {}
    for row in chars:
        vals = [c.split(': ')[-1] for c in row]
        if len(set(vals)) <= 8:  # categorical-looking
            best = vals
    return pd.Series(best).value_counts().to_dict()
g2_groups = group_counts(m2['chars'])
g5_groups = group_counts(m5['chars'])
lab9 = label_gse9960(m9['chars'])
print('GSE13904 labels:', lab1)
print('GSE26440 char groups:', g2_groups)
print('GSE57065 char groups:', g5_groups)
print('GSE9960 labels:', {'control': int((lab9 == 0).sum()), 'sepsis': int((lab9 == 1).sum())})

E1 = collapse(g1, s1)
E9 = collapse(g9, s9)
E2 = collapse(g2, s2)
E5 = collapse(g5, s5)
E1, E9 = lognorm(E1), lognorm(E9)
genes = E1.index.intersection(E9.index)
X1 = E1.loc[genes].T
X9 = E9.loc[genes].T
y1 = pd.Series(g1y, index=m1['gsm']).reindex(X1.index).values
y9 = pd.Series(lab9, index=m9['gsm']).reindex(X9.index).values
ok1 = ~np.isnan(y1)
X1, y1 = X1[ok1], y1[ok1].astype(int)
X9, y9 = X9[~np.isnan(y9)], y9[~np.isnan(y9)].astype(int)
print('train:', X1.shape, 'external:', X9.shape)

# z-score per gene WITHIN each dataset (transparent batch harmonisation)
def zsc(X):
    return (X - X.mean()) / X.std().replace(0, 1)
X1z, X9z = zsc(X1), zsc(X9)

# ---- leaky pipeline replica: DEGs on full training data, then RF/Enet ----
from scipy import stats
def degs(X, y):
    grp0, grp1 = X.values[y == 0], X.values[y == 1]
    t, p = stats.ttest_ind(grp1, grp0, axis=0)
    lfc = grp1.mean(0) - grp0.mean(0)
    from statsmodels.stats.multitest import multipletests
    fdr = multipletests(p, method='fdr_bh')[1]
    sel = (np.abs(lfc) > 0.585) & (fdr < 0.05)
    return X.columns[sel], lfc, fdr, sel

def fit_auc(Xtr, ytr, Xte, yte, kind):
    sc = StandardScaler().fit(Xtr)
    a, b = sc.transform(Xtr), sc.transform(Xte)
    if kind == 'RF':
        m = RandomForestClassifier(n_estimators=500, random_state=0).fit(a, ytr)
    else:  # Enet alpha=0.9 approximated by elastic-net logistic regression
        m = SGDClassifier(loss='log_loss', penalty='elasticnet', alpha=0.01,
                          l1_ratio=0.9, max_iter=5000, random_state=0).fit(a, ytr)
    return roc_auc_score(yte, m.predict_proba(b)[:, 1])

sel_genes, lfc, fdr, mask = degs(X1z, y1)
sel_genes = list(sel_genes)
print(f'DEGs (full training matrix, leaky): {len(sel_genes)}')
auc_leaky_rf = fit_auc(X1z[sel_genes], y1, X9z[sel_genes], y9, 'RF')
auc_leaky_enet = fit_auc(X1z[sel_genes], y1, X9z[sel_genes], y9, 'ENet')
print(f'leaky external AUC: RF {auc_leaky_rf:.3f}  Enet {auc_leaky_enet:.3f}')

# hub-gene model (paper's 4 key genes)
auc_4g_rf = fit_auc(X1z[KEY4], y1, X9z[KEY4], y9, 'RF')
auc_4g_enet = fit_auc(X1z[KEY4], y1, X9z[KEY4], y9, 'ENet')
print(f'4-gene external AUC: RF {auc_4g_rf:.3f}  Enet {auc_4g_enet:.3f}')

# ---- decision-honest nested CV within training ----
def nested_auc(X, y, kind, n_rep=5):
    aucs = []
    for rep in range(n_rep):
        skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=rep)
        for tr, te in skf.split(X, y):
            sel, *_ = degs(X.iloc[tr], y[tr])
            if len(sel) < 2:
                continue
            aucs.append(fit_auc(X.iloc[tr][sel], y[tr], X.iloc[te][sel], y[te], kind))
    return aucs

auc_nested_rf = nested_auc(X1z, y1, 'RF')
auc_nested_enet = nested_auc(X1z, y1, 'ENet')
res_nested = {
    'RF': {'median': float(np.median(auc_nested_rf)),
           'ci': [float(np.quantile(auc_nested_rf, .025)),
                  float(np.quantile(auc_nested_rf, .975))]},
    'ENet': {'median': float(np.median(auc_nested_enet)),
             'ci': [float(np.quantile(auc_nested_enet, .025)),
                    float(np.quantile(auc_nested_enet, .975))]},
}
print('nested-CV honest AUC:', res_nested)

# ---- selection-optimism demo: spread of 6 combos ----
combos = {}
for sel_name, sel in [('DEG_all', sel_genes), ('hub4', KEY4)]:
    for kind in ['RF', 'ENet']:
        combos[f'{sel_name}+{kind}'] = round(fit_auc(X1z[sel], y1, X9z[sel], y9, kind), 3)
print('combo spread:', combos)

res = {
    'label_constructibility': {
        'GSE13904': lab1,
        'GSE26440': {'groups': g2_groups, 'has_control_arm': 'Control' not in str(g2_groups),
                     'paper_claim': 'both sepsis patients and healthy controls'},
        'GSE57065': {'groups': g5_groups, 'has_control_arm': 'Control' not in str(g5_groups),
                     'paper_claim': 'both sepsis patients and healthy controls'},
        'GSE9960': {'control': int((lab9 == 0).sum()), 'sepsis': int((lab9 == 1).sum())},
    },
    'train_shape': list(X1z.shape), 'external_shape': list(X9z.shape),
    'n_degs_leaky': len(sel_genes),
    'external_auc_leaky': {'RF': round(auc_leaky_rf, 3), 'ENet': round(auc_leaky_enet, 3)},
    'external_auc_hub4': {'RF': round(auc_4g_rf, 3), 'ENet': round(auc_4g_enet, 3)},
    'nested_cv_auc': res_nested,
    'combo_spread': combos,
    'hub4_genes': KEY4,
}
json.dump(res, open(f'{BASE}/sepsis_results.json', 'w'), indent=1)
json.dump(res, open(f'{OUT}/sepsis_audit_results.json', 'w'), indent=1)
# copy of the DEG list for the supplementary
pd.Series(sel_genes).to_csv(f'{BASE}/deg_leaky_list.csv', index=False, header=['gene'])
print('sepsis_results.json written')
