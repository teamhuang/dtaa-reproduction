"""DTAA multi-rater agreement (v11): Fleiss kappa + Krippendorff alpha + per-rater Cohen kappa vs key.

Experiment A analysis script. Organiser only -- raters must never see the answer key.

Usage:
    python fleiss_kappa_v11.py --forms "form_rater*.csv" \
        --key answer_key_withheld_full_v11.csv \
        [--n-boot 5000] [--seed 42] \
        [--out agreement_results_full_v11.csv] [--report agreement_report_full_v11.md]

Inputs:
    --forms  glob pattern (quoted) matching >=2 completed rating forms. Each form is a copy of
             blinded_review_form_template_v11.csv with columns variable_id, D1_timing_class,
             D3_causal_role, D4_reproducibility, confidence, rater_background, reviewer_id.
    --key    answer_key_withheld_full_v11.csv (reference columns D1_timing_class_reference,
             D3_causal_role_reference, D4_reproducibility_reference).

Outputs:
    --out    results table (per dimension x analysis: Fleiss kappa, Krippendorff alpha,
             per-rater Cohen kappa vs key with raw agreement and item-level bootstrap 95% CI,
             plus rater_background-stratified Fleiss kappa).
    --report human-readable markdown report with a disputed-item adjudication list.

Rules: dimensions are never pooled; no weighted kappa; "timing_unclear" counts as a nominal
category (a legitimate answer), the CLI requires complete ratings and identical item sets. Krippendorff alpha
uses only pairable units. These statistics do not verify independence or blinding.
"""
import argparse
import glob as globmod
import numpy as np
import pandas as pd

DIMS = ['D1_timing_class', 'D3_causal_role', 'D4_reproducibility']
KEYCOLS = {'D1_timing_class': 'D1_timing_class_reference',
           'D3_causal_role': 'D3_causal_role_reference',
           'D4_reproducibility': 'D4_reproducibility_reference'}
DIM_LABELS = {'D1_timing_class': 'D1 temporal availability',
              'D3_causal_role': 'D3 causal role',
              'D4_reproducibility': 'D4 reproducibility'}


def fleiss_kappa(mat: np.ndarray) -> float:
    """mat: n_items x n_categories counts. Standard Fleiss (1971)."""
    n, k = mat.shape
    n_raters = mat.sum(axis=1)
    assert (n_raters == n_raters[0]).all(), 'ragged rater counts'
    N = n_raters[0]
    if N < 2 or n == 0:
        return float('nan')
    p_j = mat.sum(axis=0) / (n * N)
    P_i = (np.square(mat).sum(axis=1) - N) / (N * (N - 1))
    P_bar = P_i.mean()
    P_e = np.square(p_j).sum()
    if P_e >= 1:
        return float('nan')
    return float((P_bar - P_e) / (1 - P_e))


def krippendorff_alpha(ratings: pd.DataFrame) -> float:
    """Nominal alpha; only units with at least two ratings are pairable."""
    vals=ratings.to_numpy()
    vals=vals[pd.notna(vals).sum(axis=1)>=2]
    if not len(vals): return float('nan')
    codes,cats=pd.factorize(vals.ravel())
    counts=np.zeros((len(vals),len(cats)),dtype=float)
    valid=codes>=0
    row=np.repeat(np.arange(len(vals)),vals.shape[1])
    np.add.at(counts,(row[valid],codes[valid]),1)
    m=counts.sum(axis=1); total=m.sum()
    observed=((m*m-(counts*counts).sum(axis=1))/(m-1)).sum()
    pool=counts.sum(axis=0)
    expected=(total*total-(pool*pool).sum())/(total-1)
    return float(1-observed/expected) if expected else float('nan')


def cohen_kappa(a: pd.Series, b: pd.Series) -> tuple[float, float]:
    ok=a.notna().to_numpy() & b.notna().to_numpy()
    x,y=a.to_numpy()[ok],b.to_numpy()[ok]
    if not len(x):return float('nan'),float('nan')
    codes,cats=pd.factorize(np.concatenate([x,y]))
    n=len(x)
    pe=float(np.dot(np.bincount(codes[:n],minlength=len(cats)),
                    np.bincount(codes[n:],minlength=len(cats))))/(n*n)
    po=float((x==y).mean())
    return ((po-pe)/(1-pe) if pe<1 else float('nan')),po


def boot_ci(fn, ratings_df, rng, n_boot):
    idx = np.arange(len(ratings_df))
    stats = []
    for _ in range(n_boot):
        take = rng.choice(idx, size=len(idx), replace=True)
        s = ratings_df.iloc[take]
        try:
            v = fn(s)
        except (ZeroDivisionError, AssertionError):
            continue
        if np.isfinite(v):
            stats.append(v)
    if not stats:
        return float('nan'), float('nan')
    return tuple(np.quantile(stats, [0.025, 0.975]))


def fleiss_from_df(df: pd.DataFrame) -> float:
    values=df.to_numpy()
    if not len(values) or values.shape[1]<2:return float('nan')
    if pd.isna(values).any():raise ValueError('Complete rating matrix required for Fleiss kappa')
    codes,cats=pd.factorize(values.ravel())
    counts=np.zeros((len(values),len(cats)),dtype=float)
    np.add.at(counts,(np.repeat(np.arange(len(values)),values.shape[1]),codes),1)
    return fleiss_kappa(counts)


def alpha_from_df(df: pd.DataFrame) -> float:
    return krippendorff_alpha(df)


def load_forms(pattern):
    paths = sorted(globmod.glob(pattern))
    assert len(paths) >= 2, f'need >=2 rater forms, found {len(paths)} for {pattern}'
    forms = {}
    for p in paths:
        f = pd.read_csv(p)
        if f.empty or f['variable_id'].isna().any() or f['variable_id'].astype(str).str.strip().eq('').any():
            raise ValueError('Missing item IDs or empty form')
        if f['reviewer_id'].dropna().nunique() > 1:
            raise ValueError('One reviewer ID is required per form')
        f['variable_id'] = f['variable_id'].astype(str)
        rid = str(f['reviewer_id'].dropna().iloc[0]) if f['reviewer_id'].notna().any() \
            else p.rsplit('.', 1)[0]
        if rid in forms or f['variable_id'].isna().any() or f['variable_id'].duplicated().any():
            raise ValueError('Duplicate rater or variable IDs')
        if f[DIMS].isna().any().any() or f[DIMS].astype(str).apply(lambda col: col.str.strip().eq('')).any().any():
            raise ValueError('This complete-case analysis requires every rating')
        forms[rid] = f.set_index('variable_id')
    return forms


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--forms', required=True)
    ap.add_argument('--key', default='answer_key_withheld_full_v11.csv')
    ap.add_argument('--n-boot', type=int, default=5000)
    ap.add_argument('--seed', type=int, default=42)
    ap.add_argument('--out', default='agreement_results_full_v11.csv')
    ap.add_argument('--report', default='agreement_report_full_v11.md')
    args = ap.parse_args()

    rng = np.random.default_rng(args.seed)
    forms = load_forms(args.forms)
    key = pd.read_csv(args.key)
    key['variable_id'] = key['variable_id'].astype(str)
    key = key.set_index('variable_id')

    rater_ids = list(forms)
    if key.index.duplicated().any() or key[list(KEYCOLS.values())].isna().any().any():
        raise ValueError('Reference IDs must be unique and classifications complete')
    if any(set(f.index) != set(key.index) for f in forms.values()):
        raise ValueError('All raters must cover exactly the reference item set')
    all_items = sorted(key.index)
    # ratings[i] = items x raters matrix per dimension
    ratings = {d: pd.DataFrame(index=all_items, columns=rater_ids, dtype=object) for d in DIMS}
    for rid, f in forms.items():
        for d in DIMS:
            ratings[d].loc[f.index, rid] = (f[d].astype(str).str.strip()
                                            .replace({'nan': np.nan, 'NaN': np.nan}))
    backgrounds = {rid: str(f['rater_background'].dropna().iloc[0]).strip()
                   if f['rater_background'].notna().any() else 'unspecified'
                   for rid, f in forms.items()}

    rows, report = [], []
    report += ['# DTAA multi-rater agreement report (v11 full set)', '',
               f'- raters: {len(rater_ids)} ({", ".join(rater_ids)}); backgrounds: '
               f'{", ".join(f"{r}={backgrounds[r]}" for r in rater_ids)}',
               f'- items rated: {len(all_items)} (key: {len(key)})',
               f'- bootstrap: {args.n_boot} item resamples, percentile 95% CI, seed {args.seed}',
               '- primary statistics: Fleiss kappa and Krippendorff alpha (nominal) per dimension; '
               'dimensions are never pooled; no weighted kappa.', '']

    for d in DIMS:
        lab = DIM_LABELS[d]
        R = ratings[d].dropna(how='all')
        fk = fleiss_from_df(R)
        ka = alpha_from_df(R)
        fk_lo, fk_hi = boot_ci(fleiss_from_df, R, rng, args.n_boot)
        ka_lo, ka_hi = boot_ci(alpha_from_df, R, rng, args.n_boot)
        rows += [
            {'analysis': 'inter-rater (all)', 'dimension': lab, 'statistic': 'Fleiss_kappa',
             'value': round(fk, 3), 'ci_low': round(fk_lo, 3), 'ci_high': round(fk_hi, 3),
             'n_items': R.notna().any(axis=1).sum(), 'n_raters': len(rater_ids)},
            {'analysis': 'inter-rater (all)', 'dimension': lab, 'statistic': 'Krippendorff_alpha',
             'value': round(ka, 3), 'ci_low': round(ka_lo, 3), 'ci_high': round(ka_hi, 3),
             'n_items': R.notna().any(axis=1).sum(), 'n_raters': len(rater_ids)}]
        report += [f'## {lab}', '',
                   f'| Statistic | Value | 95% CI | n items |',
                   f'| --- | --- | --- | --- |',
                   f'| Fleiss kappa | {fk:.3f} | [{fk_lo:.3f}, {fk_hi:.3f}] | {len(R)} |',
                   f'| Krippendorff alpha (nominal) | {ka:.3f} | [{ka_lo:.3f}, {ka_hi:.3f}] | {len(R)} |',
                   '']

        # per-rater Cohen kappa vs key
        keyref = key[KEYCOLS[d]].astype(str).str.strip()
        report += [f'| Rater | Cohen kappa vs key | Raw agreement | 95% CI | n |',
                   '| --- | --- | --- | --- | --- |']
        for rid in rater_ids:
            common = R.index.intersection(key.index)
            a = R.loc[common, rid].replace('nan', np.nan)
            b = keyref.reindex(common)
            k, po = cohen_kappa(a, b)
            pair = pd.DataFrame({'a': a, 'b': b}).dropna()
            lo, hi = boot_ci(lambda s: cohen_kappa(s['a'], s['b'])[0], pair, rng, args.n_boot)
            rows.append({'analysis': f'{rid} vs key', 'dimension': lab, 'statistic': 'Cohen_kappa',
                         'value': round(k, 3), 'ci_low': round(lo, 3), 'ci_high': round(hi, 3),
                         'n_items': len(pair), 'n_raters': 1})
            report.append(f'| {rid} ({backgrounds[rid]}) | {k:.3f} | {po:.3f} '
                          f'| [{lo:.3f}, {hi:.3f}] | {len(pair)} |')
        report.append('')

        # background-stratified Fleiss kappa (clinician vs non-clinician groups of raters)
        for bg in sorted(set(backgrounds.values())):
            grp = [r for r in rater_ids if backgrounds[r] == bg]
            if len(grp) >= 2:
                sub = R[grp].dropna(how='all')
                fk_bg = fleiss_from_df(sub)
                rows.append({'analysis': f'inter-rater within {bg}', 'dimension': lab,
                             'statistic': 'Fleiss_kappa', 'value': round(fk_bg, 3),
                             'ci_low': '', 'ci_high': '', 'n_items': len(sub),
                             'n_raters': len(grp)})

    # disputed items: any rater disagrees with key on D1
    report += ['## Disputed items (D1 vs key) - for adjudication only', '']
    keyref = key['D1_timing_class_reference'].astype(str).str.strip()
    any_disp = False
    for vid in sorted(ratings['D1_timing_class'].index.intersection(key.index)):
        rvals = {r: ratings['D1_timing_class'].loc[vid, r] for r in rater_ids
                 if pd.notna(ratings['D1_timing_class'].loc[vid, r])}
        dis = {r: v for r, v in rvals.items() if v != keyref.loc[vid]}
        if dis:
            any_disp = True
            agree = ', '.join(f'{r}={v}' for r, v in rvals.items() if v == keyref.loc[vid]) or 'none'
            report.append(f'- {vid}: key={keyref.loc[vid]}; '
                          f'disagreeing: ' + ', '.join(f'{r}={v}' for r, v in dis.items())
                          + f'; agreeing: {agree}')
    if not any_disp:
        report.append('- none.')

    pd.DataFrame(rows).to_csv(args.out, index=False)
    with open(args.report, 'w', encoding='utf-8') as fh:
        fh.write('\n'.join(report) + '\n')
    print(pd.DataFrame(rows).to_string(index=False))
    print('\nwritten:', args.out, args.report)


if __name__ == '__main__':
    main()
