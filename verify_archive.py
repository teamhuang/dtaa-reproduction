"""Reconcile archived counts, without claiming raw-signal or model reproduction."""
import argparse,csv,json
from pathlib import Path
from collections import Counter

def read_csv(path):
    with path.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))

def verify(root):
    registry=read_csv(root/'archive/variable_registry.csv')
    layers={}
    for ds in sorted({r['dataset'] for r in registry}):
        rows=[r for r in registry if r['dataset']==ds]
        layers[ds]={'n':len(rows)}
        for key in ('T_t0','R_shared','C_clinical'):
            counts=Counter(r[key] for r in rows)
            if sum(counts.values())!=len(rows):raise ValueError('Registry count failure')
            layers[ds][key]=dict(counts)
    rec=read_csv(root/'ctu_audit/recording_level_availability.csv')
    if len({r['record'] for r in rec})!=len(rec):raise ValueError('Duplicate recording IDs')
    dictionary={('A1','W1'):True,('A1','W2'):False,('A1','W3'):False,
                ('A2','W1'):True,('A2','W2'):True,('A2','W3'):False,
                ('A3','W1'):True,('A3','W2'):True,('A3','W3'):True}
    cells=[]
    for (anchor,window),available in dictionary.items():
        key=f'struct_ok_{window}_{anchor}'
        valid=[r for r in rec if r[key] in ('True','False')]
        if any(r[key] not in ('True','False','') for r in rec):raise ValueError('Invalid structural state')
        agree=sum((r[key]=='True')==available for r in valid)
        computable=sum(r[f'feature_ok_{window}_{anchor}']=='True' for r in valid)
        cells.append(dict(anchor=anchor,window=window,n=len(valid),agree=agree,
                          computable=computable,agreement=agree/len(valid),computability=computable/len(valid)))
    n=sum(c['n'] for c in cells); a=sum(c['agree'] for c in cells)
    return {'scope':'Recomputed from supplied classifications and recording-level audit outputs; raw waveform extraction not rerun',
            'registry_counts_including_NA':layers,'ctu_cells':cells,
            'ctu_pooled':{'agree':a,'n':n,'rate':a/n},
            'ctu_unweighted_cell_mean':sum(c['agreement'] for c in cells)/len(cells)}

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--data',type=Path,default=Path(__file__).parent/'data')
    args=ap.parse_args()
    print(json.dumps(verify(args.data),indent=2,ensure_ascii=False,allow_nan=False))
