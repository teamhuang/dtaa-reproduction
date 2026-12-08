"""Produce confusion matrices and disagreement records for the supplied panel."""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from multi_rater_agreement import load_forms,DIMS,KEYCOLS,cohen_kappa,fleiss_from_df,boot_ci

def analyse(forms_dir,output):
    forms=load_forms(str(forms_dir/'form_R*.csv'))
    key=pd.read_csv(forms_dir/'answer_key_withheld_full_v11.csv').set_index('variable_id')
    if any(set(f.index)!=set(key.index) for f in forms.values()):raise ValueError('Mismatched item sets')
    items=sorted(key.index); groups={'clinician':['R01','R02','R03'],'nonclinician':['R04','R05']}
    result={}; disagreements=[]; rng=np.random.default_rng(42)
    output.mkdir(parents=True,exist_ok=True)
    for dim in DIMS:
        R=pd.DataFrame({r:f.loc[items,dim] for r,f in forms.items()})
        ref=key.loc[items,KEYCOLS[dim]]
        plurality=[]; lexical=[]; nonmajority=[]; ties=[]
        for item,row in R.iterrows():
            counts=row.value_counts(); top=counts.iloc[0]
            winners=sorted(counts[counts==top].index)
            if len(winners)>1:ties.append(item)
            if top<=len(row)/2:nonmajority.append(item)
            plurality.append(winners[0] if len(winners)==1 else np.nan)
            lexical.append(winners[0])
            n=int(row.ne(ref.loc[item]).sum())
            if n:disagreements.append(dict(dimension=dim,variable_id=item,reference=ref.loc[item],**row.to_dict(),dissenting_raters=n))
        consensus=pd.Series(plurality,index=items)
        k,agreement=cohen_kappa(consensus,ref)
        pair=pd.DataFrame({'a':consensus,'b':ref}).dropna()
        ci=boot_ci(lambda s:cohen_kappa(s.a,s.b)[0],pair,rng,5000)
        raw=(R.to_numpy()[:,:,None]==R.to_numpy()[:,None,:]).sum(axis=(1,2))
        raw_pair=float(((raw-R.shape[1])/(R.shape[1]*(R.shape[1]-1))).mean())
        lex_k,lex_a=cohen_kappa(pd.Series(lexical,index=items),ref)
        result[dim]={'rule':'Unique plurality; ties excluded, not adjudicated; sensitivity only',
                     'n_included':len(pair),'n_reference':len(key),
                     'plurality_kappa':k,'plurality_agreement':agreement,'plurality_bootstrap95':list(ci),
                     'lexicographic_tiebreak_sensitivity':{'n':len(key),'kappa':lex_k,'agreement':lex_a},
                     'n_ties':len(ties),'ties':ties,'n_without_absolute_majority':len(nonmajority),
                     'without_absolute_majority':nonmajority,'pairwise_agreement':raw_pair,
                     'group_Fleiss':{g:fleiss_from_df(R[ids]) for g,ids in groups.items()}}
        repeated=np.repeat(ref.to_numpy(),len(forms))
        matrix=pd.crosstab(pd.Series(repeated,name='reference'),pd.Series(R.to_numpy().ravel(),name='rating'))
        matrix.to_csv(output/f'confusion_{dim}.csv')
    pd.DataFrame(disagreements).to_csv(output/'disagreements_all_dimensions.csv',index=False)
    (output/'rater_details.json').write_text(json.dumps(result,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
    print(json.dumps(result,indent=2,ensure_ascii=False))

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--forms-dir',type=Path,default=Path('data/rater_study'))
    ap.add_argument('--out',type=Path,default=Path('verification'))
    args=ap.parse_args();analyse(args.forms_dir,args.out)
