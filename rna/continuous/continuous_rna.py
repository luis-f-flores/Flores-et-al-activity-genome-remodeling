"""Continuous RNA endpoints from complete counts and fixed published cohorts."""
from pathlib import Path
import argparse,json
import numpy as np
import pandas as pd
from scipy import stats
ap=argparse.ArgumentParser(description=__doc__)
ap.add_argument('--inputs',type=Path,default=Path(__import__('os').environ.get('GB_DATA_ROOT', '../inputs'))/'continuous_rna')
ap.add_argument('--output',type=Path,default=Path(__file__).resolve().parent/'output')
args=ap.parse_args();I=args.inputs;O=args.output;O.mkdir(parents=True,exist_ok=True)
def read(name):return pd.read_csv(I/name,sep='\t',float_precision='round_trip')
def tpm(file,groups):
    d=read(file).set_index('gene_id');samples=sum(groups.values(),[])
    assert d.index.is_unique and len(d)==54532 and (d.gene_length>0).all()
    assert np.isfinite(d[samples]).all().all() and (d[samples]>=0).all().all()
    rpk=d[samples].divide(d.gene_length/1000,axis=0)
    v=rpk.divide(rpk.sum(axis=0),axis=1)*1e6
    assert np.allclose(v.sum(),1e6,rtol=0,atol=1e-7)
    return pd.DataFrame({k:v[s].mean(axis=1) for k,s in groups.items()})
groups={f'{t}{c}':[f'{r}{t}{c}' for r in 'ABC'] for t in [1,6,24] for c in ['K','M']}
km=tpm('counts_KCl.tsv',groups)
ke=pd.DataFrame({t:np.log2((km[f'{t}K']+1)/(km[f'{t}M']+1)) for t in [1,6,24]})
bg={'TTX':['Basal_A','Basal_B','Basal_C'],'Bic':['Bic_A','Bic_B','Bic_C'],'Bic_Nimo':['Bic_nimo_A','Bic_nimo_B','Bic_nimo_C']}
bm=tpm('counts_Bic.tsv',bg)
results=[]
def correlation(panel,comparison,x,y,cohort='all'):
    x=np.asarray(x);y=np.asarray(y);assert np.isfinite(x).all() and np.isfinite(y).all()
    p=stats.pearsonr(x,y);s=stats.spearmanr(x,y);z=(x-min(x))/(max(x)-min(x))-.5;fit=stats.linregress(z,y)
    row=dict(panel=panel,comparison=str(comparison),cohort=cohort,n=len(x),pearson_r=p[0],pearson_P=p[1],R2=p[0]**2,spearman_rho=s[0],scaled_OLS_slope=fit.slope,scaled_OLS_SE=fit.stderr)
    results.append(row);return row
prom=read('promoter_cohort.tsv');body=read('body_cohorts.tsv')
for t in [1,6,24]:
    q=prom[prom.timepoint==t];correlation('Fig_6',t,q.delta_mCG_percent,ke.loc[q.gene_id,t])
    for g in ['differentially_methylated','DEG_subset']:
        q=body[(body.timepoint==t)&(body.cohort==g)];correlation('Fig_S11',t,q.delta_mCG_percent,ke.loc[q.gene_id,t],g)
pd.DataFrame(results).to_csv(O/'correlations.tsv',sep='\t',index=False)
prom['RNA_change']=[ke.loc[r.gene_id,r.timepoint] for r in prom.itertuples()]
body['RNA_change']=[ke.loc[r.gene_id,r.timepoint] for r in body.itertuples()]
prom.to_csv(O/'promoter_points.tsv',sep='\t',index=False)
body.to_csv(O/'gene_body_points.tsv',sep='\t',index=False)
bm.to_csv(O/'Bic_mean_TPM.tsv',sep='\t')
base=read('baseline_genes_states.tsv');base['mean_TTX_TPM']=bm.loc[base.gene_id,'TTX'].to_numpy();base['log2_TTX_TPM_plus1']=np.log2(base.mean_TTX_TPM+1)
base.to_csv(O/'baseline_TPM.tsv',sep='\t',index=False)
base.groupby('state').agg(n=('gene_id','size'),median_TPM=('mean_TTX_TPM','median'),median_log2_TPM_plus1=('log2_TTX_TPM_plus1','median')).to_csv(O/'baseline_summary.tsv',sep='\t')
print('Computed TPM correlations and regressions.')
