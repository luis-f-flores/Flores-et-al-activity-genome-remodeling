"""Summarize term consistency across balanced library-pair selections."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd

def genes(x):return set() if pd.isna(x) or x=='' else set(str(x).split(';'))

def main():
 parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--input',type=Path,required=True);args=parser.parse_args()
 root=args.input
 def wt(n,d):pd.DataFrame(d).to_csv(root/n,sep='\t',index=False,float_format='%.17g')
 d=pd.read_csv(root/'tables/GO_all_terms.tsv',sep='\t',float_precision='round_trip',low_memory=False)
 for col in ['balanced','passes_original_cutoffs','retained_after_simplify']:
  d[col]=d[col].astype(str).str.lower().eq('true')
 rows=[]
 for (con,direction,ont,gid),z in d.groupby(['contrast','direction','ontology','ID'],sort=False):
  alt=z[z.balanced];cur=z[~z.balanced].iloc[0];n=len(alt);k=int(alt.passes_original_cutoffs.sum())
  assert n==(9 if con=='Bic_Nimo_vs_Bic' else 3)
  hitsets=[genes(x) for x in alt.hit_gene_ids]
  rows.append(dict(contrast=con,direction=direction,ontology=ont,ID=gid,Description=z.Description.iloc[0],selections=n,significant_selections=k,
   consistency='all' if k==n else 'some' if k else 'current_only' if cur.passes_original_cutoffs else 'none',
   simplified_selections=int(alt.retained_after_simplify.sum()),candidate_for_display=bool(z.retained_after_simplify.any()),
   min_BH=float(alt['p.adjust'].min()),max_BH=float(alt['p.adjust'].max()),median_BH=float(alt['p.adjust'].median()),
   min_fold=float(alt.fold_enrichment.min()),max_fold=float(alt.fold_enrichment.max()),min_hits=int(alt.k.min()),max_hits=int(alt.k.max()),
   min_hit_regions=int(alt.hit_regions.min()),max_hit_regions=int(alt.hit_regions.max()),shared_hit_genes=len(set.intersection(*hitsets)),union_hit_genes=len(set.union(*hitsets)),
   current_significant=bool(cur.passes_original_cutoffs),current_simplified=bool(cur.retained_after_simplify),current_BH=float(cur['p.adjust']),current_fold=float(cur.fold_enrichment),
   background_genes=int(cur.N),background_term_genes=int(cur.K)))
 stability=pd.DataFrame(rows);stability=stability.sort_values(['contrast','direction','ontology','significant_selections','max_BH','min_BH'],ascending=[True,True,True,False,True,True])
 wt('tables/term_consistency.tsv',stability)

if __name__=='__main__':main()
