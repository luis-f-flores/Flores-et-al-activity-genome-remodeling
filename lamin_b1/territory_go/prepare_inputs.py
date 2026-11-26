"""Prepare fixed-background GO for unchanged balanced-pair LAD calls."""
from pathlib import Path
import hashlib,json,itertools,argparse
from datetime import datetime,timezone
import numpy as np
import pandas as pd

parser=argparse.ArgumentParser()
parser.add_argument('--signals',type=Path,required=True)
parser.add_argument('--states',type=Path,required=True)
parser.add_argument('--gene-links',type=Path,required=True)
parser.add_argument('--annotations',type=Path,required=True)
parser.add_argument('--output',type=Path,required=True)
args=parser.parse_args()
OUT=args.output
OUT.mkdir(parents=True,exist_ok=True)
SOURCES={}
G=[[0,1],[2,3,4],[5,6,7]]
CONS=[('Bic_vs_TTX',0,1),('Bic_Nimo_vs_TTX',0,2),('Bic_Nimo_vs_Bic',1,2)]
def stamp(p):
 p=Path(p);return dict(bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest())
def source(p):
 p=Path(p);SOURCES[str(p)]=stamp(p);return p
def rd(p):return pd.read_csv(source(p),sep='\t',float_precision='round_trip',low_memory=False)
def wr(name,d):
 p=OUT/name;p.parent.mkdir(exist_ok=True,parents=True);pd.DataFrame(d).to_csv(p,sep='\t',index=False,float_format='%.17g')
def dump(name,d):(OUT/name).write_text(json.dumps(d,indent=2,default=str)+'\n')

def main():
 for sub in ['inputs','tables','regions','gene_sets','logs','figures','qc']:(OUT/sub).mkdir(exist_ok=True,parents=True)
 plan=dict(state='preparing',created_utc=datetime.now(timezone.utc).isoformat(),
  calls='Shared-HMM LAD states: intermediate or high in either selected library.',
  contrasts=[x[0] for x in CONS],
  background='Fixed union of TSS-linked genes across all pairwise LAD universes; one-to-one Ensembl/Entrez mapping.',
  foreground='Gained: target LAD and reference non-LAD. Lost: reference LAD and target non-LAD.',
  GO='BP and CC; clusterProfiler4.6.2, org.Mm.eg.db3.16.0, GO.db3.16.0; original cutoffs and simplification.',
  consistency='Terms passing original cutoffs in every balanced pair selection. Pair selections are not biological replicates.')
 dump('RUN_MANIFEST.json',plan)
 a=dict(np.load(source(args.signals)))
 st=np.load(source(args.states))['states']
 assert list(a['IP_ids'])==['L9','L12','L11','L14','L16','L10','L13','L15']
 mem=rd(args.gene_links)
 cols=['gene_id','gene_name','gene_biotype','chromosome','tss0','bin_index']
 for col in cols[1:]:assert mem.groupby('gene_id')[col].nunique().max()==1
 bg=mem[cols].drop_duplicates('gene_id').sort_values('gene_id').reset_index(drop=True)
 assert len(bg)==8725 and not bg.gene_id.duplicated().any()
 bi=bg.bin_index.to_numpy(int)
 np.testing.assert_array_equal(bg.chromosome,a['chromosome'][bi])
 assert ((bg.tss0>=a['start'][bi])&(bg.tss0<a['start'][bi]+30000)).all()
 assert (st[bi]>=1).any(1).all()
 mp=rd(args.annotations/'64_GO_ID_mapping.tsv');assert set(mp.gene_id)==set(bg.gene_id)
 bg=bg.merge(mp[['gene_id','Entrez','mapping_status']],on='gene_id',validate='one_to_one')
 wr('inputs/background.tsv',bg)
 go=rd(args.annotations/'64_gene_GO.tsv');wr('inputs/frozen_gene_GO.tsv',go[go.ontology.isin(['BP','CC'])])
 sets=[];members=[];territory=[];definitions=[];all_masks={}
 for con,base,target in CONS:
  choices0=[G[base]] if base==0 else [list(x) for x in itertools.combinations(G[base],2)]
  choices1=[list(x) for x in itertools.combinations(G[target],2)]
  selections=[('current',G[base],G[target],False)]
  selections += [(f'pair{i+1}',b,t,True) for i,(b,t) in enumerate(itertools.product(choices0,choices1))]
  for sel,b,t,balanced in selections:
   bmask=(st[:,b]>=1).any(1);tmask=(st[:,t]>=1).any(1)
   for direction,mask in [('gained',tmask&~bmask),('lost',bmask&~tmask)]:
    set_id=f'{con}__{sel}__{direction}';regions=[];owner=np.full(len(mask),-1,int)
    for i in np.flatnonzero(mask):
     if regions and i==regions[-1][-1]+1 and a['chromosome'][i]==a['chromosome'][i-1] and a['start'][i]==a['start'][i-1]+30000:regions[-1].append(i)
     else:regions.append([i])
    rr=[]
    for j,ix in enumerate(regions):
     owner[ix]=j;rr.append(dict(chromosome=a['chromosome'][ix[0]],start0=int(a['start'][ix[0]]),end0=int(a['start'][ix[-1]]+30000),region_id=j,bins=len(ix),clean_bp=int(a['clean_bp'][ix].sum())))
    rdf=pd.DataFrame(rr);wr(f'regions/{set_id}.tsv',rdf)
    fg=bg.loc[mask[bi]].copy();fg['region_id']=owner[fg.bin_index.to_numpy(int)];assert (fg.region_id>=0).all()
    fg['set_id']=set_id;members.append(fg)
    wr(f'gene_sets/{set_id}.tsv',fg)
    label=lambda x:'+'.join(a['IP_ids'][x])
    sets.append(dict(set_id=set_id,contrast=con,selection=sel,balanced=balanced,direction=direction,reference_libraries=label(b),target_libraries=label(t),genes=len(fg),mapped_genes=int((fg.mapping_status=='mapped_one_to_one').sum()),regions=len(regions),territory_Mb=a['clean_bp'][mask].sum()/1e6))
    all_masks[set_id]=mask
  # Intersection/union are descriptive checks, not a replacement map.
  for direction in ['gained','lost']:
   keys=[r['set_id'] for r in sets if r['contrast']==con and r['direction']==direction and r['balanced']]
   masks=np.column_stack([all_masks[k] for k in keys]);u=masks.any(1);inter=masks.all(1)
   genes_by=[set(bg.loc[all_masks[k][bi],'gene_id']) for k in keys]
   definitions.append(dict(contrast=con,direction=direction,selections=len(keys),union_Mb=a['clean_bp'][u].sum()/1e6,intersection_Mb=a['clean_bp'][inter].sum()/1e6,stable_territory_percent=100*a['clean_bp'][inter].sum()/a['clean_bp'][u].sum(),union_genes=len(set.union(*genes_by)),intersection_genes=len(set.intersection(*genes_by))))
 wr('inputs/sets.tsv',sets);wr('inputs/foregrounds.tsv',pd.concat(members));wr('tables/region_gene_consistency.tsv',definitions)
 for p,v in SOURCES.items():assert stamp(p)==v
 plan.update(state='inputs_prepared',background_genes=len(bg),mapped_background_genes=int((bg.mapping_status=='mapped_one_to_one').sum()),foreground_sets=len(sets),balanced_foreground_sets=sum(s['balanced'] for s in sets),sources=SOURCES,preparation_source=stamp(__file__),checks=dict(TSS_bins_verified=True,source_hashes_unchanged=True))
 dump('RUN_MANIFEST.json',plan)
 print(pd.DataFrame(sets)[['contrast','selection','direction','genes','mapped_genes','territory_Mb']].to_string(index=False))
 print('PREPARED',len(sets),'sets; fixed background',len(bg))

if __name__=='__main__':main()
