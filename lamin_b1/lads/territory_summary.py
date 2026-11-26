"""Summarize LAD territory across all within-condition pairs of libraries."""
from pathlib import Path
from itertools import combinations,product
import argparse,csv,json
import numpy as np

def write(path,rows):
    with path.open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');writer.writeheader();writer.writerows(rows)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--arrays',type=Path,required=True)
    parser.add_argument('--states',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args();args.output.mkdir(parents=True,exist_ok=True)
    a=np.load(args.arrays);bp=a['clean_bp'];st=np.load(args.states)['states'];ids=a['IP_ids'].tolist()
    assert ids==['L9','L12','L11','L14','L16','L10','L13','L15']
    assert st.shape==(len(bp),8) and set(np.unique(st))=={0,1,2}
    pairs=[list(combinations(g,2)) for g in [[0,1],[2,3,4],[5,6,7]]]
    reference=st[:,[0,1]].max(1);mb=lambda m:float(bp[m].sum()/1e6)
    states=[]
    for condition,choices in zip(['TTX','Bic','Bic + Nimo'],pairs):
        for pair in choices:
            x=st[:,pair].max(1)
            row=dict(condition=condition,pair='/'.join(ids[i] for i in pair),non_B1_Mb=mb(x==0),intermediate_Mb=mb(x==1),high_Mb=mb(x==2),LAD_Mb=mb(x>=1),gained_Mb=mb((x>=1)&(reference==0)),lost_Mb=mb((x==0)&(reference>=1)))
            assert abs(row['LAD_Mb']-mb(reference>=1)-row['gained_Mb']+row['lost_Mb'])<1e-8
            states.append(row)
    rows=[]
    for bpair,npair in product(pairs[1],pairs[2]):
        t=reference>=1;b=st[:,bpair].max(1)>=1;n=st[:,npair].max(1)>=1;gain=b&~t;loss=t&~b
        row=dict(definition='balanced_two_any',Bic_pair='/'.join(ids[i] for i in bpair),Nimo_pair='/'.join(ids[i] for i in npair),TTX_LAD_Mb=mb(t),Bic_LAD_Mb=mb(b),Nimo_LAD_Mb=mb(n),Bic_gain_Mb=mb(gain),Bic_loss_Mb=mb(loss),gain_TTX_like_Mb=mb(gain&~n),loss_TTX_like_Mb=mb(loss&n),Nimo_gain_Mb=mb(n&~t),Nimo_loss_Mb=mb(t&~n))
        row['gain_TTX_like_percent']=100*row['gain_TTX_like_Mb']/row['Bic_gain_Mb'];row['loss_TTX_like_percent']=100*row['loss_TTX_like_Mb']/row['Bic_loss_Mb'];rows.append(row)
    summary_direct = {'gained_Mb':float(np.mean([mb((st[:,npair].max(1)>=1)&(st[:,bpair].max(1)==0)) for bpair,npair in product(pairs[1],pairs[2])])), 'lost_Mb':float(np.mean([mb((st[:,npair].max(1)==0)&(st[:,bpair].max(1)>=1)) for bpair,npair in product(pairs[1],pairs[2])]))}
    write(args.output/'state_territory.tsv',states);write(args.output/'territory_combinations.tsv',rows)
    summary={name:{k:float(np.mean([r[k] for r in states if r['condition']==name])) for k in ['LAD_Mb','intermediate_Mb','high_Mb','gained_Mb','lost_Mb']} for name in ['TTX','Bic','Bic + Nimo']}
    summary['Bic_Nimo_vs_Bic']=summary_direct
    for direction in ['gain','loss']:
        summary[direction+'_counteracted_percent']=100*np.mean([r[direction+'_TTX_like_Mb'] for r in rows])/np.mean([r['Bic_'+direction+'_Mb'] for r in rows])
    (args.output/'territory_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2))
if __name__=='__main__':main()
