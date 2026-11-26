"""Plot mean territory and reversal from all within-condition library pairs."""
from pathlib import Path
import argparse,json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--inputs',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();a.output.mkdir(parents=True,exist_ok=True)
    d=json.loads((a.inputs/'territory_summary.json').read_text())
    plt.rcParams.update({'font.size':8,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
    fig,(left,right)=plt.subplots(1,2,figsize=(7,2.5),gridspec_kw={'width_ratios':[1,1.5]})
    names=['TTX','Bic','Bic + Nimo'];x=np.arange(3)
    iv=[d[n]['intermediate_Mb'] for n in names];hv=[d[n]['high_Mb'] for n in names]
    left.bar(x,iv,width=.38,color='#71bbdd',label='Intermediate')
    left.bar(x,hv,bottom=iv,width=.38,color='#164a63',label='High')
    left.set(xticks=x,xticklabels=['TTX','Bicuculline','Bic + nimodipine'],ylabel='LAD territory (Mb)',title='D')
    left.tick_params(axis='x',rotation=30);left.legend(frameon=False,fontsize=7,loc='lower left',bbox_to_anchor=(0,1.03),ncol=2)
    labels=['Bicuculline vs TTX','Co-treatment vs TTX','Co-treatment vs bicuculline']
    gain=[d['Bic']['gained_Mb'],d['Bic + Nimo']['gained_Mb'],d['Bic_Nimo_vs_Bic']['gained_Mb']]
    loss=[d['Bic']['lost_Mb'],d['Bic + Nimo']['lost_Mb'],d['Bic_Nimo_vs_Bic']['lost_Mb']]
    y=np.arange(3)
    right.barh(y,-np.array(loss),height=.38,color='#0072b2',label='Lost')
    right.barh(y,gain,height=.38,color='#d55e00',label='Gained')
    right.barh(0,-loss[0]*d['loss_counteracted_percent']/100,height=.38,facecolor='none',edgecolor='black',hatch='////')
    right.barh(0,gain[0]*d['gain_counteracted_percent']/100,height=.38,facecolor='none',edgecolor='black',hatch='////')
    for yy,l,g in zip(y,loss,gain):
        right.text(-l/2,yy,f'{l:.0f}',ha='center',va='center',color='white')
        right.text(g/2,yy,f'{g:.0f}',ha='center',va='center',color='white')
    right.set(yticks=y,yticklabels=labels,xlabel='LAD territory (Mb)',title='E');right.invert_yaxis()
    right.axvline(0,color='black',lw=.6)
    right.legend(frameon=False,fontsize=7,loc='lower right',bbox_to_anchor=(1,1.03),ncol=2)
    fig.text(.57,.02,f'Hatched bicuculline changes counteracted: lost {d["loss_counteracted_percent"]:.0f}%; gained {d["gain_counteracted_percent"]:.0f}%',fontsize=7,ha='center')
    fig.tight_layout(rect=[0,.12,1,1]);fig.savefig(a.output/'Fig_1DE.pdf');fig.savefig(a.output/'Fig_1DE.png',dpi=200);plt.close(fig)
if __name__=='__main__':main()
