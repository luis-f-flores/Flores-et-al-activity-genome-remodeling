"""Draw the relative timing of promoter methylation and RNA changes."""
from pathlib import Path
import argparse,json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.font_manager import fontManager
p=argparse.ArgumentParser(description=__doc__);p.add_argument('--inputs',type=Path,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--fonts',type=Path,required=True)
args=p.parse_args();args.output.mkdir(parents=True,exist_ok=True)
o=json.loads((args.inputs/'plot_values.json').read_text());a=o['overlap']
assert a['shared']==84
for n in ['arial.ttf','arialbd.ttf']:fontManager.addfont(str(args.fonts/n))
plt.rcParams.update({'font.family':'Arial','font.size':9,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.65})
width,height=85,70
fig=plt.figure(figsize=(width/25.4,height/25.4))
def ax(x,y,w,h):return fig.add_axes([x/width,1-(y+h)/height,w/width,h/height])
def txt(x,y,s,**kw):kw.setdefault('va','top');return fig.text(x/width,1-y/height,s,**kw)
def panel(x,y,l,title):txt(x,y,l,fontweight='bold',fontsize=11);txt(x+5,y,title,fontsize=9)
panel(2,3,'A','Relative timing')
ta=ax(14,14,65,39);v=[z['n'] for z in o['timing']];assert v==[27,22,35]
ta.bar(range(3),v,color=['#ED746C','#2BAD50','#759BD1'],width=.72)
ta.set_ylim(0,40);ta.set_yticks([0,10,20,30,40]);ta.set_ylabel('Genes',fontsize=9,labelpad=3)
ta.set_xticks(range(3),['Coincident','Expression\nfirst','Methylation\nfirst'],fontsize=7.7);ta.tick_params(axis='both',labelsize=8,length=2,pad=2)
for i,z in enumerate(o['timing']):ta.text(i,z['n']+.8,f"{z['percentage']:.0f}%",ha='center',fontsize=8)
txt(46.5,64,f"Timing P = {a['timing_chisquare_P']:.3f}",ha='center',fontsize=8)

fig.savefig(args.output/'Fig_S12A.pdf');plt.close(fig)
