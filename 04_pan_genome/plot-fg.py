"""Run from this folder: python plot.py [results]"""
import sys,csv
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.patches import Wedge,Circle,Rectangle
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable
p=Path(sys.argv[1] if len(sys.argv)>1 else 'results')
plt.rcParams.update({'pdf.fonttype':42,'font.size':10})
fig,axs=plt.subplots(1,2,figsize=(16,9))
fig.subplots_adjust(left=.075,right=.99,bottom=.16,top=.78,wspace=.19)
norm=Normalize(.55,.95)
cmap=plt.get_cmap('YlOrRd')
for ax,key,title,caption in zip(axs,'FG',['Shared orthogroups','Identical copy number'],['Shared orthogroups / all orthogroups in the row isolate','Equal-copy shared orthogroups / all shared orthogroups']):
    table=list(csv.reader(open(p/(key+'.tsv')),delimiter='\t'))
    labels=[s.replace('VW6.final','VW6') for s in table[0][1:]]
    n=len(labels)
    ax.set(xlim=(-.5,n-.5),ylim=(n-.5,-.5),aspect='equal')
    for i,row in enumerate(table[1:]):
        for j,x in enumerate(map(float,row[1:])):
            ax.add_patch(Rectangle((j-.5,i-.5),1,1,facecolor='#f0f3f6' if i==j else 'white',edgecolor='#ced6da',lw=.4))
            if i==j:continue
            ax.add_patch(Wedge((j,i),.427,-90,360*x-90,facecolor=cmap(norm(x)),edgecolor='#422e31',lw=.48))
            ax.add_patch(Circle((j,i),.427,fill=False,edgecolor='#422e31',lw=.48))
    ax.set_xticks(range(n),labels,rotation=90);ax.xaxis.tick_top()
    ax.set_yticks(range(n),labels);ax.tick_params(length=0,pad=4)
    for s in ax.spines.values():s.set_visible(False)
    ax.text(-.12,1.20,key.lower(),transform=ax.transAxes,weight='bold',fontsize=20)
    ax.text(0,1.20,title,transform=ax.transAxes,weight='bold',fontsize=14)
    ax.text(.5,-.06,caption,transform=ax.transAxes,ha='center')
bar=fig.colorbar(ScalarMappable(norm=norm,cmap=cmap),cax=fig.add_axes([.36,.06,.34,.014]),orientation='horizontal')
bar.set_ticks([.55,.65,.75,.85,.95],labels=['55%','65%','75%','85%','95%'])
bar.outline.set_visible(False)
for ext in ['pdf','png']:fig.savefig('Fig8fg.'+ext,dpi=300,bbox_inches='tight')
