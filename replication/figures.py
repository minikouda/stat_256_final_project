import csv
import sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Patch
from matplotlib.ticker import MultipleLocator

root=Path(sys.argv[1]) if len(sys.argv)>1 else Path('.')
out=Path(sys.argv[2]) if len(sys.argv)>2 else Path('.')
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10.5,'axes.spines.top':False,'axes.spines.right':False,'axes.grid':False,'pdf.fonttype':42,'savefig.bbox':'tight'})
navy='#19476a'; teal='#078b87'; ink='#182d3b'; rst='#bd553f'; gray='#647581'; pale='#e8edf0'; blue='#c8dce9'
def write(fig,name):
    fig.savefig(out/(name+'.pdf'),dpi=160,bbox_inches='tight',pad_inches=.09)
    plt.close(fig)

# Fig. 1. Structural geometry, not an empirical outcome plot.
fig,axs=plt.subplots(1,2,figsize=(9,3.55),layout='constrained')
for ax,full in zip(axs,[True,False]):
    for i in range(3):
        for j in range(3):
            fc,txt=pale,'—'
            if (i==0 or j==0): fc,txt=blue,'Observed'
            if (i,j)==(1,1): fc,txt=('#88d5cf','Late-group\nblock') if full else ('white','Withheld')
            if (i,j)==(2,2): fc,txt='#f3d3c8','Target'
            rec=Rectangle((j,i),1,1,fc=fc,ec='white',lw=2)
            ax.add_patch(rec);ax.text(j+.5,i+.5,txt,ha='center',va='center',color=ink,fontsize=9)
            if (i,j)==(1,1) and not full: rec.set_edgecolor(gray);rec.set_linewidth(1);rec.set_linestyle('--')
    ax.set(xlim=(-.03,3.03),ylim=(3.02,-.02));ax.set_aspect('equal')
    ax.set_xticks([.5,1.5,2.5],['Pre (P)','Intermediate (I)','Final (F)'])
    ax.xaxis.tick_top()
    ax.set_yticks([.5,1.5,2.5],['Never (H)','Later (L)','Early (E)'])
    ax.tick_params(length=0,pad=4)
    for s in ax.spines.values():s.set_visible(False)
    ax.set_title('Full staircase' if full else 'Outer strips only',pad=34,weight='bold',color=ink)
write(fig,'mask')

# Fig. 2. Rate diagram, purely analytical.
fig,ax=plt.subplots(figsize=(8.5,2.8),layout='constrained')
ax.set(xlim=(0,.80),ylim=(0,1))
zones=[(0,.25,'#e6ecef'),(.25,.5,'#a9ddd7'),(.5,.8,'#c8dce9')]
for left,right,col in zones:
    ax.axvspan(left,right,color=col)
for b in [.25,.5]:ax.axvline(b,ls='--',lw=1,color=gray)
ax.text(.125,.52,'Neither experiment\nis uniformly consistent',ha='center',va='center',color=ink)
ax.text(.375,.52,'Only the full staircase\nis uniformly consistent',ha='center',va='center',weight='bold',color=ink)
ax.text(.65,.52,'Both experiments\nare uniformly consistent',ha='center',va='center',color=ink)
ax.text(.375,.17,r'$s=n^{3/8}$',ha='center',color=ink)
ax.annotate('',xy=(.375,.31),xytext=(.375,.23),arrowprops=dict(arrowstyle='->',color=ink))
ax.set_xticks([0,.25,.375,.5,.75],['0','1/4','3/8','1/2','3/4'])
ax.set_yticks([]);ax.spines['left'].set_visible(False)
ax.set_xlabel(r'Weak-link exponent $\beta$ in $s=n^\beta$')
write(fig,'regimes')

# Fig. 3. A range of outputs is not the same thing as an identification region.
fig,ax=plt.subplots(figsize=(8.5,2.75),layout='constrained')
ax.set(xlim=(-1.5,3.6),ylim=(0,1.4))
ax.hlines(.55,-1.15,3.3,color=gray,lw=.8)
ax.hlines(.55,-.95,.95,color=navy,lw=8)
ax.vlines([-.95,.95],.43,.67,color=navy,lw=1)
ax.scatter([2.65],[.55],marker='D',color=rst,zorder=4)
ax.text(0,.87,'Envelope containing every positive-penalty fit',ha='center',color=navy)
ax.text(2.65,.87,'True target in the\nseparation construction',ha='center',color=rst)
ax.annotate('',xy=(2.65,.31),xytext=(.95,.31),arrowprops=dict(arrowstyle='<->',color=gray))
ax.text(1.80,.18,'Gap that tuning cannot remove',ha='center',color=ink)
ax.set(xticks=[-.95,0,.95,2.65],xticklabels=[r'$U-C$',r'$U$',r'$U+C$',r'$\mu$'],yticks=[])
for k in ax.spines.values():k.set_visible(False)
ax.tick_params(length=0)
write(fig,'envelope')

# Fig. 4. Published EIA outcomes scored on artificial masks.
def read(name):
    with (root/name).open() as f:return list(csv.DictReader(f))
d=read('paired_summary.csv')
raw=read('full_summary.csv')
years=[x for x in d if x['era'].isdigit()]
pooled=next(q for q in d if q['era']=='all')
pooled_raw=next(q for q in raw if q['era']=='all')
lab=[r['era']+'–'+str(int(r['era'])+1)[-2:] for r in years]
X=np.arange(len(years))
fig,(ax,bx)=plt.subplots(1,2,figsize=(9.5,3.55),gridspec_kw={'width_ratios':[1.6,1]},layout='constrained')
def vals(k):return [float(x[k])*1000 for x in years]
ax.plot(X,vals('rmse5_same_lambda'),color=gray,ls='--',marker='o',label='Outer strips; identical penalty')
ax.plot(X,vals('rmse6'),color=teal,lw=2,marker='o',label='Full staircase')
ax.set_xticks(X,lab);ax.set_ylabel(r'RMSE $\times 1{,}000$ (log units)')
ax.set_title('A. Paired comparison by target window',loc='left',weight='bold',fontsize=10.5)
ax.legend(frameon=False,fontsize=8)
ax.grid(axis='y',alpha=.18)
ks=['Full staircase','Outer strips','Full-data TLS']
vs=np.array([float(pooled['rmse6']),float(pooled['rmse5_same_lambda']),float(pooled_raw['tls_RMSE'])])*1000
bx.barh(ks,vs,color=[teal,gray,'#d2a08a'],height=.52)
bx.invert_yaxis();bx.set_xlabel(r'Pooled RMSE $\times 1{,}000$')
bx.set_xlim(0,12.4)
for yy,z in enumerate(vs): bx.text(z+.15,yy,f'{z:.2f}',va='center',color=ink)
bx.set_title('B. Aggregate errors',loc='left',weight='bold',fontsize=10.5)
write(fig,'eia')
