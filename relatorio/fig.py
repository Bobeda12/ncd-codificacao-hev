import os
AQUI=os.path.dirname(os.path.abspath(__file__)); RAIZ=os.path.dirname(AQUI); os.chdir(AQUI)
import pandas as pd, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
r=pd.read_csv(os.path.join(RAIZ,'saidas/hev/resultados.csv'))
ordem=['original','pp_texto','neutro_texto','pp_bits','neutro_bits']
rot={'original':'Original','pp_texto':'PP, texto','neutro_texto':'Neutro, texto','pp_bits':'PP, binário','neutro_bits':'Neutro, binário'}
comps=['bzip2','zstd','brotli','ppmd']; cn={'bzip2':'bzip2','zstd':'zstd','brotli':'brotli','ppmd':'PPMd'}
mets=[('nj','NJ'),('upgma','UPGMA'),('complete','Complete linkage')]
cmap=LinearSegmentedColormap.from_list('b',['#cce3fd','#84b9f3','#338ced','#1b64be','#0e3d7e'])
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9})
fig,axs=plt.subplots(1,3,figsize=(7.2,2.9),sharey=True)
for ax,(m,mn) in zip(axs,mets):
    t=r[r.metodo==m].pivot(index='codificacao',columns='compressor',values='RF').loc[ordem,comps].values
    ax.imshow(t,cmap=cmap,vmin=0,vmax=90,aspect='auto')
    for i in range(5):
        for j in range(4):
            v=t[i,j]; ax.text(j,i,str(v),ha='center',va='center',color='white' if v>45 else '#1a1a1a',fontsize=9)
    ax.set_xticks(range(4)); ax.set_xticklabels([cn[c] for c in comps])
    ax.set_title(mn,fontsize=10); ax.tick_params(length=0)
    for s in ax.spines.values(): s.set_visible(False)
    ax.set_xticks(np.arange(-.5,4,1),minor=True); ax.set_yticks(np.arange(-.5,5,1),minor=True)
    ax.grid(which='minor',color='white',linewidth=2); ax.tick_params(which='minor',length=0)
axs[0].set_yticks(range(5)); axs[0].set_yticklabels([rot[o] for o in ordem])
fig.tight_layout(); fig.savefig('fig_rf_hev.pdf'); fig.savefig('fig_rf_hev.png',dpi=150)
