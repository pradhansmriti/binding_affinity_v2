"""Plot saved exploratory DeepDTA and matched RF target predictions."""
import argparse
from pathlib import Path
import matplotlib.pyplot as plt
import pandas as pd

p=argparse.ArgumentParser(description=__doc__); p.add_argument('directory',type=Path); args=p.parse_args()
fig,axes=plt.subplots(1,2,figsize=(10,4.5),constrained_layout=True)
for ax,name,title in zip(axes,['mpro','EGFR'],['Mpro','EGFR']):
    d=pd.read_csv(args.directory/f'{name}-predictions.csv')
    ax.scatter(d['label'],d['prediction'],label='DeepDTA checkpoint',alpha=.7)
    ax.scatter(d['label'],d[['rf_seed_0','rf_seed_1','rf_seed_2']].mean(axis=1),label='RF mean across seeds',alpha=.7,marker='x')
    v=pd.concat([d['label'],d['prediction'],d[['rf_seed_0','rf_seed_1','rf_seed_2']].stack()]); lo,hi=v.min()-.2,v.max()+.2
    ax.plot([lo,hi],[lo,hi],color='gray',linestyle='--'); ax.set(xlim=(lo,hi),ylim=(lo,hi),xlabel='Released p-affinity label',ylabel='Predicted p-affinity (assumed for DeepDTA)',title=f'{title} (n={len(d)})'); ax.legend(fontsize=8)
fig.savefig(args.directory/'predictions.png',dpi=160)
