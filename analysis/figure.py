"""Render a static explanation from the frozen cohort score ledger."""
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.ticker import PercentFormatter
from pathlib import Path
import numpy as np
import pandas as pd
OUT=Path('results')
a=pd.read_csv(OUT/'chain.csv')
v=a[(a.method=='BAY')&(a['sample']=='K4')&(a.variant=='plain')]
r=pd.read_csv(OUT/'cohorts.csv').iloc[0]
xs=np.arange(len(v))
labels=['Flat' if j==0 else str(j) for j in v.step]
ink='#142f3d';soft='#44616a';rule='#d6dfdc';paper='#fbfbf8'
colors=['#00766f','#c76725','#53629c']
fig=plt.figure(figsize=(13,6.8),facecolor=paper)
def text(x,y,t,size,**kw):
    fig.text(x,y,t,fontsize=size,color=kw.pop('color',ink),ha='left',va='center',**kw)
text(.043,.951,'VIRTUAL ROMAN     /     BAY     /     FIXED F087 UNION',10.3,weight='bold',color=colors[0])
text(.043,.882,'The foreground share stabilizes as the distribution keeps changing',22.5,family='serif')
text(.043,.823,'The same 489 selected draws from 272 IDs at every step. Dashed lines show weighted reference shares.',12,color=soft)
def style(ax):
    ax.set_xticks(xs,labels)
    ax.grid(axis='y',lw=.75,color=rule)
    ax.set_axisbelow(True)
    ax.spines[:].set_visible(False)
    ax.set_facecolor(paper)
    ax.tick_params(length=0,pad=6,labelsize=10.5,colors=soft)
    ax.set_xlabel('EM update',color=soft,labelpad=9)
    ax.set_xlim(-.53,6.53)
text(.044,.743,'How much mass lies at low redshift?',14,weight='bold')
text(.536,.743,'Where does the KL penalty come from?',14,weight='bold')
l=fig.add_axes([.087,.218,.378,.393]);style(l)
l.set_ylim(0,.81);l.yaxis.set_major_formatter(PercentFormatter(xmax=1))
l.set_yticks([0,.2,.4,.6,.8])
for i,(key,title,c) in enumerate([('fg','Foreground  (z ≤ 2.5)',colors[0]),('first','First bin  (z < 0.25)',colors[1])]):
    l.axhline(r[key],c=c,lw=1.25,ls=(0,(3,3)))
    l.plot(xs,v[key],c=c,marker='o',lw=2.4,ms=6)
    text(.05+.208*i,.677,'●  '+title,10.7,color=c,weight='bold')
    for k in [0,6]:
        dx=0 if k else (-.21 if key=='fg' else .63)
        l.text(k+dx,v[key].iloc[k]+(.045 if key=='first' and k else -.079 if k else .105 if key=='fg' else -.010),
                 f"{100*v[key].iloc[k]:.1f}%",ha='center',fontsize=10.5,color=c,weight='bold')
b=fig.add_axes([.567,.218,.391,.393]);style(b);b.set_ylim(0,1.01);bottom=np.zeros(len(v))
for i,(key,title,x) in enumerate([('foreground_split','Split',.545),('within_fg','Within foreground',.631),('within_rest','Within rest',.823)]):
    b.bar(xs,v[key],bottom=bottom,color=colors[i],width=.69)
    text(x,.677,'■  '+title,10.7,color=colors[i],weight='bold')
    bottom+=v[key].to_numpy()
for j,amount in enumerate(bottom):b.text(j,amount+.025,f'{amount:.3f}',ha='center',va='bottom',fontsize=10.2,color=ink,weight='bold')
text(.044,.078,'KL is measured in nats across 60 redshift bins of width 0.25. The split compares foreground and higher redshifts as two groups.',10.7,color=soft)
text(.044,.042,'Each within-group term compares the conditional shapes, weighted by that group’s reference share. Bars sum to the total KL.',10.7,color=soft)
fig.savefig(OUT/'why.png',dpi=130)
