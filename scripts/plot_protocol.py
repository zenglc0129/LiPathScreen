"""Schematic only. No fitted values or inferred path energies."""
from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch
import numpy as np
OUT=Path("paper/figures")
NAVY='#142E45'
TEAL='#00766C'
BRICK='#A4451D'
GRAY='#4F6170'
def theme():
    mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':8.6,'axes.labelsize':8.6,
        'axes.titlesize':9.3,'axes.titleweight':'bold','axes.spines.top':False,'axes.spines.right':False,
        'axes.edgecolor':'#798A96','axes.labelcolor':NAVY,'text.color':NAVY,
        'xtick.labelsize':8,'ytick.labelsize':8,'xtick.color':GRAY,'ytick.color':GRAY,
        'legend.fontsize':8,'svg.hashsalt':'IonGuardR50','svg.fonttype':'none','ps.fonttype':42,'pdf.fonttype':42,
        'mathtext.fontset':'dejavusans','lines.linewidth':1.45,'savefig.facecolor':'white'})
def save(fig,name):
    OUT.mkdir(exist_ok=True,parents=True)
    Path('work').mkdir(exist_ok=True)
    for fmt in ('pdf','png','svg'):
        opt=dict(metadata={'Date':None}) if fmt=='svg' else (dict(metadata={'CreationDate':None,'ModDate':None}) if fmt=='pdf' else {})
        fig.savefig(OUT/(name+'.'+fmt),dpi=600,**opt)
    fig.savefig('work/'+name+'.png',dpi=145)
    plt.close(fig)
def protocol():
    theme()
    fig=plt.figure(figsize=(6.44,3.34))
    a=fig.add_axes((0,0,1,1))
    a.set(xlim=(0,100),ylim=(0,100))
    a.axis('off')
    def label(x,y,t,c=NAVY,s=8.5,w='normal',al='left'):
        a.text(x,y,t,fontsize=s,fontweight=w,va='center',ha=al,color=c)
    def arrow(x,y,u,v,c=GRAY):
        a.add_patch(FancyArrowPatch((x,y),(u,v),arrowstyle='-|>',mutation_scale=9,color=c,lw=1.05))
    label(1,95,'(a)  Two representations of the same directed hop',s=9.8,w='bold')
    label(1,87,'Fixed periodic cell, atom order and two DFT-relaxed endpoints',GRAY)
    for x,c,head,sub in [(1,TEAL,'A   Archived band','DFT intermediates supplied'),(52,BRICK,'B   Endpoint interpolation','Five interior images generated')]:
        label(x,75,head,c,9.3,'bold')
        label(x,66,sub)
        pts=np.linspace(x+3,x+41,5 if x==1 else 7)
        y=54+np.sin(np.linspace(0,np.pi,len(pts)))*(5 if x==1 else 0)
        a.plot(pts,y,color=c,lw=1.32)
        a.scatter(pts[1:-1],y[1:-1],marker='o' if x==1 else 's',s=25,color='white',edgecolor=c,zorder=4)
        a.scatter(pts[[0,-1]],y[[0,-1]],s=35,marker='D',color=NAVY,zorder=4)
    label(1,44,'Schematic image sequences. Filled diamonds denote shared endpoints.',GRAY,7.8)
    a.plot([1,99],[38,38],color='#ACC0C9',lw=.7)
    label(1,31,'(b)  Evaluate each representation against one archived DFT reference',s=9.4,w='bold')
    label(1,20,'Three checkpoints',s=8.6,w='bold')
    label(1,10,'Maximum above start',GRAY,8.1)
    arrow(29,16,35,16)
    label(37,20,'Median and range',s=8.6,w='bold')
    label(37,10,'Predict and rank',GRAY,8.1)
    arrow(63,16,69,16)
    label(71,20,'Absolute error',s=8.6,w='bold')
    label(71,10,'Count errors ≥ 0.15 eV',GRAY,8.1)
    save(fig,'fig1_protocol')
if __name__=='__main__':protocol()
