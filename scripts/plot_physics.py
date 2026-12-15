"""Paired profiles and the complete development spread distribution."""
from plot_protocol import theme,save,TEAL,BRICK,NAVY,GRAY
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import NullLocator
import numpy as np,csv
from collections import defaultdict
PURPLE='#6454A3'
INK='#192631'
GRID='#D9E1E3'
def load(name):
    with (Path('evidence')/name).open(encoding='utf8') as f:return list(csv.DictReader(f))
def mechanism():
    theme()
    prof=defaultdict(list)
    for r in load('dev_profiles.csv'):
        if r['case'] in ('P03','P05'):
            prof[r['case'],r['band'],r['model']].append((int(r['image']),float(r['energy_eV'])))
    cases=load('dev_low_spread_physics.csv')
    assert len(cases)==168
    specs=[('mp','MACE-MP',TEAL,'o','-'),('omat','MACE-OMAT',BRICK,'s','--'),
           ('chgnet','CHGNet',PURPLE,'^','-.'),('dft','DFT on A',INK,'D','-')]
    fig=plt.figure(figsize=(6.44,5.83))
    legend=[Line2D([],[],label=lab,marker=mk,ls=ls,color=c,lw=1.2,ms=3.5,mew=.8,
                     mfc='white' if m=='dft' else c) for m,lab,c,mk,ls in specs]
    legend.append(Line2D([],[],label='DFT maximum on A',ls=':',color=INK,lw=1.2))
    fig.legend(handles=legend,ncol=5,loc='upper center',bbox_to_anchor=(.52,.998),frameon=False,
               columnspacing=1.0,handletextpad=.42,handlelength=1.7,fontsize=7.75)
    left=[.103,.412,.721]
    for i,(code,base,title,yr,yt) in enumerate([('P03',.719,'(a)  P03   Common overestimate',(-.13,.735),[0,.3,.6]),
            ('P05',.472,'(b)  P05   Common underestimate',(-.84,1.25),[-.6,0,.6,1.2])]):
        case=next(r for r in cases if r['case']==code)
        fig.text(.019,base+.197,title,weight='bold',fontsize=9.15)
        fig.text(.965,base+.197,'Li detour  %.3f Å     Host RMS  %.3f Å'%(float(case['A_detour']),float(case['A_host_rms'])),ha='right',fontsize=7.8,color=GRAY)
        for j,(t,label) in enumerate([('A','A   Archived'),('B','B   Linear'),('IDPP','IDPP')]):
            ax=fig.add_axes((left[j],base,.249,.146))
            ax.set(ylim=yr,xlim=(-.03,1.03),yticks=yt,xticks=[0,.5,1])
            ax.tick_params(pad=2,length=2.1,width=.65,labelsize=7.4)
            if i==0:ax.set_xticklabels([])
            else:ax.set_xticklabels(['0','0.5','1'])
            if j:ax.set_yticklabels([])
            else:ax.set_ylabel('Energy (eV)',fontsize=8.1,labelpad=3)
            ax.set_title(label,fontsize=8.1,pad=2.6,weight='normal')
            ax.axhline(0,color=GRID,lw=.8)
            ax.axhline(float(case['y']),color=INK,ls=':',lw=1.05)
            for m,lab,c,mk,ls in specs:
                if m=='dft' and t!='A':continue
                pts=sorted(prof[code,t,m])
                x,y=zip(*pts)
                assert len(x)==(5 if t=='A' else 7) and min(y)>yr[0] and max(y)<yr[1]
                ax.plot(np.array(x)/max(x),y,ls=ls,marker=mk,lw=1.0,color=c,ms=3.1,mec=c,mew=.65,
                        mfc='white' if m=='dft' else c)
    fig.text(.525,.411,'Normalized image index',ha='center',fontsize=8.2)
    fig.text(.019,.362,'(c)  Minimum separation and checkpoint spread on B',weight='bold',fontsize=9.15)
    ax=fig.add_axes((.103,.091,.592,.232))
    ax.set(xlim=(.2,2.5),ylim=(.00065,1500),yscale='log',xticks=[.5,1,1.5,2,2.5])
    ax.axvspan(.2,1,facecolor='#EEF2F4')
    ax.axhline(.1,color=NAVY,ls=(0,(3,2)),lw=.85)
    ax.axvline(1,color=GRAY,lw=.8,ls=':')
    ax.yaxis.set_minor_locator(NullLocator())
    ax.set_yticks([.001,.01,.1,1,10,100,1000],labels=['≤0.001','0.01','0.1','1','10','100','1000'])
    ax.tick_params(labelsize=7.5,length=2.2,pad=2)
    ax.set_xlabel('Minimum interior pair distance (Å)',fontsize=8.3,labelpad=2.8)
    ax.set_ylabel('Spread (eV)',fontsize=8.3,labelpad=2)
    legend=[]
    for idx,(tag,c,m,label) in enumerate([('higher','#758895','o','Higher spread'),('within',TEAL,'o','Low, within margin'),('O',BRICK,'s','Low, common O'),('U',PURPLE,'^','Low, common U')]):
        s=[r for r in cases if r['B_class']==tag]
        pts=[(float(r['B_dmin']),max(.001,float(r['B_s']))) for r in s]
        x,y=zip(*pts)
        ax.scatter(x,y,s=10 if not idx else 18,edgecolors=c,marker=m,facecolors='none' if idx<2 else c,lw=.85)
        legend.append(Line2D([],[],marker=m,color=c,ls='',mfc='white' if idx<2 else c,label=label+' ('+str(len(s))+')',ms=4.2))
    ax.text(.27,2.4,'11 contacts',fontsize=7.4,color=NAVY)
    ax.text(.27,.025,'s ≤ 0.10 eV',fontsize=7.4,color=NAVY)
    fig.legend(handles=legend,loc='center left',bbox_to_anchor=(.711,.207),frameon=False,
               fontsize=7.65,handlelength=1.05,handletextpad=.45,labelspacing=.97,title='Development events',title_fontsize=8)
    save(fig,'Fig4_mechanisms')
if __name__=='__main__':mechanism()
