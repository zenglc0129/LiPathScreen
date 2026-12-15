"""Typeset the released event-weighted aggregates and authorized development pairs."""
import csv
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
os.chdir(ROOT)
os.environ['MPLCONFIGDIR'] = str(ROOT / 'work' / 'mplphys')

from plot_protocol import BRICK, GRAY, NAVY, TEAL, save, theme
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.ticker import NullLocator, ScalarFormatter

EVIDENCE = ROOT / 'evidence'
WIDTH = 6.44
GRID = '#D9E1E3'
TRACKS = {'A': (TEAL, 'o'), 'B': (BRICK, 's')}


def rows(name):
    with (EVIDENCE / name).open(encoding='utf-8-sig', newline='') as stream:
        return list(csv.DictReader(stream))


def error_range(row):
    point, lower, upper = (100 * float(row[k]) for k in ('estimate', 'ci_low', 'ci_high'))
    if not lower <= point <= upper:
        raise ValueError('Released estimate outside rendered interval')
    return point, [[point-lower], [upper-point]]


def panel(fig, x, label):
    fig.text(x, .95, label, fontsize=9.4, fontweight='bold', ha='left', va='top')


def style(ax, grid_axis):
    ax.set_axisbelow(True)
    ax.grid(axis=grid_axis, color=GRID, lw=.55)
    ax.tick_params(length=3.0, width=.65, pad=3)


def retention():
    released = {(r['track'], r['metric'], float(r['retention_target'])):r
                for r in rows('risk_coverage.csv') if r['weight']=='event' and r['track'] in TRACKS}
    levels = (.1, .2, .3, .5)
    fig = plt.figure(figsize=(WIDTH, 3.2))
    axes = [fig.add_axes((.095,.245,.348,.58)), fig.add_axes((.600,.245,.369,.58))]
    panel(fig, .048, '(a)  Retained-event risk')
    panel(fig, .532, '(b)  Change from full-cohort risk')
    for col, (ax, metric) in enumerate(zip(axes, ('selective_Z_risk','risk_minus_full_reference'))):
        style(ax, 'y')
        for t, (c, marker) in TRACKS.items():
            if col == 0:
                ref = [float(released[t,'full_Z_reference',v]['estimate']) for v in levels]
                if len(set(ref)) != 1:
                    raise ValueError('Expected one full-cohort reference per track')
                ax.axhline(100*ref[0], ls=(0,(3,2)), color=c, lw=.95)
            for v in levels:
                point, ci = error_range(released[t,metric,v])
                # Offset symbols around their nominal tick; retention levels are discrete.
                x = 100*v + (-.8 if t=='A' else .8)
                ax.errorbar(x, point, yerr=ci, fmt=marker, ms=4.6, mfc=c, mec='white', mew=.5,
                            ecolor=c, color=c, elinewidth=1.05, capsize=2.2, zorder=4)
        ax.set_xticks([10,20,30,50])
        ax.set_xlim(6,54)
        ax.set_xlabel('Nominal retention (%)', labelpad=5)
    axes[0].set(ylim=(-1,101),yticks=[0,25,50,75,100],ylabel='Large-error risk (%)')
    axes[1].axhline(0, color=GRAY, lw=.9)
    axes[1].set(ylim=(-41,13),yticks=[-40,-30,-20,-10,0,10],ylabel='Risk difference (pp)')
    handles = [Line2D([],[],marker=m,ls='',ms=5,mfc=c,mec=c,label=name)
               for (c,m),name in zip(TRACKS.values(),('A  Archived images','B  Endpoint interpolation'))]
    handles += [Line2D([],[],ls=(0,(3,2)),lw=1,color=GRAY,label='Full-track risk in (a)')]
    fig.legend(handles=handles,loc='lower center',bbox_to_anchor=(.50,.008),ncol=3,
               frameon=False,handlelength=1.45,columnspacing=1.4,handletextpad=.5)
    save(fig,'fig2_retention')


def paired():
    data = {(r['population'],r['metric']):r for r in rows('paired_path_summary.csv') if r['weight']=='event'}
    fig = plt.figure(figsize=(WIDTH, 3.22))
    panel(fig, .03, '(a)  Joint error counts')
    panel(fig, .463, '(b)  Paired change in large-error risk')
    matrix = fig.add_axes((.136,.277,.257,.514))
    matrix.set_xlim(0,2)
    matrix.set_ylim(2,0)
    matrix.set_aspect('equal')
    fills = {(0,0):'#E8EEF0',(0,1):BRICK,(1,0):TEAL,(1,1):'#D4DFE4'}
    for a in (0,1):
        for b in (0,1):
            row = data['all',f'transition_Z_A{a}_B{b}']
            matrix.add_patch(Rectangle((b,a),1,1,facecolor=fills[a,b],edgecolor='white',linewidth=1.8))
            matrix.text(b+.5,a+.5,row['cell_count'],fontsize=17,fontweight='bold',
                        ha='center',va='center',color='white' if a!=b else NAVY)
    matrix.set_xticks((.5,1.5),('<0.15','≥0.15'))
    matrix.set_yticks((.5,1.5),('<0.15','≥0.15'))
    matrix.tick_params(length=0,pad=4)
    for spine in matrix.spines.values():
        spine.set_visible(False)
    matrix.set_xlabel('B absolute error (eV)',labelpad=6)
    matrix.set_ylabel('A absolute error (eV)',labelpad=6)
    ax=fig.add_axes((.671,.262,.295,.536))
    categories=(('all','All'),('both_low','Both low'),('only_A_low','Only A low'),
                ('only_B_low','Only B low'),('neither_low','Neither low'))
    ticks=[]
    for j,(key,label) in enumerate(categories):
        r=data[key,'B_minus_A_Z_risk']
        point,ci=error_range(r)
        sparse=(key=='only_B_low')
        color=BRICK if sparse else NAVY
        ax.errorbar(point,j,xerr=ci,fmt='D' if sparse else 'o',ms=5.2,mfc='white' if sparse else color,
                    mec=color,mew=1.0,ecolor=color,color=color,elinewidth=1.2,capsize=2.5,zorder=3)
        ticks.append(f'{label}  {r["events"]}/{r["hosts"]}')
    ax.set_yticks(range(len(ticks)),ticks)
    ax.set_ylim(4.5,-.5)
    ax.set_xlim(-35,83)
    ax.set_xticks([-25,0,25,50,75])
    ax.set_xlabel('B minus A risk (pp)',labelpad=6)
    style(ax,'x')
    ax.spines['left'].set_visible(False)
    ax.tick_params(axis='y',length=0,pad=5)
    ax.axvline(0,color=GRAY,lw=.9,zorder=1)
    ax.get_yticklabels()[3].set_color(BRICK)
    fig.text(.048,.054,'Low spread ≤ 0.10 eV. Subgroup labels give events/hosts.',fontsize=8.2,color=GRAY)
    save(fig,'fig3_paired')



if __name__=='__main__':
    from plot_protocol import protocol
    from plot_physics import mechanism
    from plot_s1 import supplemental
    theme()
    protocol()
    retention()
    paired()
    mechanism()
    supplemental()
    print("PASS. Five vector figures and 600 dpi raster counterparts generated from local evidence.")
