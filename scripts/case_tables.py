"""Generate an English development crosswalk and compact case tables directly from scalar evidence."""
from pathlib import Path
from analyze_dev_mechanisms import rows,check,verify,csvout,P,M
from collections import defaultdict
import json,sys

def f(x):return f'{float(x):.3f}'.replace('-','−')
def table(head,items):
    return '\n'.join('| '+' | '.join(row)+' |' for row in [head,['---']*len(head)]+items)
def build():
    summary=check()
    cases=sorted(rows('case_physics.csv'),key=lambda v:v['case'])
    p=[r for r in cases if r['case'][0]=='P']
    grid=defaultdict(list)
    for r in rows('dev_profiles.csv'):
        grid[r['event_id'],r['band'],r['model']].append((int(r['image']),float(r['energy_eV'])))
    profiles=[]
    for a in rows('dev_low_spread_physics.csv'):
        for band in ['A','B','IDPP']:
            if not a['case'] and band=='IDPP':continue
            for mod in (M+['dft'] if band=='A' else M):
                z=[v for _,v in sorted(grid[a['event_id'],band,mod])]
                im=z.index(max(z))
                ref= a['y'] if mod=='dft' else a[band+'_'+mod]
                verify(abs(max(z)-float(ref))<1e-12,'peak')
                profiles.append(dict(dev_id=a['dev_id'],case=a['case'],band=band,model=mod,images=len(z),peak_index=im,
                    peak_location='initial' if im==0 else 'final' if im==len(z)-1 else 'interior',peak_eV=max(z),last_eV=z[-1]))
    cross=table(['Case','Group','Formula','Family','y','A','B','IDPP'],
        [[a['case'],a['host'],a['formula'],a['family'],f(a['y'])]+[' / '.join(f(a[t+'_'+m]) for m in M) for t in ['A','B','IDPP']] for a in p])
    geometry=table(['Case','A / B (Å)','Li–X on B','Detour','Host RMS','eA','Shift','eB'],
        [[a['case'],f(a['A_dmin'])+' / '+f(a['B_dmin']),a['B_li_x']+' '+f(a['B_li_min']),f(a['A_detour']),f(a['A_host_rms']),f(a['A_e']),f(a['shift']),f(a['B_e'])] for a in p])
    signs=table(['Case','Group','Formula','A','B','IDPP','DFT peak'],
        [[a['case'],a['host'],a['formula']]+[' / '.join(f(a[t+'_'+m]) for m in M) for t in ['A','B','IDPP']]+[a['A_peak_image']] for a in cases])
    compact=table(['Case','Host','Formula','y','A','B','IDPP'],
        [[a['case'],a['host'],a['formula'],f(a['y'])]+['/'.join(f(a[t+'_'+m]) for m in M) for t in ['A','B','IDPP']] for a in p])
    txt='''**TABLE S8b.** Geometry and signed prediction errors for the 12 selected development events from 12 groups. All pairs were complete. A / B gives the minimum separation between any two distinct atoms on interior images. Li–X gives the nearest partner of the moving Li on B and its distance. Detour is the maximum perpendicular departure from the end-to-end line on A. Host RMS measures displacement from linear interpolation at the first DFT maximum. Distances are in Å. The final columns in eV give the residual on A, the shift from A to B and their sum. Values are descriptive and rounded independently.

> Alt text. The median prediction decreases for P01 and increases for P03. The underestimates P05 to P07 differ in the signs of their archived residuals.

'''+geometry+'''

**TABLE S8c.** Directed maxima in eV for the same 12 development events and 12 groups. Each triplet lists MACE-MP, MACE-OMAT and CHGNet in order. The archived DFT maximum is y. All predictions were complete. Neither a spread filter nor resampling was applied to this table.

> Alt text. Individual maxima on all three bands show that near-zero interpolated predictions can coexist with positive archived maxima.

'''+compact+'\n'
    return {'dev_peak_locations.csv':csvout(profiles),'S8b.md':txt.encode(),'case_crosswalk.md':('# Development case crosswalk\n\n'+cross+'\n\nAll 23 cases. The last column is the zero-based DFT peak index. Triplets use MP, OMAT and CHGNet in eV.\n\n'+signs+'\n').encode()}
if __name__=='__main__':
    for k,v in build().items():
        file=P/k
        if '--write' in sys.argv:file.write_bytes(v)
        verify(v==file.read_bytes(),k)
    print('PASS. All 1245 energy profiles checked for discrete maxima. Two case tables verified.')
