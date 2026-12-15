"""Qualify any interpretation of a discrete maximum with the endpoint energies and image indices."""
from pathlib import Path
import collections,json,csv,sys
from statistics import median
def get():
    by=collections.defaultdict(dict)
    with open('evidence/dev_peak_locations.csv',encoding='utf8') as f:
        for r in csv.DictReader(f):
            by[r['dev_id']][r['band'],r['model']]=r
    with open('evidence/dev_low_spread_physics.csv',encoding='utf8') as f:
        records=list(csv.DictReader(f))
    out={};changes=[];summary={}
    for r in records:
        key=r['dev_id'];profile=by[key]
        ref=profile['A','dft']
        assert int(ref['peak_index'])==int(r['A_peak_image'])
        last=[float(profile['B',t]['last_eV']) for t in ('mp','omat','chgnet')]
        first=[float(profile['A',t]['last_eV']) for t in ('mp','omat','chgnet')]
        changes.extend(abs(a-b) for a,b in zip(first,last))
        d=dict(peak=ref['peak_location'],peak_index=int(ref['peak_index']),y=float(ref['peak_eV']),dft_end=float(ref['last_eV']),A_end=first,B_end=last,
          B_peaks=[profile['B',t]['peak_location'] for t in ('mp','omat','chgnet')])
        if r['case']:out[r['case']]=d
        if r['B_L']=='1':
            a=summary.setdefault(r['B_sign'],collections.Counter())
            a['events']+=1;a[ref['peak_location']]+=1
            a['three_B_maxima_at_ends']+=('interior' not in d['B_peaks'])
    assert len(out)==23 and len(changes)==504
    return dict(paired_endpoint_differences_checked=len(changes),max_endpoint_discrepancy=max(changes),B_low=summary,case_profiles=out)
if __name__=='__main__':
    a=get();p=Path('evidence/peak_check.json')
    if '--write' in sys.argv:p.write_text(json.dumps(a,indent=2,allow_nan=False)+'\n',encoding='utf8')
    assert a==json.loads(p.read_bytes())
    print('PASS. Peak and endpoint interpretation',a['B_low'],'max A/B endpoint discrepancy',a['max_endpoint_discrepancy'])
